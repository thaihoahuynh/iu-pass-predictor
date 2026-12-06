"""Key regression tests (PROJECT1_PLAN.md §5): frames vs skyfield, passes vs find_events,
GEO Doppler ≈ 0, orbital periods, Kepler solver, Space-Track de-duplication.
Run:  .venv\\Scripts\\python -m pytest -q
"""
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pytest
from sgp4.api import Satrec

from iupass.config import MANIFEST, load_config
from iupass.fetch import CELESTRAK_DIR, SPACETRACK_DIR, dedupe_tles, read_tle_file, tle_epoch
from iupass.frames import (Station, compare_with_skyfield, dut1_seconds, ecef_to_geodetic,
                           geodetic_to_ecef, sgp4_teme, teme_to_ecef)
from iupass.kepler import kepler_propagate, solve_kepler
from iupass.passes import PassFinder, window_start

CFG = load_config()
ST = Station.from_config(CFG)
T0 = window_start(CFG)


def tle(norad):
    return read_tle_file(CELESTRAK_DIR / f"{norad}.tle")[0]


@pytest.mark.parametrize("norad", [25544, 39160, 40105, 32767])
def test_frames_match_skyfield(norad):
    t = T0 + np.linspace(0, 86400, 97)
    d = compare_with_skyfield(tle(norad), ST, t, use_dut1=True)
    assert np.hypot(d["az_deg"], d["el_deg"]).max() < 1e-5          # degrees
    assert np.abs(d["range_m"]).max() < 1.0
    assert np.abs(d["range_rate_m_s"]).max() < 1e-3


def test_geodetic_roundtrip():
    r = geodetic_to_ecef(10.877734, 106.801854, 0.036)
    lat, lon, h = ecef_to_geodetic(r)
    assert abs(lat[0] - 10.877734) < 1e-9 and abs(lon[0] - 106.801854) < 1e-9
    assert abs(h[0] - 0.036) < 1e-6


def test_geo_doppler_near_zero_and_omega_cross_r_matters():
    sat = Satrec.twoline2rv(*tle(32767)[1:])
    t = T0 + np.arange(0, 86400, 600.0)
    o = ST.observe(sat, t)
    assert np.abs(o["range_rate"]).max() < 0.01                      # km/s
    assert 50 < o["el"].mean() < 65 and 100 < o["az"].mean() < 125    # VINASAT-1 from IU
    # "classic mistake": rotate v_TEME without subtracting ω×r
    from iupass.frames import gmst82, rot_z
    R = rot_z(gmst82(t))
    v_wrong = np.einsum("nij,nj->ni", R, o["v_teme"])
    rr_wrong = ST.look(o["r_ecef"], v_wrong)["range_rate"]
    # Not ~3 km/s (that is |v| of GEO): only the line-of-sight projection of ω×r appears,
    # ω·|r_sat × r_station|/ρ ≈ 0.22 km/s for VINASAT-1 from IU (Δλ ≈ 25°) -> ~6 kHz fake X-band Doppler.
    assert np.abs(rr_wrong).min() > 0.1
    assert np.abs(rr_wrong).min() > 20 * np.abs(o["range_rate"]).max()


def test_periods_in_manifest():
    m = pd.read_csv(MANIFEST)
    m = m[m["source"] == "CelesTrak GP"]
    assert abs(m.loc[m.norad == 25544, "period_min"].iloc[0] - 92) / 92 < 0.02
    assert (abs(m.loc[m.name.str.startswith("GPS"), "period_min"] - 718) / 718 < 0.02).all()
    assert (abs(m.loc[m.orbit_class == "GEO", "period_min"] - 1436) / 1436 < 0.02).all()


def test_passes_match_find_events():
    from skyfield.api import EarthSatellite, load, wgs84
    name, l1, l2 = tle(25544)
    sat = Satrec.twoline2rv(l1, l2)
    pf = PassFinder(ST, sat, float(dut1_seconds(T0)[0]))
    mine = [pf.refine(p, CFG["bands"]) for p in pf.find(T0, T0 + 2 * 86400, 30.0)]
    ts = load.timescale()
    es = EarthSatellite(l1, l2, name, ts)
    s = CFG["station"]
    topos = wgs84.latlon(s["lat_deg"], s["lon_deg"], elevation_m=s["height_m"])
    T = lambda x: ts.from_datetime(datetime.fromtimestamp(x, tz=timezone.utc))
    tt, ev = es.find_events(topos, T(T0), T(T0 + 2 * 86400), altitude_degrees=s["mask_deg"])
    rises = np.array([x.timestamp() for x, e in zip(tt.utc_datetime(), ev) if e == 0])
    sets = np.array([x.timestamp() for x, e in zip(tt.utc_datetime(), ev) if e == 2])
    full = [p for p in mine if not p["truncated"]]
    assert len(full) == len(rises)
    for p in full:
        assert np.abs(rises - p["aos_unix"]).min() < 2.0
        assert np.abs(sets - p["los_unix"]).min() < 2.0
        assert p["duration_min"] < 8.0                                  # ISS passes ≤ ~7 min


def test_kepler_equation_and_closed_orbit():
    for e in (0.0, 0.1, 0.7):
        E = solve_kepler(1.234, e)
        assert abs(E - e * np.sin(E) - 1.234) < 1e-12
    sat = Satrec.twoline2rv(*tle(25544)[1:])
    r0, v0 = sgp4_teme(sat, tle_epoch(sat).timestamp())
    a = 1 / (2 / np.linalg.norm(r0[0]) - np.dot(v0[0], v0[0]) / 398600.4418)
    T = 2 * np.pi * np.sqrt(a**3 / 398600.4418)
    r, v = kepler_propagate(r0[0], v0[0], [T])
    assert np.linalg.norm(r[0] - r0[0]) < 1e-3                         # km after one period


def test_spacetrack_history_has_no_duplicate_epochs():
    for p in SPACETRACK_DIR.glob("*_gp_history_*.tle"):
        recs = read_tle_file(p)
        assert len(dedupe_tles(recs)) == len(recs), p.name


def test_satnogs_waterfall_axes_and_offline_guard():
    from iupass import satnogs
    from iupass.config import ROOT
    from iupass.wp5 import read_waterfall
    obs = satnogs.load_selected()
    o = obs[obs.id == 15490258].iloc[0]                       # client 2.x image with a UTC axis
    w = read_waterfall(ROOT / o.waterfall_file, o)
    assert abs(w["f"][0] + 28.6e3) < 300 and abs(w["f"][-1] - 28.6e3) < 300
    assert 0.0 <= w["rec_start_lag_s"] < 3.0
    satnogs.OFFLINE = True
    try:
        with pytest.raises(RuntimeError):
            satnogs._get("https://network.satnogs.org/api/observations/")
    finally:
        satnogs.OFFLINE = False
