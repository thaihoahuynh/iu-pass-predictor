"""Coordinate chain written by the group (WP2): SGP4 TEME -> ECEF -> ENU -> Az/El/Range/range-rate.

Conventions
  * Time is carried as UNIX seconds (UTC, float). UT1 = UTC + dut1; dut1 defaults to 0
    (|dut1| < 0.9 s) and can be supplied from the IERS table (see `dut1_seconds`).
  * TEME -> PEF rotation uses GMST (IAU-1982, the model SGP4/TEME is defined with).
    Polar motion is neglected (PEF ≈ ECEF/ITRF, error < ~15 m on the ground).
  * Velocities in ECEF include the transport term:  v_ECEF = R·v_TEME − ω_E × r_ECEF.
    Forgetting ω×r gives a fake Doppler of ~km/s for a GEO satellite.
Units: km, km/s, radians internally; degrees at the API boundary where noted.
"""
from __future__ import annotations

import numpy as np
from sgp4.api import Satrec

from .config import R_EARTH

OMEGA_EARTH = 7.292115146706979e-5      # rad/s (value used with TEME / GMST-1982)
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)
UNIX_JD0 = 2440587.5


# ------------------------------------------------------------------ time
def jd_split(t_unix) -> tuple[np.ndarray, np.ndarray]:
    """UNIX seconds -> (jd_whole, jd_fraction) keeping full precision for sgp4."""
    days = np.asarray(t_unix, dtype=float) / 86400.0
    whole = np.floor(days)
    return UNIX_JD0 + whole, days - whole


def gmst82(t_unix, dut1: float | np.ndarray = 0.0) -> np.ndarray:
    """Greenwich mean sidereal time, IAU-1982 (Vallado eq. 3-45), radians."""
    jd, fr = jd_split(np.asarray(t_unix, dtype=float) + dut1)
    t = ((jd - 2451545.0) + fr) / 36525.0
    sec = (67310.54841 + (876600.0 * 3600.0 + 8640184.812866) * t
           + 0.093104 * t**2 - 6.2e-6 * t**3)
    return np.mod(np.radians(np.mod(sec, 86400.0) / 240.0), 2 * np.pi)


def dut1_seconds(t_unix) -> np.ndarray:
    """UT1−UTC from skyfield's bundled IERS table (used only to quantify the dut1 effect)."""
    from datetime import datetime, timezone
    from skyfield.api import load
    ts = load.timescale()
    t = ts.from_datetimes([datetime.fromtimestamp(float(x), tz=timezone.utc)
                           for x in np.atleast_1d(t_unix)])
    return np.asarray(t.dut1)


# ------------------------------------------------------------------ SGP4
def sgp4_teme(sat: Satrec, t_unix) -> tuple[np.ndarray, np.ndarray]:
    """Propagate with SGP4; returns r, v in TEME (N×3, km and km/s)."""
    jd, fr = jd_split(np.atleast_1d(t_unix))
    err, r, v = sat.sgp4_array(jd, fr)
    if np.any(err):
        bad = int(np.flatnonzero(err)[0])
        raise RuntimeError(f"SGP4 error {err[bad]} for {sat.satnum} at t={np.atleast_1d(t_unix)[bad]}")
    return np.asarray(r), np.asarray(v)


# ------------------------------------------------------------------ rotations
def rot_z(theta: np.ndarray) -> np.ndarray:
    """Stack of rotation matrices R3(theta) (frame rotation), shape N×3×3."""
    c, s = np.cos(theta), np.sin(theta)
    o, z = np.ones_like(theta), np.zeros_like(theta)
    return np.stack([np.stack([c, s, z], -1), np.stack([-s, c, z], -1), np.stack([z, z, o], -1)], -2)


def teme_to_ecef(r_teme, v_teme, t_unix, dut1=0.0):
    """TEME -> ECEF (PEF, polar motion neglected) for position and velocity."""
    theta = gmst82(np.atleast_1d(t_unix), dut1)
    R = rot_z(theta)
    r = np.einsum("nij,nj->ni", R, np.atleast_2d(r_teme))
    w = np.array([0.0, 0.0, OMEGA_EARTH])
    v = np.einsum("nij,nj->ni", R, np.atleast_2d(v_teme)) - np.cross(w, r)
    return r, v


def geodetic_to_ecef(lat_deg: float, lon_deg: float, h_km: float) -> np.ndarray:
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    n = R_EARTH / np.sqrt(1.0 - WGS84_E2 * np.sin(lat) ** 2)
    return np.array([(n + h_km) * np.cos(lat) * np.cos(lon),
                     (n + h_km) * np.cos(lat) * np.sin(lon),
                     (n * (1.0 - WGS84_E2) + h_km) * np.sin(lat)])


def ecef_to_geodetic(r_ecef) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ECEF -> (lat_deg, lon_deg, h_km), WGS-84, fixed-point iteration (converges in < 6 steps)."""
    r = np.atleast_2d(r_ecef)
    x, y, z = r[:, 0], r[:, 1], r[:, 2]
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1.0 - WGS84_E2))
    for _ in range(6):
        n = R_EARTH / np.sqrt(1.0 - WGS84_E2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - n
        lat = np.arctan2(z, p * (1.0 - WGS84_E2 * n / (n + h)))
    n = R_EARTH / np.sqrt(1.0 - WGS84_E2 * np.sin(lat) ** 2)
    h = p / np.cos(lat) - n
    return np.degrees(lat), np.degrees(lon), h


def enu_matrix(lat_deg: float, lon_deg: float) -> np.ndarray:
    """Rows = East, North, Up unit vectors expressed in ECEF (geodetic vertical)."""
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    sl, cl, sp, cp = np.sin(lon), np.cos(lon), np.sin(lat), np.cos(lat)
    return np.array([[-sl, cl, 0.0],
                     [-sp * cl, -sp * sl, cp],
                     [cp * cl, cp * sl, sp]])


# ------------------------------------------------------------------ station look angles
class Station:
    def __init__(self, lat_deg: float, lon_deg: float, height_m: float, mask_deg: float = 10.0,
                 name: str = ""):
        self.lat, self.lon, self.h_km, self.mask = lat_deg, lon_deg, height_m / 1000.0, mask_deg
        self.name = name
        self.r_ecef = geodetic_to_ecef(lat_deg, lon_deg, self.h_km)
        self.enu = enu_matrix(lat_deg, lon_deg)

    @classmethod
    def from_config(cls, cfg: dict) -> "Station":
        s = cfg["station"]
        return cls(s["lat_deg"], s["lon_deg"], s["height_m"], s["mask_deg"], s.get("name", ""))

    def look(self, r_ecef, v_ecef=None) -> dict:
        """Az/El (deg), range (km) and range-rate (km/s) of ECEF states seen from the station."""
        rho = np.atleast_2d(r_ecef) - self.r_ecef
        enu = rho @ self.enu.T
        rng = np.linalg.norm(rho, axis=1)
        out = {"az": np.mod(np.degrees(np.arctan2(enu[:, 0], enu[:, 1])), 360.0),
               "el": np.degrees(np.arcsin(enu[:, 2] / rng)),
               "range": rng, "los_ecef": rho / rng[:, None]}
        if v_ecef is not None:
            out["range_rate"] = np.einsum("ni,ni->n", rho, np.atleast_2d(v_ecef)) / rng
        return out

    def observe(self, sat: Satrec, t_unix, dut1=0.0) -> dict:
        """SGP4 -> TEME -> ECEF -> look angles, for an array of UNIX times."""
        r_t, v_t = sgp4_teme(sat, t_unix)
        r, v = teme_to_ecef(r_t, v_t, t_unix, dut1)
        out = self.look(r, v)
        out["r_ecef"], out["v_ecef"], out["r_teme"], out["v_teme"] = r, v, r_t, v_t
        return out


def angle_between(u, w) -> np.ndarray:
    """Angle (deg) between direction vectors, robust for tiny angles (atan2 of |u×w|, u·w)."""
    u, w = np.atleast_2d(u), np.atleast_2d(w)
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(u, w), axis=1), np.einsum("ni,ni->n", u, w)))


def doppler_hz(range_rate_km_s, f0_hz: float):
    """f_D = −f0 · ρ̇ / c."""
    from .config import C_LIGHT
    return -float(f0_hz) * np.asarray(range_rate_km_s) / C_LIGHT


# ------------------------------------------------------------------ validation vs skyfield
def compare_with_skyfield(sat_tle: tuple[str, str, str], station: Station, t_unix, use_dut1: bool):
    """Return dict of differences (ours − skyfield) for az, el (deg), range (m), range-rate (m/s)."""
    from datetime import datetime, timezone
    from skyfield.api import EarthSatellite, load, wgs84

    ts = load.timescale()
    name, l1, l2 = sat_tle
    es = EarthSatellite(l1, l2, name, ts)
    t = ts.from_datetimes([datetime.fromtimestamp(float(x), tz=timezone.utc) for x in t_unix])
    topos = wgs84.latlon(station.lat, station.lon, elevation_m=station.h_km * 1000.0)
    alt, az, dist, _, _, rr = (es - topos).at(t).frame_latlon_and_rates(topos)
    dut1 = np.asarray(t.dut1) if use_dut1 else 0.0
    ours = station.observe(Satrec.twoline2rv(l1, l2), np.asarray(t_unix, float), dut1)
    daz = (ours["az"] - az.degrees + 180.0) % 360.0 - 180.0
    return {"az_deg": daz * np.cos(np.radians(ours["el"])),     # cross-elevation component
            "el_deg": ours["el"] - alt.degrees,
            "range_m": (ours["range"] - dist.km) * 1000.0,
            "range_rate_m_s": (ours["range_rate"] - rr.km_per_s) * 1000.0,
            "el": ours["el"]}


def run_validation(n_points: int = 600, hours: float = 24.0) -> None:
    """Compare against skyfield for every satellite; write table + histogram figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    from .config import FIGURES_DIR, TABLES_DIR, load_config
    from .fetch import CELESTRAK_DIR, read_tle_file
    from .passes import window_start

    cfg = load_config()
    st = Station.from_config(cfg)
    t0 = window_start(cfg)
    t = t0 + np.linspace(0.0, hours * 3600.0, n_points)
    rows, pooled = [], {False: [], True: []}
    for s in cfg["satellites"]:
        tle = read_tle_file(CELESTRAK_DIR / f"{s['norad']}.tle")[0]
        for use in (False, True):
            d = compare_with_skyfield(tle, st, t, use)
            ang = np.hypot(d["az_deg"], d["el_deg"])
            pooled[use].append(pd.DataFrame({"angle_deg": ang, "range_m": d["range_m"],
                                             "rr": d["range_rate_m_s"], "cls": s["orbit_class"]}))
            rows.append({"norad": s["norad"], "name": s["name"], "orbit_class": s["orbit_class"],
                         "dut1": "IERS" if use else "0 (UT1=UTC)",
                         "max_angle_deg": ang.max(), "max_abs_range_m": np.abs(d["range_m"]).max(),
                         "max_abs_range_rate_mm_s": 1000 * np.abs(d["range_rate_m_s"]).max()})
    df = pd.DataFrame(rows)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(TABLES_DIR / "frames_vs_skyfield.csv", index=False, float_format="%.3e")
    with pd.option_context("display.width", 160, "display.float_format", "{:.2e}".format):
        print(df.groupby("dut1")[["max_angle_deg", "max_abs_range_m", "max_abs_range_rate_mm_s"]].max())

    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    for use, color, label in ((False, "tab:orange", "UT1 = UTC"), (True, "tab:blue", "UT1 from IERS")):
        p = pd.concat(pooled[use])
        axes[0].hist(np.log10(p["angle_deg"] + 1e-12), bins=60, alpha=0.6, color=color, label=label)
        axes[1].hist(p["range_m"], bins=60, alpha=0.6, color=color, label=label)
        axes[2].hist(p["rr"] * 1000, bins=60, alpha=0.6, color=color, label=label)
    axes[0].set_xlabel("log10 pointing difference (deg)")
    axes[1].set_xlabel("range difference (m)")
    axes[2].set_xlabel("range-rate difference (mm/s)")
    for a in axes:
        a.set_ylabel("samples")
        a.legend(fontsize=8)
    fig.suptitle(f"Own TEME→ECEF→ENU chain vs skyfield: {len(cfg['satellites'])} satellites × "
                 f"{n_points} epochs over {hours:.0f} h (all elevations)")
    fig.tight_layout()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES_DIR / "frames_vs_skyfield_hist.png", dpi=150)
    plt.close(fig)
    print(f"wrote {FIGURES_DIR / 'frames_vs_skyfield_hist.png'}")


if __name__ == "__main__":
    run_validation()
