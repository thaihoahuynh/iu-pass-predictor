"""Pass finder + Doppler written by the group (WP3).

Algorithm (per satellite, over the 7-day window)
  1. coarse scan of f(t) = El(t) − mask with step 30 s (LEO) / 120 s (MEO);
  2. every sign change of f is refined with Brent's method (scipy.optimize.brentq, 1 ms) -> AOS/LOS;
  3. TCA = root of the range-rate ρ̇(t) inside the pass (closest approach, Doppler = 0);
     max-El = bounded 1-D maximisation of El(t) around the best coarse sample;
  4. Doppler f_D = −f0·ρ̇/c and its rate (Hz/s) from 1-s samples between AOS and LOS.
GEO satellites never cross the mask: they are reported once as "always visible".
Risk of the coarse scan: a pass whose whole time above the mask is shorter than the step
can be missed (only very low LEO passes; 30 s is far below a 10°-mask LEO pass duration).
"""
from __future__ import annotations

from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from sgp4.api import Satrec

from .config import ROOT, TABLES_DIR, load_config
from .fetch import CELESTRAK_DIR, read_tle_file
from .frames import Station, doppler_hz, dut1_seconds

VN = timezone(timedelta(hours=7))
SCHEDULE_CSV = ROOT / "outputs" / "pass_schedule_7d.csv"


def window_start(cfg: dict) -> float:
    return datetime.strptime(cfg["time_window"]["start_utc"], "%Y-%m-%dT%H:%M:%SZ").replace(
        tzinfo=timezone.utc).timestamp()


def window(cfg: dict) -> tuple[float, float]:
    t0 = window_start(cfg)
    return t0, t0 + cfg["time_window"]["days"] * 86400.0


def load_satellites(cfg: dict | None = None) -> list[dict]:
    """Config satellites + their snapshot TLE (data/raw/celestrak) and Satrec."""
    cfg = cfg or load_config()
    out = []
    for s in cfg["satellites"]:
        tle = read_tle_file(CELESTRAK_DIR / f"{s['norad']}.tle")[0]
        out.append({**s, "tle": tle, "satrec": Satrec.twoline2rv(tle[1], tle[2])})
    return out


def utc_str(t: float) -> str:
    return datetime.fromtimestamp(t, tz=timezone.utc).strftime("%Y-%m-%d %H:%M:%S")


def vn_str(t: float) -> str:
    return datetime.fromtimestamp(t, tz=VN).strftime("%Y-%m-%d %H:%M:%S")


class PassFinder:
    def __init__(self, station: Station, sat: Satrec, dut1: float = 0.0):
        self.st, self.sat, self.dut1 = station, sat, dut1

    def obs(self, t):
        return self.st.observe(self.sat, np.atleast_1d(np.asarray(t, float)), self.dut1)

    def f_el(self, t: float) -> float:
        return float(self.obs(t)["el"][0] - self.st.mask)

    def f_rr(self, t: float) -> float:
        return float(self.obs(t)["range_rate"][0])

    def find(self, t0: float, t1: float, step: float) -> list[dict]:
        t = np.arange(t0, t1 + step, step)
        t[-1] = min(t[-1], t1)
        f = self.obs(t)["el"] - self.st.mask
        above = f >= 0
        if above.all():
            return [{"aos": t0, "los": t1, "always_visible": True, "aos_trunc": True, "los_trunc": True}]
        edges = np.flatnonzero(np.diff(above.astype(int)))
        crossings = [brentq(self.f_el, t[i], t[i + 1], xtol=1e-3) for i in edges]
        rises = [c for c, i in zip(crossings, edges) if not above[i]]
        sets = [c for c, i in zip(crossings, edges) if above[i]]
        if above[0]:
            rises.insert(0, t0)
        if above[-1]:
            sets.append(t1)
        passes = []
        for aos, los in zip(rises, sets):
            passes.append({"aos": aos, "los": los, "always_visible": False,
                           "aos_trunc": aos == t0, "los_trunc": los == t1})
        return passes

    def refine(self, p: dict, bands: dict) -> dict:
        aos, los = p["aos"], p["los"]
        dense = np.arange(aos, los, 1.0 if los - aos < 6 * 3600 else 10.0)
        dense = np.append(dense, los)
        o = self.obs(dense)
        k = int(np.argmax(o["el"]))
        lo, hi = dense[max(k - 1, 0)], dense[min(k + 1, len(dense) - 1)]
        if hi > lo:
            # optimise the offset from `lo`, not absolute UNIX time: the bounded method adds a
            # relative tolerance sqrt(eps)*|x|, which is ~27 s for x ~ 1.8e9 s.
            res = minimize_scalar(lambda x: -self.f_el(lo + x), bounds=(0.0, hi - lo),
                                  method="bounded", options={"xatol": 1e-4})
            t_max, max_el = lo + float(res.x), -float(res.fun) + self.st.mask
        else:
            t_max, max_el = float(dense[k]), float(o["el"][k])
        rr = o["range_rate"]
        tca = np.nan
        if not p["always_visible"] and rr[0] < 0 < rr[-1]:
            j = int(np.flatnonzero(np.diff(np.sign(rr)) > 0)[0])
            tca = brentq(self.f_rr, dense[j], dense[j + 1], xtol=1e-3)
        t_tca = tca if np.isfinite(tca) else t_max
        az = lambda x: float(self.obs(x)["az"][0])
        row = {"aos_utc": utc_str(aos), "tca_utc": utc_str(t_tca), "los_utc": utc_str(los),
               "aos_vn": vn_str(aos), "tca_vn": vn_str(t_tca), "los_vn": vn_str(los),
               "aos_unix": aos, "tca_unix": t_tca, "los_unix": los, "tmax_unix": t_max,
               "duration_min": (los - aos) / 60.0, "max_el_deg": max_el,
               "min_el_deg": float(o["el"].min()),
               "az_aos_deg": az(aos), "az_tca_deg": az(t_tca), "az_los_deg": az(los),
               "rr_min_km_s": float(rr.min()), "rr_max_km_s": float(rr.max()),
               "always_visible": p["always_visible"],
               "truncated": bool(p["aos_trunc"] or p["los_trunc"])}
        dt = np.diff(dense)
        for b, spec in bands.items():
            fd = doppler_hz(rr, spec["f_hz"])
            row[f"fD_{b}_min_hz"] = float(fd.min())
            row[f"fD_{b}_max_hz"] = float(fd.max())
            row[f"fDrate_{b}_max_hz_s"] = float(np.abs(np.diff(fd) / dt).max()) if len(dt) else 0.0
        return row


def build_schedule(cfg: dict | None = None) -> pd.DataFrame:
    cfg = cfg or load_config()
    st = Station.from_config(cfg)
    t0, t1 = window(cfg)
    dut1 = float(dut1_seconds(t0)[0])
    steps = cfg["time_window"]["coarse_step_s"]
    rows = []
    for s in load_satellites(cfg):
        pf = PassFinder(st, s["satrec"], dut1)
        passes = pf.find(t0, t1, steps[s["orbit_class"]])
        for p in passes:
            rows.append({"norad": s["norad"], "name": s["name"], "orbit_class": s["orbit_class"],
                         **pf.refine(p, cfg["bands"])})
        print(f"  {s['name']:28s} {s['orbit_class']:4s} {len(passes):3d} pass(es)")
    df = pd.DataFrame(rows)
    df.attrs["dut1_s"] = dut1
    SCHEDULE_CSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(SCHEDULE_CSV, index=False, float_format="%.4f")
    print(f"wrote {SCHEDULE_CSV} ({len(df)} rows, UT1−UTC = {dut1:+.3f} s)")
    return df


def compare_with_find_events(schedule: pd.DataFrame, cfg: dict | None = None) -> pd.DataFrame:
    """AOS/LOS/max-El vs skyfield.EarthSatellite.find_events (non-GEO, untruncated passes)."""
    from skyfield.api import EarthSatellite, load, wgs84

    cfg = cfg or load_config()
    ts = load.timescale()
    s_cfg = cfg["station"]
    topos = wgs84.latlon(s_cfg["lat_deg"], s_cfg["lon_deg"], elevation_m=s_cfg["height_m"])
    t0, t1 = window(cfg)
    T0 = ts.from_datetime(datetime.fromtimestamp(t0, tz=timezone.utc))
    T1 = ts.from_datetime(datetime.fromtimestamp(t1, tz=timezone.utc))
    rows = []
    for s in load_satellites(cfg):
        mine = schedule[(schedule.norad == s["norad"]) & ~schedule.always_visible & ~schedule.truncated]
        if mine.empty:
            continue
        es = EarthSatellite(s["tle"][1], s["tle"][2], s["name"], ts)
        t, ev = es.find_events(topos, T0, T1, altitude_degrees=s_cfg["mask_deg"])
        tu = np.array([x.timestamp() for x in t.utc_datetime()])
        alt = (es - topos).at(t).altaz()[0].degrees
        for _, p in mine.iterrows():
            def nearest(kind, ref):
                idx = np.flatnonzero(ev == kind)
                if idx.size == 0:
                    return None
                j = idx[np.argmin(np.abs(tu[idx] - ref))]
                return j if abs(tu[j] - ref) < 600 else None
            a, c, l = nearest(0, p.aos_unix), nearest(1, p.tmax_unix), nearest(2, p.los_unix)
            if a is None or c is None or l is None:
                rows.append({"norad": s["norad"], "name": s["name"], "aos_utc": p.aos_utc, "matched": False})
                continue
            rows.append({"norad": s["norad"], "name": s["name"], "orbit_class": s["orbit_class"],
                         "aos_utc": p.aos_utc, "matched": True,
                         "d_aos_s": p.aos_unix - tu[a], "d_los_s": p.los_unix - tu[l],
                         "d_tmax_s": p.tmax_unix - tu[c], "d_maxel_deg": p.max_el_deg - alt[c]})
    df = pd.DataFrame(rows)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(TABLES_DIR / "passes_vs_skyfield.csv", index=False, float_format="%.5f")
    m = df[df.matched]
    print(f"find_events comparison: {len(m)} passes matched, {int((~df.matched).sum())} unmatched")
    stats = m[["d_aos_s", "d_los_s", "d_tmax_s", "d_maxel_deg"]].abs().agg(["mean", "max"])
    print(stats.to_string(float_format=lambda x: f"{x:.4f}"))
    stats.to_csv(TABLES_DIR / "passes_vs_skyfield_stats.csv", float_format="%.5f")
    return df


def main() -> None:
    cfg = load_config()
    sched = build_schedule(cfg)
    compare_with_find_events(sched, cfg)
    from . import plots
    plots.wp3_figures(sched, cfg)


if __name__ == "__main__":
    main()
