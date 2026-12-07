"""Command-line pass predictor for the IU station.

    python -m iupass predict --norad 25544 --days 7
    python -m iupass predict --norad 39160 --days 2 --start 2026-12-07T00:00:00Z --csv out.csv

Uses the cached CelesTrak snapshot in data/raw/celestrak/ (downloads it once if the object
is not in the snapshot yet).
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone

import pandas as pd
import requests
from sgp4.api import Satrec

from .config import load_config
from .fetch import CELESTRAK_DIR, USER_AGENT, _load_download_log, fetch_celestrak_tle, read_tle_file
from .frames import Station, dut1_seconds
from .passes import PassFinder, window_start


def _tle(norad: int):
    path = CELESTRAK_DIR / f"{norad}.tle"
    if not path.exists():
        s = requests.Session()
        s.headers["User-Agent"] = USER_AGENT
        path, _ = fetch_celestrak_tle(norad, s, _load_download_log())
    return read_tle_file(path)[0]


def predict(norad: int, days: float, start: str | None, mask: float | None) -> pd.DataFrame:
    cfg = load_config()
    if mask is not None:
        cfg["station"]["mask_deg"] = mask
    st = Station.from_config(cfg)
    t0 = (datetime.strptime(start, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc).timestamp()
          if start else window_start(cfg))
    name, l1, l2 = _tle(norad)
    sat = Satrec.twoline2rv(l1, l2)
    period_min = 2 * 3.141592653589793 / sat.no_kozai
    step = 30.0 if period_min < 200 else 120.0 if period_min < 1000 else 600.0
    pf = PassFinder(st, sat, float(dut1_seconds(t0)[0]))
    rows = [pf.refine(p, cfg["bands"]) for p in pf.find(t0, t0 + days * 86400, step)]
    df = pd.DataFrame(rows)
    print(f"{name or norad} (NORAD {norad}) seen from IU, mask {st.mask:g}°, "
          f"{days:g} days from {datetime.fromtimestamp(t0, tz=timezone.utc):%Y-%m-%d %H:%M} UTC; "
          f"times in Vietnam time (UTC+7)")
    if df.empty:
        print("no passes")
        return df
    show = df[["aos_vn", "tca_vn", "los_vn", "duration_min", "max_el_deg", "az_aos_deg", "az_los_deg",
               "fD_UHF_max_hz", "fD_S_max_hz", "fD_X_max_hz", "fDrate_X_max_hz_s"]].copy()
    show.columns = ["AOS (VN)", "TCA (VN)", "LOS (VN)", "dur min", "maxEl", "Az AOS", "Az LOS",
                    "fD UHF Hz", "fD S Hz", "fD X Hz", "X rate Hz/s"]
    with pd.option_context("display.width", 200, "display.max_rows", 500):
        print(show.to_string(index=False, float_format=lambda x: f"{x:.1f}"))
    return df


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="python -m iupass")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("predict", help="pass table + Doppler for one satellite")
    p.add_argument("--norad", type=int, required=True)
    p.add_argument("--days", type=float, default=7.0)
    p.add_argument("--start", help="UTC start, e.g. 2026-12-07T00:00:00Z (default: config window)")
    p.add_argument("--mask", type=float, help="elevation mask in degrees (default: config)")
    p.add_argument("--csv", help="also write the full table to this CSV file")
    a = ap.parse_args(argv)
    df = predict(a.norad, a.days, a.start, a.mask)
    if a.csv and not df.empty:
        df.to_csv(a.csv, index=False)
        print(f"wrote {a.csv}")


if __name__ == "__main__":
    main()
