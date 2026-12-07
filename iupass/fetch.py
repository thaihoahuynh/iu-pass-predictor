"""Data acquisition with caching: CelesTrak (current TLE) and Space-Track (gp_history).

Usage:
    python -m iupass.fetch celestrak [--refresh]   # snapshot TLEs + write data/manifest.csv
    python -m iupass.fetch spacetrack [--norad 25544 --days 10]
    python -m iupass.fetch summary                 # orbital-period sanity table

Caching rules
  * CelesTrak blocks clients that re-download unchanged data within ~2 h, so a TLE
    file that already exists in data/raw/celestrak/ is reused. --refresh re-downloads
    only files older than 2 h.
  * Space-Track: one login + one query per (norad, day); the result file is reused.
Credentials are read from environment variables / .env (SPACETRACK_USER, SPACETRACK_PASS)
and are never printed or written to disk.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

import pandas as pd
import requests
from sgp4.api import Satrec

from .config import MANIFEST, MU_EARTH, R_EARTH, RAW_DIR, ROOT, load_config

USER_AGENT = "iupass-student-project (PH035IU course work)"
CELESTRAK_URL = "https://celestrak.org/NORAD/elements/gp.php?CATNR={norad}&FORMAT=tle"
CELESTRAK_DIR = RAW_DIR / "celestrak"
DOWNLOAD_LOG = CELESTRAK_DIR / "_downloads.json"
CACHE_MAX_AGE_S = 2 * 3600

SPACETRACK_BASE = "https://www.space-track.org"
SPACETRACK_DIR = RAW_DIR / "spacetrack"


def utcnow() -> datetime:
    return datetime.now(timezone.utc)


def iso(dt: datetime) -> str:
    return dt.strftime("%Y-%m-%dT%H:%M:%SZ")


# ---------------------------------------------------------------- TLE parsing
def read_tle_file(path: Path) -> list[tuple[str, str, str]]:
    """Return [(name, line1, line2), ...] from a 3-line (or 2-line) TLE file."""
    lines = [l.rstrip() for l in path.read_text(encoding="utf-8").splitlines() if l.strip()]
    out, i = [], 0
    while i < len(lines):
        if lines[i].startswith("1 ") and i + 1 < len(lines) and lines[i + 1].startswith("2 "):
            out.append(("", lines[i], lines[i + 1]))
            i += 2
        elif i + 2 < len(lines) and lines[i + 1].startswith("1 "):
            out.append((lines[i].strip(), lines[i + 1], lines[i + 2]))
            i += 3
        else:
            i += 1
    return out


def tle_epoch(sat: Satrec) -> datetime:
    jd = sat.jdsatepoch + sat.jdsatepochF
    return datetime(2000, 1, 1, 12, tzinfo=timezone.utc) + timedelta(days=jd - 2451545.0)


def orbit_params(l1: str, l2: str) -> dict:
    """Mean elements -> a, e, i, period, perigee/apogee altitude (from Kozai mean motion)."""
    sat = Satrec.twoline2rv(l1, l2)
    n = sat.no_kozai / 60.0                       # rad/min -> rad/s
    a = (MU_EARTH / n**2) ** (1.0 / 3.0)
    e = sat.ecco
    return {
        "a_km": a,
        "e": e,
        "i_deg": math.degrees(sat.inclo),
        "period_min": 2 * math.pi / n / 60.0,
        "perigee_km": a * (1 - e) - R_EARTH,
        "apogee_km": a * (1 + e) - R_EARTH,
        "epoch": tle_epoch(sat),
    }


def classify(perigee_km: float, apogee_km: float, period_min: float) -> str:
    if abs(period_min - 1436.1) < 30 and apogee_km > 34000:
        return "GEO"
    if perigee_km < 450:
        return "VLEO"
    if perigee_km < 2000:
        return "LEO"
    return "MEO"


# ---------------------------------------------------------------- CelesTrak
def offline_guard(url: str) -> None:
    """IUPASS_OFFLINE=1 (set by run_all.py --offline): a cache miss is an error, never a download."""
    if os.environ.get("IUPASS_OFFLINE") == "1":
        raise RuntimeError(f"offline mode: {url} is not in the cache")


def _load_download_log() -> dict:
    return json.loads(DOWNLOAD_LOG.read_text(encoding="utf-8")) if DOWNLOAD_LOG.exists() else {}


def fetch_celestrak_tle(norad: int, session: requests.Session, log: dict,
                        refresh: bool = False) -> tuple[Path, bool]:
    """Return (path, downloaded?). Reuses the cached file unless refresh and > 2 h old."""
    CELESTRAK_DIR.mkdir(parents=True, exist_ok=True)
    path = CELESTRAK_DIR / f"{norad}.tle"
    if path.exists():
        age_s = time.time() - path.stat().st_mtime
        if not refresh or age_s < CACHE_MAX_AGE_S:
            return path, False
    url = CELESTRAK_URL.format(norad=norad)
    offline_guard(url)
    r = session.get(url, timeout=30)
    r.raise_for_status()
    text = r.text.strip()
    if not text or "No GP data found" in text or not any(l.startswith("1 ") for l in text.splitlines()):
        raise RuntimeError(f"CelesTrak has no GP data for NORAD {norad}: {text[:80]!r}")
    path.write_text(text + "\n", encoding="utf-8")
    log[str(norad)] = {"url": url, "downloaded_utc": iso(utcnow())}
    return path, True


def build_celestrak_snapshot(refresh: bool = False) -> pd.DataFrame:
    cfg = load_config()
    log = _load_download_log()
    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT
    rows, n_dl, n_cache, failed = [], 0, 0, []
    for s in cfg["satellites"]:
        norad = int(s["norad"])
        try:
            path, downloaded = fetch_celestrak_tle(norad, session, log, refresh)
        except Exception as exc:  # keep going; report at the end
            failed.append((norad, s["name"], str(exc)))
            continue
        if downloaded:
            n_dl += 1
            time.sleep(1.0)                       # be polite to CelesTrak
        else:
            n_cache += 1
        name, l1, l2 = read_tle_file(path)[0]
        p = orbit_params(l1, l2)
        meta = log.get(str(norad), {"url": CELESTRAK_URL.format(norad=norad), "downloaded_utc": ""})
        dl_time = datetime.strptime(meta["downloaded_utc"], "%Y-%m-%dT%H:%M:%SZ").replace(
            tzinfo=timezone.utc) if meta["downloaded_utc"] else utcnow()
        derived = classify(p["perigee_km"], p["apogee_km"], p["period_min"])
        if derived != s["orbit_class"]:
            print(f"  WARNING {norad} {s['name']}: config says {s['orbit_class']}, "
                  f"elements say {derived} (perigee {p['perigee_km']:.0f} km)")
        rows.append({
            "name": s["name"], "norad": norad, "orbit_class": s["orbit_class"],
            "source": "CelesTrak GP", "file": path.relative_to(ROOT).as_posix(),
            "a_km": round(p["a_km"], 3), "e": round(p["e"], 7), "i_deg": round(p["i_deg"], 4),
            "period_min": round(p["period_min"], 3),
            "perigee_km": round(p["perigee_km"], 1), "apogee_km": round(p["apogee_km"], 1),
            "epoch_utc": iso(p["epoch"]),
            "tle_age_days_at_download": round((dl_time - p["epoch"]).total_seconds() / 86400, 3),
            "url": meta["url"], "downloaded_utc": meta["downloaded_utc"],
        })
    DOWNLOAD_LOG.write_text(json.dumps(log, indent=2, sort_keys=True), encoding="utf-8")
    df = pd.DataFrame(rows)
    _write_manifest(df, source="CelesTrak GP")
    print(f"CelesTrak: {n_dl} downloaded, {n_cache} cache hits, {len(failed)} failed")
    for f in failed:
        print("  FAILED", *f)
    return df


def _write_manifest(df: pd.DataFrame, source: str) -> None:
    """Replace the rows of one source in data/manifest.csv, keep the others."""
    if MANIFEST.exists():
        old = pd.read_csv(MANIFEST)
        old = old[old["source"] != source]
        df = pd.concat([old, df], ignore_index=True)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(MANIFEST, index=False)


# ---------------------------------------------------------------- Space-Track
SPACETRACK_SOURCE = "Space-Track gp_history"


def dedupe_tles(tles: list[tuple[str, str, str]]) -> list[tuple[str, str, str]]:
    """Drop re-issued element sets: same object + same epoch (to the second) -> keep the newest.

    Space-Track gp_history contains the same element set more than once (re-issues whose
    epochs differ by ~1 ms and whose elements are identical to the printed precision).
    'Newest' = the record that comes last in the file; files downloaded by this module are
    ordered by GP_ID (Space-Track's issue sequence), so last == most recently issued.
    Returns the unique records sorted by epoch.
    """
    keep: dict[tuple[int, datetime], tuple[str, str, str]] = {}
    for rec in tles:
        sat = Satrec.twoline2rv(rec[1], rec[2])
        key = (sat.satnum, round_second(tle_epoch(sat)))
        keep.pop(key, None)              # re-insert so dict order follows the newest record
        keep[key] = rec
    return [keep[k] for k in sorted(keep, key=lambda k: (k[0], k[1]))]


def round_second(dt: datetime) -> datetime:
    return (dt + timedelta(microseconds=500_000)).replace(microsecond=0)


def write_tle_file(path: Path, tles: list[tuple[str, str, str]]) -> None:
    out = []
    for name, l1, l2 in tles:
        if name:
            out.append(name)
        out += [l1, l2]
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


def _history_rows(path: Path, url: str, downloaded: str) -> pd.DataFrame:
    rows = []
    for name, l1, l2 in read_tle_file(path):
        p = orbit_params(l1, l2)
        norad = Satrec.twoline2rv(l1, l2).satnum
        rows.append({
            "name": name.removeprefix("0 ").strip() or str(norad), "norad": norad, "orbit_class": "",
            "source": SPACETRACK_SOURCE, "file": path.relative_to(ROOT).as_posix(),
            "a_km": round(p["a_km"], 3), "e": round(p["e"], 7), "i_deg": round(p["i_deg"], 4),
            "period_min": round(p["period_min"], 3),
            "perigee_km": round(p["perigee_km"], 1), "apogee_km": round(p["apogee_km"], 1),
            "epoch_utc": iso(p["epoch"]), "tle_age_days_at_download": None,
            "url": url, "downloaded_utc": downloaded,
        })
    return pd.DataFrame(rows)


def _replace_manifest_files(df: pd.DataFrame, files: set[str]) -> None:
    """Replace the manifest rows of the given data files, keep all other rows."""
    if MANIFEST.exists():
        old = pd.read_csv(MANIFEST)
        old = old[~old["file"].isin(files)]
        df = pd.concat([old, df], ignore_index=True)
    df.to_csv(MANIFEST, index=False)


def history_files(norad: int) -> list[Path]:
    return sorted(SPACETRACK_DIR.glob(f"{norad}_gp_history_*.tle"))


def load_history(norad: int) -> list[tuple[str, str, str]]:
    """All cached Space-Track TLEs of one object (newest download wins), de-duplicated."""
    tles = []
    for p in history_files(norad):
        tles += read_tle_file(p)
    return dedupe_tles(tles)


def fetch_spacetrack_history(norads: list[int], days: int = 10) -> dict[int, Path]:
    """gp_history of several objects over the last `days` days: ONE login + ONE query
    for all objects not yet cached today. Results are split per object and de-duplicated."""
    SPACETRACK_DIR.mkdir(parents=True, exist_ok=True)
    today = utcnow().strftime("%Y%m%d")
    paths = {n: SPACETRACK_DIR / f"{n}_gp_history_{days}d_{today}.tle" for n in norads}
    missing = [n for n, p in paths.items() if not p.exists()]
    for n in norads:
        if n not in missing:
            print(f"Space-Track: cache hit {paths[n].relative_to(ROOT)}")
    if not missing:
        return paths

    try:
        from dotenv import load_dotenv
        load_dotenv(ROOT / ".env")
    except ImportError:
        pass
    user, pwd = os.environ.get("SPACETRACK_USER"), os.environ.get("SPACETRACK_PASS")
    if not user or not pwd:
        raise RuntimeError("Set SPACETRACK_USER and SPACETRACK_PASS in .env or the environment")

    ids = ",".join(str(n) for n in missing)
    query = (f"/basicspacedata/query/class/gp_history/NORAD_CAT_ID/{ids}"
             f"/EPOCH/%3Enow-{days}/orderby/GP_ID%20asc/format/3le/emptyresult/show")
    with requests.Session() as s:
        s.headers["User-Agent"] = USER_AGENT
        r = s.post(SPACETRACK_BASE + "/ajaxauth/login",
                   data={"identity": user, "password": pwd}, timeout=30)
        if r.status_code != 200 or "Failed" in r.text:
            raise RuntimeError(f"Space-Track login failed (HTTP {r.status_code})")
        r = s.get(SPACETRACK_BASE + query, timeout=60)
        r.raise_for_status()
        s.get(SPACETRACK_BASE + "/ajaxauth/logout", timeout=30)
    downloaded = iso(utcnow())
    tmp = SPACETRACK_DIR / f"_query_{today}.tle"
    tmp.write_text(r.text.strip() + "\n", encoding="utf-8")
    raw = read_tle_file(tmp)
    tmp.unlink()
    frames = []
    for n in missing:
        recs = [t for t in raw if Satrec.twoline2rv(t[1], t[2]).satnum == n]
        uniq = dedupe_tles(recs)
        write_tle_file(paths[n], uniq)
        frames.append(_history_rows(paths[n], SPACETRACK_BASE + query, downloaded))
        print(f"Space-Track: {n}: {len(recs)} TLEs, {len(uniq)} after de-dup -> {paths[n].relative_to(ROOT)}")
    _replace_manifest_files(pd.concat(frames, ignore_index=True),
                            {p.relative_to(ROOT).as_posix() for p in paths.values()})
    return paths


def dedupe_history_files() -> None:
    """Rewrite every cached Space-Track file without duplicates and rebuild its manifest rows
    (URL and download time are kept from the existing manifest)."""
    old = pd.read_csv(MANIFEST) if MANIFEST.exists() else pd.DataFrame(columns=["file"])
    frames, files = [], set()
    for path in sorted(SPACETRACK_DIR.glob("*_gp_history_*.tle")):
        rel = path.relative_to(ROOT).as_posix()
        recs = read_tle_file(path)
        uniq = dedupe_tles(recs)
        write_tle_file(path, uniq)
        meta = old[old["file"] == rel]
        url = meta["url"].iloc[0] if len(meta) else ""
        dl = meta["downloaded_utc"].iloc[0] if len(meta) else ""
        frames.append(_history_rows(path, url, dl))
        files.add(rel)
        print(f"{rel}: {len(recs)} -> {len(uniq)} TLEs")
    if frames:
        _replace_manifest_files(pd.concat(frames, ignore_index=True), files)
        if "source" in old:  # drop rows written by the day-1 version under per-object source names
            m = pd.read_csv(MANIFEST)
            m = m[~(m["source"].str.startswith("Space-Track") & (m["source"] != SPACETRACK_SOURCE))]
            m.to_csv(MANIFEST, index=False)


def report_history(path: Path, targets_days=(1, 3, 7)) -> None:
    tles = dedupe_tles(read_tle_file(path))
    epochs = [round_second(tle_epoch(Satrec.twoline2rv(l1, l2))) for _, l1, l2 in tles]
    now = utcnow()
    print(f"\n{path.name}: {len(epochs)} unique epochs (UTC), age relative to now {iso(now)}:")
    for e in epochs:
        print(f"  {iso(e)}   age {(now - e).total_seconds() / 86400:6.2f} d")
    if not epochs:
        return
    t_ref = epochs[-1]
    print(f"\nReference (newest) epoch t_ref = {iso(t_ref)}")
    for d in targets_days:
        for label, base in (("now", now), ("t_ref", t_ref)):
            target = base - timedelta(days=d)
            best = min(epochs, key=lambda e: abs((e - target).total_seconds()))
            dh = (best - target).total_seconds() / 3600
            print(f"  {label}-{d}d: closest {iso(best)}  (offset {dh:+6.1f} h)")


# ---------------------------------------------------------------- base map
COASTLINE_URL = ("https://raw.githubusercontent.com/nvkelso/natural-earth-vector/"
                 "v5.1.2/geojson/ne_110m_coastline.geojson")
COASTLINE_PATH = RAW_DIR / "naturalearth" / "ne_110m_coastline.geojson"


def fetch_coastline() -> Path:
    """Natural Earth 1:110m coastline (public domain), downloaded once for map figures."""
    if COASTLINE_PATH.exists():
        return COASTLINE_PATH
    COASTLINE_PATH.parent.mkdir(parents=True, exist_ok=True)
    offline_guard(COASTLINE_URL)
    r = requests.get(COASTLINE_URL, headers={"User-Agent": USER_AGENT}, timeout=60)
    r.raise_for_status()
    json.loads(r.text)                                  # must be valid GeoJSON
    COASTLINE_PATH.write_text(r.text, encoding="utf-8")
    (COASTLINE_PATH.parent / "SOURCE.txt").write_text(
        f"Natural Earth 1:110m coastline (public domain)\nurl: {COASTLINE_URL}\n"
        f"downloaded_utc: {iso(utcnow())}\n", encoding="utf-8")
    return COASTLINE_PATH


# ---------------------------------------------------------------- summary
def period_summary() -> bool:
    df = pd.read_csv(MANIFEST)
    df = df[df["source"] == "CelesTrak GP"].copy()
    df["epoch_utc"] = pd.to_datetime(df["epoch_utc"], utc=True)
    df["age_now_d"] = (pd.Timestamp.now(tz="UTC") - df["epoch_utc"]).dt.total_seconds() / 86400
    cols = ["norad", "name", "orbit_class", "period_min", "perigee_km", "apogee_km", "i_deg", "e", "age_now_d"]
    with pd.option_context("display.width", 160, "display.max_rows", 100, "display.float_format", "{:.2f}".format):
        print(df.sort_values("period_min")[cols].to_string(index=False))
    checks = [("ISS", df["norad"] == 25544, 92.0),
              ("GPS", df["name"].str.startswith("GPS"), 718.0),
              ("GEO", df["orbit_class"] == "GEO", 1436.0)]
    ok_all = True
    print("\nPeriod sanity checks (tolerance ±2 %):")
    for label, mask, expect in checks:
        vals = df.loc[mask, "period_min"]
        ok = len(vals) > 0 and bool(((vals - expect).abs() / expect < 0.02).all())
        ok_all &= ok
        print(f"  {label:4s} expected ~{expect:7.1f} min, got {', '.join(f'{v:.1f}' for v in vals)}  "
              f"-> {'PASS' if ok else 'FAIL'}")
    return ok_all


def main() -> None:
    ap = argparse.ArgumentParser(prog="python -m iupass.fetch")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("celestrak")
    c.add_argument("--refresh", action="store_true", help="re-download files older than 2 h")
    st = sub.add_parser("spacetrack", help="gp_history for config tle_age.satellites (one query)")
    st.add_argument("--norad", type=int, nargs="+", default=None)
    st.add_argument("--days", type=int, default=None)
    sub.add_parser("dedupe", help="remove duplicate epochs from cached Space-Track files + manifest")
    sub.add_parser("summary")
    args = ap.parse_args()
    if args.cmd == "celestrak":
        build_celestrak_snapshot(args.refresh)
    elif args.cmd == "spacetrack":
        ta = load_config()["tle_age"]
        norads = args.norad or [int(n) for n in ta["satellites"]]
        for path in fetch_spacetrack_history(norads, args.days or ta["history_days"]).values():
            report_history(path)
    elif args.cmd == "dedupe":
        dedupe_history_files()
    else:
        raise SystemExit(0 if period_summary() else 1)


if __name__ == "__main__":
    main()
