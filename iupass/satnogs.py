"""SatNOGS Network API: nearest online stations to IU and 'good' observation counts (WP5).

Usage:
    python -m iupass.satnogs stations [--top 10]
    python -m iupass.satnogs [--offline] candidates [--stations 3 --max-pages 5]
    python -m iupass.satnogs [--offline] select     # newest 15 obs of the top-2 satellites + 3 waterfalls each

Every API response is cached under data/raw/satnogs/ so re-runs make no network requests.
One query per station (status=good, all satellites, <= 5 pages of 25, >= 2 s between requests);
satellites are counted locally - no station x satellite grid, which the anonymous quota
(~60 requests/hour) cannot afford. Waterfall PNGs are static files on SatNOGS object storage.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
from datetime import datetime, timezone

import pandas as pd
import requests

from .config import RAW_DIR, R_EARTH, TABLES_DIR, load_config

API = "https://network.satnogs.org/api"
CACHE_DIR = RAW_DIR / "satnogs"
USER_AGENT = "iupass-student-project (PH035IU course work)"
REQUEST_GAP_S = 2.0
MAX_THROTTLE_WAIT_S = 120   # anonymous quota is ~60 requests/hour; longer waits abort the run


class Throttled(RuntimeError):
    def __init__(self, delay_s: float):
        super().__init__(f"SatNOGS throttled this client for {delay_s:.0f} s")
        self.delay_s = delay_s

OFFLINE = os.environ.get("IUPASS_OFFLINE") == "1"   # set by --offline (run_all.py): a cache miss is an error, never a request

_session: requests.Session | None = None
_last_request = 0.0
N_REQUESTS = 0    # network requests made in this process (printed by the CLI)
CONTINUOUS_MODES = {"SSTV", "FM", "CW", "APT", "LRPT", "BPSK"}   # leave a near-continuous trace


def _http() -> requests.Session:
    global _session
    if _session is None:
        _session = requests.Session()
        _session.headers["User-Agent"] = USER_AGENT
    return _session


def _get(url: str, params: dict | None = None) -> requests.Response:
    """Rate-limited GET with simple 429 back-off."""
    global _last_request, N_REQUESTS
    if OFFLINE:
        raise RuntimeError(f"--offline: {url} is not in the cache {CACHE_DIR}")
    for attempt in range(5):
        wait = REQUEST_GAP_S - (time.time() - _last_request)
        if wait > 0:
            time.sleep(wait)
        r = _http().get(url, params=params, timeout=60)
        _last_request = time.time()
        N_REQUESTS += 1
        if r.status_code == 429:
            delay = float(r.headers.get("Retry-After", 30))
            if delay > MAX_THROTTLE_WAIT_S:
                raise Throttled(delay)
            print(f"  429 from SatNOGS, sleeping {delay:.0f} s")
            time.sleep(delay)
            continue
        r.raise_for_status()
        return r
    raise RuntimeError(f"SatNOGS kept rate-limiting {url}")


def _cached_pages(key: str, url: str, params: dict | None, max_pages: int | None) -> dict:
    """Follow Link: rel=next pagination; cache all fetched pages as one JSON file."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    path = CACHE_DIR / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    items, pages, next_url, next_params = [], 0, url, params
    while next_url and (max_pages is None or pages < max_pages):
        r = _get(next_url, next_params)
        data = r.json()
        items.extend(data["results"] if isinstance(data, dict) and "results" in data else data)
        pages += 1
        next_url, next_params = r.links.get("next", {}).get("url"), None
    out = {"url": url, "params": params, "pages": pages, "truncated": bool(next_url),
           "fetched_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "items": items}
    path.write_text(json.dumps(out), encoding="utf-8")
    return out


def haversine_km(lat1, lon1, lat2, lon2) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * R_EARTH * math.asin(math.sqrt(a))


def nearest_online_stations(top: int = 10) -> pd.DataFrame:
    cfg = load_config()["station"]
    raw = _cached_pages("stations_all", f"{API}/stations/", None, max_pages=None)
    rows = []
    for s in raw["items"]:
        if str(s.get("status", "")).lower() != "online" or s.get("lat") is None:
            continue
        rows.append({"station_id": s["id"], "station_name": s["name"],
                     "lat": s["lat"], "lon": s["lng"], "alt_m": s.get("altitude"),
                     "observations_total": s.get("observations"),
                     "distance_km": round(haversine_km(cfg["lat_deg"], cfg["lon_deg"], s["lat"], s["lng"]), 1)})
    df = pd.DataFrame(rows).sort_values("distance_km").reset_index(drop=True)
    print(f"SatNOGS: {len(raw['items'])} stations in API, {len(df)} online "
          f"(station list fetched {raw['fetched_utc']})")
    return df.head(top)


def station_good_obs(station_id: int, max_pages: int = 5) -> dict:
    """status=good observations of one station (all satellites), newest first, <= max_pages × 25.

    One query per station instead of a station × satellite grid (the anonymous quota is small).
    """
    key = f"obs_good_gs{station_id}_p{max_pages}"
    params = {"ground_station": station_id, "status": "good"}
    res = _cached_pages(key, f"{API}/observations/", params, max_pages)
    bad = {o["ground_station"] for o in res["items"]} - {station_id}
    if bad:
        raise RuntimeError(f"ground_station filter not applied: got stations {sorted(bad)[:5]}")
    return res


def build_candidates(n_stations: int = 3, max_pages: int = 5) -> pd.DataFrame:
    """Count good observations per NORAD ID locally, for the n nearest online stations."""
    listed = {int(s["norad"]): s for s in load_config()["satellites"]}
    rows = []
    for _, st in nearest_online_stations(top=n_stations).iterrows():
        res = station_good_obs(int(st.station_id), max_pages)
        obs = pd.DataFrame(res["items"])
        if obs.empty:
            continue
        for norad, g in obs.groupby("norad_cat_id"):
            rows.append({"station_id": st.station_id, "station_name": st.station_name,
                         "distance_km": st.distance_km, "norad": int(norad),
                         "sat_name": str(g["tle0"].dropna().iloc[0]).removeprefix("0 ").strip()
                         if g["tle0"].notna().any() else "",
                         "in_config": int(norad) in listed, "n_good": len(g),
                         "max_el_best_deg": g["max_altitude"].max(),
                         "first_start_utc": g["start"].min(), "last_start_utc": g["start"].max(),
                         "station_obs_fetched": len(obs), "pages": res["pages"],
                         "capped": res["truncated"], "fetched_utc": res["fetched_utc"]})
    df = pd.DataFrame(rows).sort_values(["n_good", "distance_km"], ascending=[False, True])
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    out = TABLES_DIR / "satnogs_candidates.csv"
    df.to_csv(out, index=False)
    print(f"wrote {out} ({len(df)} station-satellite pairs)")
    return df


def select_observations(n_sats: int = 2, n_obs: int = 15, n_waterfalls: int = 3) -> pd.DataFrame:
    """Pick the n_sats (station, satellite) pairs with most good observations; keep the n_obs
    newest observations of each (full metadata, from the cached station listing - no new API
    request) and download the waterfall PNGs of the n_waterfalls highest-elevation ones."""
    cand = pd.read_csv(TABLES_DIR / "satnogs_candidates.csv")
    picks = cand.drop_duplicates("norad").head(n_sats)
    keep = []
    for _, c in picks.iterrows():
        items = station_good_obs(int(c.station_id), int(c.pages))["items"]
        obs = sorted((o for o in items if o["norad_cat_id"] == c.norad),
                     key=lambda o: o["start"], reverse=True)[:n_obs]
        top = sorted(obs, key=lambda o: -(o["max_altitude"] or 0))[:n_waterfalls]
        for o in obs:
            o["waterfall_file"] = None
            if o in top and o.get("waterfall"):
                o["waterfall_file"] = download_waterfall(o)
        keep += obs
    for o in keep:
        o["purpose"] = "top-2 satellites"
    keep += utc_axis_observations(n_waterfalls)
    path = CACHE_DIR / "wp5_observations.json"
    path.write_text(json.dumps(keep, indent=1), encoding="utf-8")
    df = pd.DataFrame(keep)
    print(f"wrote {path}: {len(df)} observations; waterfalls: {df.waterfall_file.notna().sum()}")
    return df


def utc_axis_observations(n: int = 3) -> list[dict]:
    """Recent good observations recorded by client >= 2 (waterfall with a UTC axis, so no
    assumption on the recording start) of satellites in config.yaml with a near-continuous
    signal; the n highest passes, from the cached station listings (no new API query)."""
    listed = {int(s["norad"]) for s in load_config()["satellites"]}
    pool = []
    for path in sorted(CACHE_DIR.glob("obs_good_gs*_p*.json")):
        pool += json.loads(path.read_text(encoding="utf-8"))["items"]
    ok = [o for o in pool if o["norad_cat_id"] in listed and str(o.get("client_version", "")).startswith("2")
          and o.get("transmitter_mode") in CONTINUOUS_MODES and o.get("waterfall_status") == "with-signal"
          and o.get("waterfall")]
    top = sorted(ok, key=lambda o: -(o["max_altitude"] or 0))[:n]
    for o in top:
        o["waterfall_file"] = download_waterfall(o)
        o["purpose"] = "UTC-axis check (client 2.x, continuous signal)"
    print(f"UTC-axis candidates: {len(ok)} in cache, using {len(top)}: "
          f"{[(o['id'], o['norad_cat_id'], o['transmitter_mode'], o['max_altitude']) for o in top]}")
    return top


def download_waterfall(o: dict) -> str:
    """Waterfall PNG (static file on SatNOGS object storage, not an API call); cached."""
    wdir = CACHE_DIR / "waterfalls"
    wdir.mkdir(parents=True, exist_ok=True)
    path = wdir / f"waterfall_{o['id']}.png"
    if not path.exists():
        r = _get(o["waterfall"])
        path.write_bytes(r.content)
        print(f"  downloaded {path.name} ({len(r.content) / 1e3:.0f} kB)")
    return str(path.relative_to(RAW_DIR.parent.parent)).replace("\\", "/")


def load_selected() -> pd.DataFrame:
    return pd.DataFrame(json.loads((CACHE_DIR / "wp5_observations.json").read_text(encoding="utf-8")))


def main() -> None:
    global OFFLINE
    ap = argparse.ArgumentParser(prog="python -m iupass.satnogs")
    ap.add_argument("--offline", action="store_true", help="use the cache only; fail on a cache miss")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stations")
    s.add_argument("--top", type=int, default=10)
    c = sub.add_parser("candidates")
    c.add_argument("--stations", type=int, default=3)
    c.add_argument("--max-pages", type=int, default=5, help="pages of 25 observations per station")
    sub.add_parser("select")
    args = ap.parse_args()
    OFFLINE = OFFLINE or args.offline
    with pd.option_context("display.width", 160, "display.max_colwidth", 40):
        if args.cmd == "select":
            df = select_observations()
            print(f"network requests this run: {N_REQUESTS}")
            print(df[["id", "norad_cat_id", "station_name", "start", "end", "max_altitude",
                      "waterfall_status", "waterfall_file"]].to_string(index=False))
            return
        if args.cmd == "stations":
            print(nearest_online_stations(args.top).to_string(index=False))
        else:
            df = build_candidates(args.stations, args.max_pages)
            print(f"network requests this run: {N_REQUESTS}")
            print(df.head(15).to_string(index=False))
            per_station = df.groupby(["station_id", "station_name", "distance_km"])["n_good"].sum()
            print("\nTotal 'good' observations of listed VLEO/LEO satellites per station:")
            print(per_station.sort_values(ascending=False).to_string())


if __name__ == "__main__":
    main()
