"""SatNOGS Network API: nearest online stations to IU and 'good' observation counts (WP5).

Usage:
    python -m iupass.satnogs stations [--top 10]
    python -m iupass.satnogs candidates [--stations 5 --max-pages 10]

Every API response is cached under data/raw/satnogs/ so re-runs make no network requests.
Only VLEO/LEO satellites are queried: SatNOGS stations (UHF/VHF amateur) essentially never
observe MEO/GEO navigation or broadcast satellites.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from datetime import datetime, timezone

import pandas as pd
import requests

from .config import RAW_DIR, R_EARTH, TABLES_DIR, load_config

API = "https://network.satnogs.org/api"
CACHE_DIR = RAW_DIR / "satnogs"
USER_AGENT = "iupass-student-project (PH035IU course work)"
REQUEST_GAP_S = 1.0
MAX_THROTTLE_WAIT_S = 120   # anonymous quota is ~60 requests/hour; longer waits abort the run


class Throttled(RuntimeError):
    def __init__(self, delay_s: float):
        super().__init__(f"SatNOGS throttled this client for {delay_s:.0f} s")
        self.delay_s = delay_s

_session: requests.Session | None = None
_last_request = 0.0


def _http() -> requests.Session:
    global _session
    if _session is None:
        _session = requests.Session()
        _session.headers["User-Agent"] = USER_AGENT
    return _session


def _get(url: str, params: dict | None = None) -> requests.Response:
    """Rate-limited GET with simple 429 back-off."""
    global _last_request
    for attempt in range(5):
        wait = REQUEST_GAP_S - (time.time() - _last_request)
        if wait > 0:
            time.sleep(wait)
        r = _http().get(url, params=params, timeout=60)
        _last_request = time.time()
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


def count_good(station_id: int, norad: int, max_pages: int) -> tuple[int, bool]:
    """Number of status=good observations (capped at max_pages × 25) and whether the cap was hit.

    Note: the API filter is `norad_cat_id`; `satellite__norad_cat_id` is silently ignored
    (returns every observation of the station), so results are checked below.
    """
    key = f"obs_good_gs{station_id}_{norad}_p{max_pages}"
    params = {"ground_station": station_id, "norad_cat_id": norad, "status": "good"}
    res = _cached_pages(key, f"{API}/observations/", params, max_pages)
    wrong = {o["norad_cat_id"] for o in res["items"]} - {norad}
    bad_station = {o["ground_station"] for o in res["items"]} - {station_id}
    if wrong or bad_station:
        raise RuntimeError(f"SatNOGS filter not applied for gs={station_id} norad={norad}: "
                           f"got norad {sorted(wrong)[:5]}, stations {sorted(bad_station)[:5]}")
    return len(res["items"]), res["truncated"]


def build_candidates(n_stations: int = 5, max_pages: int = 1) -> pd.DataFrame:
    sats = [s for s in load_config()["satellites"] if s["orbit_class"] in ("VLEO", "LEO")]
    stations = nearest_online_stations(top=n_stations)
    rows, throttled = [], None
    for _, st in stations.iterrows():
        for s in sats:
            n, capped = None, None
            if throttled is None:
                try:
                    n, capped = count_good(int(st.station_id), int(s["norad"]), max_pages)
                except Throttled as exc:
                    throttled = exc
            rows.append({"station_id": st.station_id, "station_name": st.station_name,
                         "distance_km": st.distance_km, "norad": s["norad"], "sat_name": s["name"],
                         "orbit_class": s["orbit_class"], "n_good": n, "capped": capped})
    if throttled:
        print(f"WARNING: {throttled}; table is partial (n_good empty). Re-run later: "
              "cached queries are not repeated.")
    df = pd.DataFrame(rows).sort_values(["n_good", "distance_km"], ascending=[False, True])
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    out = TABLES_DIR / "satnogs_candidates.csv"
    df.to_csv(out, index=False)
    print(f"wrote {out}")
    return df


def main() -> None:
    ap = argparse.ArgumentParser(prog="python -m iupass.satnogs")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stations")
    s.add_argument("--top", type=int, default=10)
    c = sub.add_parser("candidates")
    c.add_argument("--stations", type=int, default=5)
    c.add_argument("--max-pages", type=int, default=1,
                   help="pages of 25 per (station, satellite); 1 page = count capped at 25")
    args = ap.parse_args()
    with pd.option_context("display.width", 160, "display.max_colwidth", 40):
        if args.cmd == "stations":
            print(nearest_online_stations(args.top).to_string(index=False))
        else:
            df = build_candidates(args.stations, args.max_pages)
            print(df.head(15).to_string(index=False))
            per_station = df.groupby(["station_id", "station_name", "distance_km"])["n_good"].sum()
            print("\nTotal 'good' observations of listed VLEO/LEO satellites per station:")
            print(per_station.sort_values(ascending=False).to_string())


if __name__ == "__main__":
    main()
