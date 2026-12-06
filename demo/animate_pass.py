"""Demo animation (PROJECT1_PLAN.md §8): one high ISS pass over IU.

Left: ground track with the 10° visibility circle; right-top: sky plot; right-bottom: Doppler
in UHF/S/X with a moving cursor. Title shows Vietnam time and current Az/El/Range.
Writes outputs/figures/demo_pass.mp4 when ffmpeg is available, otherwise demo_pass.gif.

    .venv\\Scripts\\python demo\\animate_pass.py [--norad 25544]
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import animation

from iupass.config import FIGURES_DIR, load_config
from iupass.fetch import fetch_coastline
from iupass.frames import Station, doppler_hz, dut1_seconds, ecef_to_geodetic
from iupass.passes import SCHEDULE_CSV, load_satellites
from iupass.plots import _small_circle, coverage_half_angle

VN = timezone(timedelta(hours=7))


def main(norad: int = 25544, step_s: float = 5.0, margin_s: float = 180.0) -> Path:
    cfg = load_config()
    st = Station.from_config(cfg)
    sched = pd.read_csv(SCHEDULE_CSV)
    P = sched[(sched.norad == norad) & ~sched.truncated]
    p = P.loc[P.max_el_deg.idxmax()]
    sat = {s["norad"]: s for s in load_satellites(cfg)}[norad]
    dut1 = float(dut1_seconds(p.aos_unix)[0])
    t = np.arange(p.aos_unix - margin_s, p.los_unix + margin_s, step_s)
    o = st.observe(sat["satrec"], t, dut1)
    lat, lon, h = ecef_to_geodetic(o["r_ecef"])
    vis = o["el"] >= st.mask
    track_t = np.arange(p.aos_unix - 2700, p.los_unix + 2700, 20.0)
    ot = st.observe(sat["satrec"], track_t, dut1)
    tlat, tlon, _ = ecef_to_geodetic(ot["r_ecef"])

    fig = plt.figure(figsize=(13, 6.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.6, 1])
    ax_map = fig.add_subplot(gs[:, 0])
    ax_sky = fig.add_subplot(gs[0, 1], projection="polar")
    ax_dop = fig.add_subplot(gs[1, 1])

    coast = json.loads(fetch_coastline().read_text(encoding="utf-8"))
    for f in coast["features"]:
        g = f["geometry"]
        for ln in (g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]):
            a = np.asarray(ln)
            ax_map.plot(a[:, 0], a[:, 1], color="0.6", lw=0.5)
    jumps = np.flatnonzero(np.abs(np.diff(tlon)) > 180) + 1
    for seg in np.split(np.arange(len(tlon)), jumps):
        ax_map.plot(tlon[seg], tlat[seg], color="tab:blue", lw=0.8, alpha=0.6)
    clat, clon = _small_circle(st.lat, st.lon, coverage_half_angle(float(h.mean()), st.mask))
    ax_map.plot(clon, clat, "k--", lw=1)
    ax_map.plot(st.lon, st.lat, "k*", ms=12)
    ax_map.set_xlim(st.lon - 60, st.lon + 60)
    ax_map.set_ylim(st.lat - 45, st.lat + 45)
    ax_map.set_aspect("equal")
    ax_map.set_xlabel("longitude (deg)")
    ax_map.set_ylabel("latitude (deg)")
    dot, = ax_map.plot([], [], "o", ms=9)

    ax_sky.set_theta_zero_location("N")
    ax_sky.set_theta_direction(-1)
    ax_sky.set_rlim(0, 90)
    ax_sky.set_rticks([0, 30, 60, 80])
    ax_sky.set_yticklabels(["90°", "60°", "30°", "10°"], fontsize=7)
    ax_sky.plot(np.radians(o["az"][vis]), 90 - o["el"][vis], color="0.7", lw=1)
    sky_dot, = ax_sky.plot([], [], "ro", ms=7)

    x = (t - p.tca_unix)
    for b, spec in cfg["bands"].items():
        fd = np.where(vis, doppler_hz(o["range_rate"], spec["f_hz"]) / 1e3, np.nan)
        ax_dop.plot(x, fd, label=f"{b} {float(spec['f_hz']) / 1e6:g} MHz")
    ax_dop.set_yscale("symlog", linthresh=1)
    ax_dop.set_xlabel("time from TCA (s)")
    ax_dop.set_ylabel("Doppler (kHz)")
    ax_dop.grid(alpha=0.3)
    ax_dop.legend(fontsize=7, loc="upper right")
    cursor = ax_dop.axvline(x[0], color="k", lw=1)
    title = fig.suptitle("")
    fig.tight_layout()

    def update(k):
        c = "tab:red" if vis[k] else "0.4"
        dot.set_data([lon[k]], [lat[k]])
        dot.set_color(c)
        sky_dot.set_data([np.radians(o["az"][k])], [90 - max(o["el"][k], 0.0)])
        sky_dot.set_visible(bool(vis[k]))
        cursor.set_xdata([x[k], x[k]])
        title.set_text(f"{sat['name']} over IU — {datetime.fromtimestamp(t[k], tz=VN):%Y-%m-%d %H:%M:%S} "
                       f"(UTC+7)   Az {o['az'][k]:5.1f}°  El {o['el'][k]:5.1f}°  Range {o['range'][k]:6.0f} km")
        return dot, sky_dot, cursor, title

    anim = animation.FuncAnimation(fig, update, frames=len(t), interval=80, blit=False)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    if animation.writers.is_available("ffmpeg"):
        out = FIGURES_DIR / "demo_pass.mp4"
        anim.save(out, writer=animation.FFMpegWriter(fps=12, bitrate=2400), dpi=110)
    else:
        out = FIGURES_DIR / "demo_pass.gif"
        anim.save(out, writer=animation.PillowWriter(fps=12), dpi=70)
    plt.close(fig)
    print(f"wrote {out} ({len(t)} frames)")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--norad", type=int, default=25544)
    main(ap.parse_args().norad)
