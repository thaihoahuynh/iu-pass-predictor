"""Figures for the report (WP1, WP3). Every function writes into outputs/figures/."""
from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import FIGURES_DIR, MANIFEST, R_EARTH, load_config
from .fetch import fetch_coastline
from .frames import Station, doppler_hz, ecef_to_geodetic, sgp4_teme, teme_to_ecef

CLASS_COLORS = {"VLEO": "tab:red", "LEO": "tab:orange", "MEO": "tab:green", "GEO": "tab:blue"}


def _save(fig, name: str) -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES_DIR / name, dpi=150)
    plt.close(fig)
    print(f"wrote outputs/figures/{name}")


# ------------------------------------------------------------------ WP1
def wp1_perigee_inclination() -> None:
    m = pd.read_csv(MANIFEST)
    m = m[m["source"] == "CelesTrak GP"]
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    for cls, g in m.groupby("orbit_class"):
        ax.scatter(g["i_deg"], g["perigee_km"], s=40, color=CLASS_COLORS[cls], label=f"{cls} ({len(g)})",
                   edgecolor="k", lw=0.4)
        for _, r in g.iterrows():
            ax.annotate(r["name"].split(" (")[0], (r["i_deg"], r["perigee_km"]), fontsize=6,
                        xytext=(3, 2), textcoords="offset points")
    ax.axhline(450, color="0.5", ls=":", lw=1)
    ax.axhline(2000, color="0.5", ls=":", lw=1)
    ax.set_yscale("log")
    ax.set_xlabel("inclination (deg)")
    ax.set_ylabel("perigee altitude (km)")
    ax.set_title("Satellite set: perigee altitude vs inclination (CelesTrak snapshot)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    _save(fig, "wp1_perigee_vs_inclination.png")


# ------------------------------------------------------------------ WP3
def gantt(sched: pd.DataFrame, t0: float, days: float) -> None:
    order = sched.drop_duplicates("norad")[["norad", "name", "orbit_class"]]
    order["k"] = order["orbit_class"].map({"VLEO": 0, "LEO": 1, "MEO": 2, "GEO": 3})
    order = order.sort_values(["k", "norad"]).reset_index(drop=True)
    ypos = {n: i for i, n in enumerate(order["norad"])}
    fig, ax = plt.subplots(figsize=(13, 7))
    cmap, norm = plt.get_cmap("viridis"), plt.Normalize(10, 90)
    for _, p in sched.iterrows():
        x0, w = (p.aos_unix - t0) / 86400, (p.los_unix - p.aos_unix) / 86400
        if p.always_visible:
            ax.barh(ypos[p.norad], w, left=x0, height=0.6, color=cmap(norm(p.max_el_deg)), hatch="//",
                    edgecolor="w", lw=0)
        else:
            ax.barh(ypos[p.norad], max(w, 0.004), left=x0, height=0.6, color=cmap(norm(p.max_el_deg)))
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{r['name']} [{r['orbit_class']}]" for _, r in order.iterrows()], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, days)
    ax.set_xlabel("days since window start (UTC)")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    fig.colorbar(sm, ax=ax, label="max elevation (deg)")
    ax.set_title("7-day pass schedule over IU (mask 10°); hatched = GEO, always visible")
    ax.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    _save(fig, "wp3_pass_gantt_7d.png")


def skyplot(sched, sats, st, norads, dut1) -> None:
    fig, axes = plt.subplots(1, len(norads), subplot_kw={"projection": "polar"}, figsize=(6 * len(norads), 5.8))
    for ax, norad in zip(np.atleast_1d(axes), norads):
        s = sats[norad]
        P = sched[sched.norad == norad]
        cmap = plt.get_cmap("plasma")
        for _, p in P.iterrows():
            t = np.arange(p.aos_unix, p.los_unix, 10.0)
            o = st.observe(s["satrec"], t, dut1)
            ax.plot(np.radians(o["az"]), 90 - o["el"], lw=0.9, color=cmap(min(p.max_el_deg / 90, 1)))
            ax.plot(np.radians(o["az"][0]), 90 - o["el"][0], "o", ms=2.5, color="g")
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_rlim(0, 90)                         # r = 90° − El: 0 = zenith, 90 = horizon
        ax.set_rticks([0, 30, 60, 80])
        ax.set_yticklabels(["90°", "60°", "30°", "10°"], fontsize=7)
        ax.set_title(f"{s['name']}: {len(P)} passes in 7 days\n(green dot = AOS, colour = max El)", fontsize=10)
    _save(fig, "wp3_skyplot.png")


def _small_circle(lat0, lon0, ang_rad, n=361):
    """Points at central angle ang_rad around (lat0, lon0) (spherical approximation)."""
    lat0, lon0 = np.radians(lat0), np.radians(lon0)
    b = np.linspace(0, 2 * np.pi, n)
    lat = np.arcsin(np.sin(lat0) * np.cos(ang_rad) + np.cos(lat0) * np.sin(ang_rad) * np.cos(b))
    lon = lon0 + np.arctan2(np.sin(b) * np.sin(ang_rad) * np.cos(lat0),
                            np.cos(ang_rad) - np.sin(lat0) * np.sin(lat))
    return np.degrees(lat), (np.degrees(lon) + 180) % 360 - 180


def _plot_wrapped(ax, lon, lat, **kw):
    """Break a line where it jumps across ±180°."""
    jumps = np.flatnonzero(np.abs(np.diff(lon)) > 180) + 1
    for seg in np.split(np.arange(len(lon)), jumps):
        if seg.size > 1:
            ax.plot(lon[seg], lat[seg], **kw)
            kw.pop("label", None)                 # legend entry only once


def coverage_half_angle(alt_km: float, mask_deg: float) -> float:
    """λ = arccos(R_E cos ε / (R_E + h)) − ε (Earth central angle of the visibility circle)."""
    e = np.radians(mask_deg)
    return np.arccos(R_EARTH * np.cos(e) / (R_EARTH + alt_km)) - e


def ground_track(sats, st, norads, t0, dut1, hours=24.0) -> None:
    coast = json.loads(fetch_coastline().read_text(encoding="utf-8"))
    fig, axes = plt.subplots(len(norads), 1, figsize=(11, 5.2 * len(norads)))
    for ax, norad in zip(np.atleast_1d(axes), norads):
        s = sats[norad]
        for f in coast["features"]:
            g = f["geometry"]
            lines = g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]
            for ln in lines:
                a = np.asarray(ln)
                ax.plot(a[:, 0], a[:, 1], color="0.55", lw=0.5)
        t = t0 + np.arange(0, hours * 3600, 20.0)
        r_t, v_t = sgp4_teme(s["satrec"], t)
        r_e, v_e = teme_to_ecef(r_t, v_t, t, dut1)
        lat, lon, h = ecef_to_geodetic(r_e)
        el = st.look(r_e)["el"]
        _plot_wrapped(ax, lon, lat, color="tab:blue", lw=0.8, label="ground track (24 h)")
        vis = el >= st.mask
        ax.scatter(lon[vis], lat[vis], s=4, color="tab:red", zorder=3, label="above 10° at IU")
        lam = coverage_half_angle(float(np.mean(h)), st.mask)
        clat, clon = _small_circle(st.lat, st.lon, lam)
        _plot_wrapped(ax, clon, clat, color="k", lw=1.2, ls="--",
                      label=f"10° visibility circle (h = {np.mean(h):.0f} km, λ = {np.degrees(lam):.1f}°)")
        ax.plot(st.lon, st.lat, "k*", ms=12, label="IU station")
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
        ax.set_aspect("equal")
        ax.set_xlabel("longitude (deg)")
        ax.set_ylabel("latitude (deg)")
        ax.set_title(f"{s['name']} ground track, first 24 h of the window (UTC)")
        ax.legend(fontsize=7, loc="lower left")
        ax.grid(alpha=0.3)
    fig.tight_layout()
    _save(fig, "wp3_ground_track.png")


def doppler_curves(sched, sats, st, norad, bands, dut1) -> None:
    P = sched[(sched.norad == norad) & ~sched.truncated]
    picks = {"high pass": P.loc[P.max_el_deg.idxmax()], "low pass": P.loc[P.max_el_deg.idxmin()]}
    s = sats[norad]
    fig, axes = plt.subplots(2, len(bands), figsize=(13, 6.5), sharex=True)
    for (label, p), ls in zip(picks.items(), ("-", "--")):
        t = np.arange(p.aos_unix, p.los_unix, 1.0)
        o = st.observe(s["satrec"], t, dut1)
        x = t - p.tca_unix
        for j, (b, spec) in enumerate(bands.items()):
            fd = doppler_hz(o["range_rate"], spec["f_hz"])
            axes[0, j].plot(x, fd / 1e3, ls=ls, label=f"{label}, max El {p.max_el_deg:.0f}°")
            axes[1, j].plot(x[1:], np.diff(fd), ls=ls)
            axes[0, j].set_title(f"{b} band, f0 = {spec['f_hz'] / 1e6:g} MHz")
    for j in range(len(bands)):
        axes[0, j].set_ylabel("Doppler shift (kHz)")
        axes[1, j].set_ylabel("Doppler rate (Hz/s)")
        axes[1, j].set_xlabel("time from TCA (s)")
        for a in axes[:, j]:
            a.grid(alpha=0.3)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(f"{s['name']}: Doppler and Doppler rate seen from IU (high vs low pass)")
    fig.tight_layout()
    _save(fig, "wp3_doppler_curves.png")


def pass_histograms(sched) -> None:
    P = sched[~sched.always_visible & ~sched.truncated]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    for cls in ("VLEO", "LEO", "MEO"):
        g = P[P.orbit_class == cls]
        axes[0].hist(g.max_el_deg, bins=np.arange(10, 91, 5), alpha=0.55, color=CLASS_COLORS[cls],
                     label=f"{cls} ({len(g)} passes)")
        axes[1].hist(g.duration_min, bins=np.logspace(0, np.log10(800), 40), alpha=0.55,
                     color=CLASS_COLORS[cls], label=cls)
    axes[0].set_xlabel("max elevation (deg)")
    axes[1].set_xlabel("pass duration (min)")
    axes[1].set_xscale("log")
    for a in axes:
        a.set_ylabel("passes")
        a.legend(fontsize=8)
        a.grid(alpha=0.3)
    fig.suptitle("Pass statistics over 7 days, by orbit class")
    fig.tight_layout()
    _save(fig, "wp3_pass_histograms.png")


def wp3_figures(sched: pd.DataFrame, cfg: dict | None = None,
                featured=(25544, 39160)) -> None:
    from .frames import dut1_seconds
    from .passes import load_satellites, window

    cfg = cfg or load_config()
    st = Station.from_config(cfg)
    t0, t1 = window(cfg)
    dut1 = float(dut1_seconds(t0)[0])
    sats = {s["norad"]: s for s in load_satellites(cfg)}
    gantt(sched, t0, (t1 - t0) / 86400)
    skyplot(sched, sats, st, featured, dut1)
    ground_track(sats, st, featured, t0, dut1)
    doppler_curves(sched, sats, st, featured[0], cfg["bands"], dut1)
    pass_histograms(sched)
