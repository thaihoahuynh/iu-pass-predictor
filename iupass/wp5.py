"""WP5 – validation against SatNOGS observations (PROJECT1_PLAN.md §4.5). Offline: reads only the
cache written by `python -m iupass.satnogs candidates` / `select`.

Tier 1  Our pass prediction (station coordinates from SatNOGS + the TLE stored in each
        observation) vs the observation window and max elevation in the SatNOGS metadata.
        NOTE: start/end/max_altitude in SatNOGS metadata are themselves PREDICTIONS made by the
        SatNOGS scheduler – this tier only checks that two predictors agree.

Tier 2  The real measurement is in the waterfall. SatNOGS clients tune out the Doppler predicted
        from the observation's own TLE while recording, so the waterfall shows the RESIDUAL
            r(t) = f_D,true(t) − f_D,TLE(t) + c0          (c0: transmitter/receiver offset).
        If the satellite is Δt ahead of its TLE along track, f_D,true(t) = f_D,TLE(t + Δt), so
            r(t; Δt, c0) = c0 + f_D,TLE(t + Δt) − f_D,TLE(t).
        We extract the signal trace from the PNG, fit (Δt, c0), and get
            measured TCA = TCA_TLE − Δt,   in-track error = v · Δt.

The waterfall PNGs are matplotlib images: the plot box is found from its black frame, the axes are
calibrated from the tick marks (frequency ticks every 10 kHz, centred on 0; time ticks fitted to
the observation length; client ≥ 2.x images also carry a UTC axis that gives absolute time), and
the viridis colours are inverted back to relative power.

    python -m iupass.wp5
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.optimize import least_squares
from sgp4.api import Satrec

from .config import FIGURES_DIR, ROOT, TABLES_DIR
from .frames import Station, doppler_hz, dut1_seconds
from .passes import PassFinder
from .satnogs import CACHE_DIR, load_selected

FM_LIKE = {"SSTV", "FM", "AFSK", "FSK", "GFSK", "GMSK"}   # peak frequency depends on the modulation
TS = lambda s: datetime.fromisoformat(s.replace("Z", "+00:00")).timestamp()
UTC = lambda t: datetime.fromtimestamp(t, tz=timezone.utc).strftime("%Y-%m-%d %H:%M:%S")


# ------------------------------------------------------------------ helpers
def station_horizons() -> dict:
    raw = json.loads((CACHE_DIR / "stations_all.json").read_text(encoding="utf-8"))
    return {s["id"]: float(s.get("min_horizon") or 0.0) for s in raw["items"]}


def obs_satrec(o) -> Satrec:
    return Satrec.twoline2rv(o["tle1"], o["tle2"])


def obs_station(o, horizon: float) -> Station:
    return Station(o["station_lat"], o["station_lng"], float(o["station_alt"] or 0.0), horizon,
                   o["station_name"])


def tle_epoch_unix(sat: Satrec) -> float:
    return (sat.jdsatepoch + sat.jdsatepochF - 2440587.5) * 86400.0


# ------------------------------------------------------------------ tier 1
def tier1(obs: pd.DataFrame) -> pd.DataFrame:
    hz = station_horizons()
    rows = []
    for _, o in obs.iterrows():
        sat, h_now = obs_satrec(o), hz.get(int(o.ground_station), 0.0)
        t0, t1 = TS(o.start), TS(o.end)
        dut1 = float(dut1_seconds(t0)[0])
        # The scheduler's horizon at the time of the observation is not in the metadata (and the
        # station setting may have changed since): infer it from our elevation at the window edges.
        el_edge = obs_station(o, 0.0).observe(sat, np.array([t0, t1]), dut1)["el"]
        h = float(np.round(el_edge.mean())) + 0.0          # + 0.0 turns -0.0 into 0.0
        pf = PassFinder(obs_station(o, h), sat, dut1)
        passes = [pf.refine(p, {}) for p in pf.find(t0 - 1800, t1 + 1800, 20.0)]
        p = max(passes, key=lambda p: min(p["los_unix"], t1) - max(p["aos_unix"], t0))
        rows.append({"obs_id": o.id, "norad": o.norad_cat_id, "station_id": o.ground_station,
                     "station_name": o.station_name, "horizon_now_deg": h_now, "horizon_used_deg": h,
                     "tle_age_h": (t0 - tle_epoch_unix(sat)) / 3600.0,
                     "satnogs_start_utc": o.start, "satnogs_end_utc": o.end,
                     "our_aos_utc": UTC(p["aos_unix"]), "our_los_utc": UTC(p["los_unix"]),
                     "d_aos_s": p["aos_unix"] - t0, "d_los_s": p["los_unix"] - t1,
                     "satnogs_max_el_deg": o.max_altitude, "our_max_el_deg": p["max_el_deg"],
                     "d_max_el_deg": p["max_el_deg"] - o.max_altitude,
                     "satnogs_rise_az_deg": o.rise_azimuth, "our_rise_az_deg": p["az_aos_deg"],
                     "satnogs_set_az_deg": o.set_azimuth, "our_set_az_deg": p["az_los_deg"],
                     "our_el_at_satnogs_start_deg": el_edge[0], "our_el_at_satnogs_end_deg": el_edge[1],
                     "our_tca_utc": UTC(p["tca_unix"]), "tca_unix": p["tca_unix"]})
    df = pd.DataFrame(rows)
    df.to_csv(TABLES_DIR / "wp5_tier1_windows.csv", index=False)
    return df


def tier1_figure(df: pd.DataFrame) -> None:
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.3))
    for (nid, name), g in df.groupby(["norad", "station_name"]):
        lab = f"NORAD {nid} @ {name.split('(')[0].strip()}"
        ax[0].scatter(g.satnogs_max_el_deg, g.our_max_el_deg, s=22, label=lab)
        ax[1].scatter(g.satnogs_max_el_deg, g.d_aos_s, s=22, marker="^", label=f"AOS {lab}")
        ax[1].scatter(g.satnogs_max_el_deg, g.d_los_s, s=22, marker="v", label=f"LOS {lab}")
        ax[2].scatter(g.satnogs_max_el_deg, g.our_el_at_satnogs_start_deg, s=22, marker="^")
        ax[2].scatter(g.satnogs_max_el_deg, g.our_el_at_satnogs_end_deg, s=22, marker="v")
    ax[0].plot([0, 90], [0, 90], "k--", lw=0.8)
    ax[0].set(xlabel="SatNOGS max elevation (deg, predicted)", ylabel="our max elevation (deg)",
              title="max elevation")
    ax[1].set(xlabel="SatNOGS max elevation (deg)", ylabel="ours − SatNOGS (s)",
              title="AOS (▲) / LOS (▼) vs observation window")
    ax[1].axhline(0, color="k", lw=0.8)
    ax[2].set(xlabel="SatNOGS max elevation (deg)", ylabel="our elevation (deg)",
              title="our elevation at SatNOGS start (▲) / end (▼)")
    for a in ax:
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=7)
    ax[1].legend(fontsize=6, ncol=1)
    fig.suptitle("WP5 tier 1 – our prediction vs SatNOGS metadata (both are predictions from the same TLE)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "wp5_tier1_scatter.png", dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------ waterfall image -> data
_VIRIDIS = (matplotlib.colormaps["viridis"](np.linspace(0, 1, 256))[:, :3] * 255).astype(np.float32)


def _invert_viridis(rgb: np.ndarray) -> np.ndarray:
    packed = (rgb[..., 0].astype(np.int64) << 16) | (rgb[..., 1].astype(np.int64) << 8) | rgb[..., 2]
    uniq, inv = np.unique(packed.ravel(), return_inverse=True)
    cols = np.stack([(uniq >> 16) & 255, (uniq >> 8) & 255, uniq & 255], 1).astype(np.float32)
    val = np.empty(len(uniq), np.float32)
    for k in range(0, len(uniq), 20000):
        d = ((cols[k:k + 20000, None, :] - _VIRIDIS[None]) ** 2).sum(-1)
        val[k:k + 20000] = d.argmin(1) / 255.0
    return val[inv].reshape(packed.shape)


def _runs(mask: np.ndarray) -> np.ndarray:
    idx = np.flatnonzero(mask)
    if not len(idx):
        return idx
    groups = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    return np.array([g.mean() for g in groups])


def read_waterfall(path, o) -> dict:
    """Plot-box pixels -> (t_unix per row, f_offset_hz per column, relative power)."""
    a = np.asarray(Image.open(path).convert("RGB")).astype(int)
    H, W, _ = a.shape
    dark = a.sum(2) < 150
    vcols = np.flatnonzero(dark.sum(0) > 0.8 * H)
    hrows = np.flatnonzero(dark.sum(1) > 0.3 * W)
    xl, xr = vcols[vcols < W / 2].max(), vcols[(vcols > W / 2)].min()
    xl0 = vcols[vcols < W / 2].min()
    yt, yb = hrows.min(), hrows.max()
    rows = np.arange(yt + 1, yb)
    cols = np.arange(xl + 1, xr - (1 if dark[H // 2, xr - 1] else 0))
    # frequency axis: bottom ticks every 10 kHz, centre tick = 0
    xt = _runs(dark[yb + 3])
    xt = xt[(xt > xl0 - 1) & (xt < xr + 2)]
    k0 = np.argmin(np.abs(xt - (xl + xr) / 2))
    fk = 10e3 * (np.arange(len(xt)) - k0)
    fpx = np.polyfit(xt, fk, 1)
    # time axes: ticks left (outside left spine) and right (outside right spine)
    left = _runs(dark[yt:yb, xl0 - 3]) + yt
    right = _runs(dark[yt:yb, xr + 3]) + yt
    dur = TS(o["end"]) - TS(o["start"])
    if len(right) >= 2:            # client 2.x: right = seconds, left = UTC minutes
        sec_ticks, utc_ticks = right, left
    else:                          # client 1.x: left = seconds only
        sec_ticks, utc_ticks = left, np.array([])
    sec_ticks = np.sort(sec_ticks)[::-1]                   # bottom (small t) first
    px_per_s = (yb - yt) / dur
    step = min((50, 100, 200, 250, 500), key=lambda s: abs(s * px_per_s - np.median(-np.diff(sec_ticks))))
    m0 = round((yb - sec_ticks[0]) / px_per_s / step)
    sec_vals = step * (m0 + np.arange(len(sec_ticks)))
    tsec = np.polyfit(sec_ticks, sec_vals, 1)
    if len(utc_ticks) >= 2:
        utc_ticks = np.sort(utc_ticks)[::-1]
        t_bottom = TS(o["start"]) + np.polyval(tsec, yb)
        first = np.ceil((t_bottom + 1e-6) / 60.0) * 60.0
        ppx = -np.polyfit(sec_ticks, sec_vals, 1)[0]       # s per px (positive)
        guess = t_bottom + (yb - utc_ticks[0]) * ppx
        first = round((guess - first) / 60.0) * 60.0 + first
        tabs = np.polyfit(utc_ticks, first + 60.0 * np.arange(len(utc_ticks)), 1)
        t_rows, time_src = np.polyval(tabs, rows), "UTC axis of the waterfall"
    else:
        t_rows, time_src = TS(o["start"]) + np.polyval(tsec, rows), "observation start + seconds axis"
    power = _invert_viridis(a[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1])
    return {"t": t_rows, "f": np.polyval(fpx, cols), "p": power, "time_src": time_src,
            "rec_start_lag_s": float(np.polyval(np.polyfit(rows, t_rows, 1), yb) - TS(o["start"]))}


def _normalise(p: np.ndarray) -> np.ndarray:
    z = p - np.median(p, axis=0, keepdims=True)          # receiver passband shape
    z = z - np.median(z, axis=1, keepdims=True)          # per-row gain
    mad = np.median(np.abs(z)) * 1.4826 + 1e-6
    return z / mad


# ------------------------------------------------------------------ tier 2
def residual_model(st: Station, sat: Satrec, t: np.ndarray, f0: float, dut1: float):
    """Returns f(Δt) -> f_D,TLE(t+Δt) − f_D,TLE(t) (Hz) on the grid t."""
    tt = np.arange(t.min() - 200, t.max() + 200, 0.5)
    fd = doppler_hz(st.observe(sat, tt, dut1)["range_rate"], f0)
    base = np.interp(t, tt, fd)
    return lambda dt: np.interp(t + dt, tt, fd) - base, (tt, fd)


def fit_waterfall(o, hz) -> dict:
    sat = obs_satrec(o)
    st = obs_station(o, hz.get(int(o.ground_station), 0.0))
    f0 = float(o.observation_frequency or o.transmitter_downlink_low)
    wf = read_waterfall(ROOT / o.waterfall_file, o)
    t, f, z = wf["t"], wf["f"], _normalise(wf["p"])
    dut1 = float(dut1_seconds(t[0])[0])
    model, (tt, fd) = residual_model(st, sat, t, f0, dut1)
    df_px = f[1] - f[0]
    usable = (f > f.min() + 0.15 * np.ptp(f)) & (f < f.max() - 0.15 * np.ptp(f))   # skip roll-off
    zc = np.where(usable[None, :], np.clip(z, 0, 8), 0.0)
    # matched filter over (Δt, c0): mean normalised power along the model curve
    best = (-np.inf, 0.0, 0.0)
    r_idx = np.arange(len(t))
    for dt in np.arange(-60.0, 60.01, 0.5):
        shape = model(dt) / df_px
        c_idx = np.arange(len(f))[:, None] + np.round(shape)[None, :].astype(int)
        ok = (c_idx >= 0) & (c_idx < len(f))
        score = np.where(ok, zc[r_idx[None, :], np.clip(c_idx, 0, len(f) - 1)], 0).sum(1)
        j = int(score.argmax())
        if score[j] > best[0]:
            best = (score[j], dt, f[0] + j * df_px)
    _, dt0, c00 = best
    # trace points near the best curve, then robust least squares on (Δt, c0)
    pred = c00 + model(dt0)
    pts_t, pts_f = [], []
    for i in range(len(t)):
        win = np.abs(f - pred[i]) < 3.5 * abs(df_px)
        if not win.any():
            continue
        j = np.flatnonzero(win)[np.argmax(z[i, win])]
        if z[i, j] > 5 and usable[j]:
            pts_t.append(i)
            pts_f.append(f[j])
    pts_t, pts_f = np.array(pts_t, int), np.array(pts_f)
    out = {"obs_id": o.id, "norad": o.norad_cat_id, "station_name": o.station_name, "f0_hz": f0,
           "time_source": wf["time_src"], "rec_start_lag_s": wf["rec_start_lag_s"],
           "n_points": len(pts_t), "freq_res_hz": abs(df_px), "time_res_s": float(np.median(np.abs(np.diff(t))))}
    tca_tle = PassFinder(st, sat, dut1).refine(
        max(PassFinder(st, sat, dut1).find(t.min() - 900, t.max() + 900, 20.0),
            key=lambda p: p["los"] - p["aos"]), {})
    vel = float(np.linalg.norm(st.observe(sat, np.array([tca_tle["tca_unix"]]), dut1)["v_teme"]))
    # Systematic timing uncertainty: without a UTC axis the recording start must be assumed equal to
    # the scheduled start; client 2.x UTC axes show it is really 1.5-2 s late -> ±2 s. With a UTC
    # axis only the axis calibration remains (half a waterfall row).
    sys_dt = 2.0 if wf["time_src"].startswith("observation start") else 0.5 * out["time_res_s"]
    out.update({"purpose": o.get("purpose", ""), "sys_dt_s": sys_dt})
    out.update({"tca_tle_utc": UTC(tca_tle["tca_unix"]), "max_el_deg": tca_tle["max_el_deg"],
                "tle_age_h": (t.mean() - tle_epoch_unix(sat)) / 3600.0, "v_km_s": vel})
    if len(pts_t) >= 25:
        sub = lambda dt: model(dt)[pts_t]
        res = least_squares(lambda x: x[1] + sub(x[0]) - pts_f, [dt0, c00], loss="soft_l1",
                            f_scale=2 * abs(df_px), diff_step=[1e-3, 1e-3])
        J = res.jac
        rms = float(np.sqrt(np.mean(res.fun ** 2)))
        cov = np.linalg.pinv(J.T @ J) * rms ** 2
        dt, c0 = res.x
        sdt = float(np.sqrt(cov[0, 0]))
        out.update({"dt_s": dt, "sigma_dt_s": sdt, "c0_hz": c0, "rms_hz": rms,
                    "tca_measured_utc": UTC(tca_tle["tca_unix"] - dt),
                    "in_track_km": vel * dt, "sigma_in_track_km": vel * sdt,
                    "sys_in_track_km": vel * sys_dt,
                    "amp_hz": float(np.ptp(model(dt)))})
        tp = t[pts_t] - (tca_tle["tca_unix"] - dt)
        reasons = []
        if rms > 1.5 * abs(df_px):
            reasons.append(f"rms {rms:.0f} Hz > 1.5 px: trace shape not explained by an along-track shift")
        if not ((tp < -30).sum() >= 10 and (tp > 30).sum() >= 10):
            reasons.append("trace does not cover both sides of TCA")
        if (np.abs(tp) < 60).sum() < 20:
            reasons.append("too few points within ±60 s of TCA, where the residual is sensitive to Δt")
        if str(o.get("transmitter_mode")) in FM_LIKE:
            reasons.append(f"{o.transmitter_mode} is FM-type: the strongest component moves with the "
                           "modulation (e.g. SSTV tones 1.2-2.3 kHz), not only with Doppler")
        out["accepted"] = not reasons
        out["note"] = "; ".join(reasons)
    else:
        out["accepted"] = False
        dt, c0 = dt0, c00
        out.update({"dt_s": np.nan, "note": "no continuous trace (burst telemetry / too weak)"})
    out["_plot"] = {"t": t, "f": f, "z": z, "pts": (t[pts_t] if len(pts_t) else []), "ptsf": pts_f,
                    "model": model, "dt": dt, "c0": c0, "tt": tt, "fd": fd,
                    "tca_tle": tca_tle["tca_unix"], "name": str(o.tle0).removeprefix("0 ")}
    return out


def overlay_figure(r: dict, path) -> None:
    P = r["_plot"]
    t0 = P["t"].min()
    fig, ax = plt.subplots(1, 2, figsize=(12, 6.5), gridspec_kw={"width_ratios": [1.4, 1]}, sharey=True)
    ext = [P["f"][0] / 1e3, P["f"][-1] / 1e3, P["t"][-1] - t0, P["t"][0] - t0]
    ax[0].imshow(np.clip(P["z"], -2, 8), aspect="auto", extent=ext, cmap="viridis", interpolation="nearest")
    ax[0].set_ylim(0, P["t"].max() - t0)
    y = P["t"] - t0
    ax[0].plot((P["c0"] + 0 * y) / 1e3, y, "w--", lw=1, label="perfect TLE (Δt = 0)")
    if np.isfinite(r.get("dt_s", np.nan)):
        ax[0].plot((P["c0"] + P["model"](P["dt"])) / 1e3, y, "r-", lw=1.2,
                   label=f"fitted residual, Δt = {r['dt_s']:+.2f} ± {r['sigma_dt_s']:.2f} s"
                         + ("" if r["accepted"] else "  (REJECTED)"))
        ax[0].plot(np.asarray(P["ptsf"]) / 1e3, np.asarray(P["pts"]) - t0, ".", ms=2, color="orange",
                   label="trace points used in fit")
    ax[0].set(xlabel="frequency offset in waterfall (kHz)", ylabel=f"seconds after {UTC(t0)} UTC",
              title=f"SatNOGS obs {r['obs_id']} – {P['name']} @ {r['station_name']}\n"
                    "(waterfall is already Doppler-corrected with the observation TLE)")
    ax[0].legend(fontsize=7, loc="upper left")
    if r.get("note"):
        ax[0].text(0.02, 0.02, r["note"], transform=ax[0].transAxes, fontsize=7, color="w", wrap=True)
    m = (P["tt"] >= P["t"].min()) & (P["tt"] <= P["t"].max())
    ax[1].plot(P["fd"][m] / 1e3, P["tt"][m] - t0, "b-", label=f"predicted Doppler at {r['f0_hz'] / 1e6:.3f} MHz\n(removed by the client)")
    ax[1].axhline(P["tca_tle"] - t0, color="b", ls=":", lw=1, label=f"TCA from TLE {r['tca_tle_utc'][11:]}")
    if r["accepted"]:
        ax[1].axhline(P["tca_tle"] - r["dt_s"] - t0, color="r", lw=1,
                      label=f"TCA measured {r['tca_measured_utc'][11:]}\nin-track {r['in_track_km']:+.1f} ± {r['sigma_in_track_km']:.1f} (stat.)"
                            f" ± {r['sys_in_track_km']:.1f} (syst.) km")
    ax[1].axvline(0, color="k", lw=0.6)
    ax[1].set(xlabel="Doppler (kHz)", title="Predicted Doppler (our ρ̇, observation TLE)")
    ax[1].legend(fontsize=7, loc="upper right")
    for a in ax:
        a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def tier2(obs: pd.DataFrame) -> pd.DataFrame:
    hz = station_horizons()
    res = [fit_waterfall(o, hz) for _, o in obs[obs.waterfall_file.notna()].iterrows()]
    for r in res:
        overlay_figure(r, FIGURES_DIR / f"wp5_waterfall_{r['obs_id']}.png")
    df = pd.DataFrame([{k: v for k, v in r.items() if k != "_plot"} for r in res])
    df.to_csv(TABLES_DIR / "wp5_tier2_waterfall_fits.csv", index=False)
    return df


def run() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")     # notes contain Δ, ± (cp1252 consoles)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    obs = load_selected()
    t1 = tier1(obs)
    tier1_figure(t1)
    with pd.option_context("display.width", 200, "display.precision", 2):
        print("Tier 1 (SatNOGS metadata = predicted values):")
        print(t1[["obs_id", "norad", "horizon_used_deg", "tle_age_h", "d_aos_s", "d_los_s", "satnogs_max_el_deg",
                  "d_max_el_deg", "our_el_at_satnogs_start_deg", "our_el_at_satnogs_end_deg"]].to_string(index=False))
        print(t1.groupby("norad")[["d_aos_s", "d_los_s", "d_max_el_deg"]].agg(["median", lambda x: x.abs().max()]))
        t2 = tier2(obs)
        print("\nTier 2 (waterfall residual Doppler fits):")
        cols = [c for c in ["obs_id", "norad", "max_el_deg", "tle_age_h", "time_source", "rec_start_lag_s",
                            "n_points", "dt_s", "sigma_dt_s", "sys_dt_s", "in_track_km", "sigma_in_track_km",
                            "sys_in_track_km", "c0_hz",
                            "rms_hz", "accepted", "note"] if c in t2]
        print(t2[cols].to_string(index=False))


if __name__ == "__main__":
    run()
