"""WP4 – how long is a TLE good enough to point an antenna? (answers the research question)

For each satellite in config tle_age.satellites (Space-Track gp_history, data/raw/spacetrack):
  * reference = newest TLE (epoch t_ref); "truth" in the window t_ref ± 12 h, where the newest
    TLE is most reliable (it is NOT ground truth itself: ~1 km for LEO);
  * every older TLE (age = t_ref − epoch_old, 0.2–10 days) is propagated to the same times;
  * errors: position in the reference R/I/C frame; pointing error from IU = angle between the
    two lines of sight (only while the reference is above the mask); X-band Doppler error
    Δf = f0·Δρ̇/c; in-track error as a timing error Δt = Δs_in-track / v.
Pointing works if the error < HPBW/2 (≈ 3 dB loss, L ≈ 12·(Δθ/θ3dB)² dB).
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sgp4.api import Satrec

from .config import C_LIGHT, FIGURES_DIR, TABLES_DIR, load_config
from .fetch import load_history, tle_epoch
from .frames import Station, angle_between, dut1_seconds, sgp4_teme, teme_to_ecef
from .kepler import ric_errors
from .plots import CLASS_COLORS


def hpbw_deg(cfg: dict) -> dict[str, float]:
    out = {}
    for b, spec in cfg["bands"].items():
        if "hpbw_deg" in spec:
            out[b] = float(spec["hpbw_deg"])
        else:
            lam_m = C_LIGHT * 1000.0 / float(spec["f_hz"])
            out[b] = 70.0 * lam_m / float(spec["dish_diameter_m"])
    return out


def _state(sat: Satrec, t, st: Station, dut1: float) -> dict:
    r_t, v_t = sgp4_teme(sat, t)
    r_e, v_e = teme_to_ecef(r_t, v_t, t, dut1)
    o = st.look(r_e, v_e)
    o.update(r_teme=r_t, v_teme=v_t)
    return o


def detect_maneuvers(epochs: np.ndarray, sats: list[Satrec], k_sigma: float = 8.0,
                     floor_km: float = 0.05) -> list[dict]:
    """Flag jumps of the mean semi-major axis between consecutive TLEs.

    Drag makes `a` decay smoothly; a burn makes it step. A jump is flagged when
    |Δa| > max(floor_km, k_sigma × median |Δa|) (median = TLE-to-TLE noise + drag trend).
    """
    from .config import MU_EARTH
    order = np.argsort(epochs)
    ep = epochs[order]
    a = np.array([(MU_EARTH / (sats[k].no_kozai / 60.0) ** 2) ** (1 / 3) for k in order])
    da = np.diff(a)
    if da.size < 3:
        return []
    thr = max(floor_km, k_sigma * np.median(np.abs(da)))
    return [{"between_utc": (pd.Timestamp(ep[j], unit="s", tz="UTC").strftime("%m-%d %H:%M"),
                             pd.Timestamp(ep[j + 1], unit="s", tz="UTC").strftime("%m-%d %H:%M")),
             "t_unix": 0.5 * (ep[j] + ep[j + 1]), "da_km": float(da[j])}
            for j in np.flatnonzero(np.abs(da) > thr)]


def study_satellite(norad: int, cfg: dict, st: Station) -> tuple[pd.DataFrame, dict]:
    ta = cfg["tle_age"]
    hist = load_history(norad)
    sats = [Satrec.twoline2rv(l1, l2) for _, l1, l2 in hist]
    epochs = np.array([tle_epoch(s).timestamp() for s in sats])
    k_ref = int(np.argmax(epochs))
    t_ref = epochs[k_ref]
    half = ta["window_h"] * 3600.0
    t = np.arange(t_ref - half, t_ref + half + 1, float(ta["step_s"]))
    dut1 = float(dut1_seconds(t_ref)[0])
    ref = _state(sats[k_ref], t, st, dut1)
    vis = ref["el"] >= st.mask
    f_x = float(cfg["bands"]["X"]["f_hz"])
    rows, series = [], {}
    for k, (sat, ep) in enumerate(zip(sats, epochs)):
        if k == k_ref:
            continue
        o = _state(sat, t, st, dut1)
        ric = ric_errors(ref["r_teme"], ref["v_teme"], o["r_teme"])
        pos = np.linalg.norm(ric, axis=1)
        ang = angle_between(ref["los_ecef"], o["los_ecef"])
        dfd = f_x * np.abs(o["range_rate"] - ref["range_rate"]) / C_LIGHT
        speed = np.linalg.norm(ref["v_teme"], axis=1)
        age = (t_ref - ep) / 86400.0
        rows.append({"norad": norad, "age_days": age,
                     "epoch_old_utc": pd.Timestamp(ep, unit="s", tz="UTC").strftime("%Y-%m-%d %H:%M:%S"),
                     "max_pos_err_km": pos.max(), "rms_pos_err_km": np.sqrt(np.mean(pos**2)),
                     "max_radial_km": np.abs(ric[:, 0]).max(), "max_intrack_km": np.abs(ric[:, 1]).max(),
                     "max_crosstrack_km": np.abs(ric[:, 2]).max(),
                     "max_timing_err_s": (np.abs(ric[:, 1]) / speed).max(),
                     "visible_fraction": vis.mean(),
                     "max_pointing_err_deg": ang[vis].max() if vis.any() else np.nan,
                     "max_dopp_err_X_hz": dfd[vis].max() if vis.any() else np.nan})
        series[k] = {"age": age, "ric": ric, "ang": np.where(vis, ang, np.nan)}
    df = pd.DataFrame(rows).sort_values("age_days").reset_index(drop=True)
    man = detect_maneuvers(epochs, sats)
    last_man = max((m["t_unix"] for m in man), default=-np.inf)
    df["pre_maneuver"] = (t_ref - df["age_days"] * 86400.0) < last_man
    info = {"t_ref": t_ref, "t": t, "series": series, "epochs": epochs, "k_ref": k_ref,
            "maneuvers": man, "maneuver_ages": [(t_ref - m["t_unix"]) / 86400 for m in man]}
    return df, info


def nominal_picks(df: pd.DataFrame, ages) -> pd.DataFrame:
    """Old TLE whose actual age is closest to each nominal age (1/3/7 d)."""
    out = []
    for a in ages:
        j = (df["age_days"] - a).abs().idxmin()
        out.append({"nominal_age_days": a, **df.loc[j].to_dict()})
    return pd.DataFrame(out)


def run() -> pd.DataFrame:
    cfg = load_config()
    st = Station.from_config(cfg)
    ta = cfg["tle_age"]
    hp = hpbw_deg(cfg)
    names = {s["norad"]: (s["name"], s["orbit_class"]) for s in cfg["satellites"]}
    all_rows, picks, infos = [], [], {}
    for norad in ta["satellites"]:
        df, info = study_satellite(int(norad), cfg, st)
        name, cls = names[int(norad)]
        df.insert(1, "name", name)
        df.insert(2, "orbit_class", cls)
        all_rows.append(df)
        p = nominal_picks(df, ta["ages_days"])
        for b, h in hp.items():
            p[f"ok_{b}"] = p["max_pointing_err_deg"] < h / 2
        p["pointing_loss_X_dB"] = 12 * (p["max_pointing_err_deg"] / hp["X"]) ** 2
        picks.append(p)
        infos[int(norad)] = info
    full = pd.concat(all_rows, ignore_index=True)
    summary = pd.concat(picks, ignore_index=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    full.to_csv(TABLES_DIR / "tle_age_all.csv", index=False, float_format="%.5g")
    summary.to_csv(TABLES_DIR / "tle_age_summary.csv", index=False, float_format="%.5g")

    # usable age per band: oldest age before the first old TLE that breaks HPBW/2
    usable = []
    for norad, g in full.groupby("norad", sort=False):
        g = g.dropna(subset=["max_pointing_err_deg"]).sort_values("age_days")
        man = infos[int(norad)]["maneuvers"]
        row = {"norad": norad, "name": g["name"].iloc[0], "orbit_class": g["orbit_class"].iloc[0],
               "max_age_tested_days": g["age_days"].max(),
               "suspected_maneuvers": "; ".join(f"{m['between_utc'][0]}–{m['between_utc'][1]} UTC "
                                                f"(Δa {m['da_km']:+.2f} km)" for m in man) or "none"}
        for b, h in hp.items():
            bad = g[g["max_pointing_err_deg"] >= h / 2]
            row[f"usable_age_{b}_days"] = (f"< {bad['age_days'].iloc[0]:.2f}" if len(bad)
                                          else f">= {g['age_days'].max():.2f}")
        usable.append(row)
    usable = pd.DataFrame(usable)
    usable.to_csv(TABLES_DIR / "tle_age_usable.csv", index=False)

    with pd.option_context("display.width", 220, "display.float_format", "{:.3g}".format):
        print(summary[["name", "orbit_class", "nominal_age_days", "age_days", "max_pos_err_km",
                       "max_intrack_km", "max_timing_err_s", "max_pointing_err_deg",
                       "max_dopp_err_X_hz", "ok_UHF", "ok_S", "ok_X"]].to_string(index=False))
        print("\nHPBW/2 (deg): " + ", ".join(f"{b} {h / 2:.2f}" for b, h in hp.items()))
        print(usable.to_string(index=False))

    _figure_pointing(full, summary, hp, infos)
    _figure_ric(infos, int(ta["satellites"][0]), names, ta["ages_days"])
    return summary


def _figure_pointing(full, summary, hp, infos) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for norad, g in full.groupby("norad", sort=False):
        name, cls = g["name"].iloc[0], g["orbit_class"].iloc[0]
        ls = "--" if norad == 59112 else "-"
        kw = dict(color=CLASS_COLORS[cls], ls=ls, marker=".", ms=4, lw=1, label=f"{name} ({cls})")
        axes[0].plot(g["age_days"], g["max_pointing_err_deg"], **kw)
        axes[1].plot(g["age_days"], g["max_pos_err_km"], **kw)
        for age in infos[int(norad)]["maneuver_ages"]:
            for a in axes:
                a.axvline(age, color=CLASS_COLORS[cls], ls=ls, lw=0.8, alpha=0.5)
                a.text(age, 0.98, f" Δv? {name.split(' (')[0]}", color=CLASS_COLORS[cls], fontsize=6,
                       ha="right", va="top", rotation=90, transform=a.get_xaxis_transform())
        s = summary[summary.norad == norad]
        axes[0].plot(s["age_days"], s["max_pointing_err_deg"], "o", mfc="none", mec="k", ms=8)
    for (b, h), c in zip(hp.items(), ("tab:purple", "tab:brown", "k")):
        axes[0].axhline(h / 2, color=c, ls=":", lw=1.4)
        axes[0].text(10.1, h / 2, f"{b} HPBW/2 = {h / 2:.2f}°", va="center", fontsize=8, color=c)
    axes[0].set_ylabel("max pointing error while visible from IU (deg)")
    axes[1].set_ylabel("max position error (km)")
    for a in axes:
        a.set_yscale("log")
        a.set_xlabel("TLE age at the reference epoch (days)")
        a.grid(alpha=0.3, which="both")
        a.set_xlim(0, 10)
    axes[0].legend(fontsize=7, loc="lower right")
    axes[0].set_title("Pointing error vs TLE age (circles: nominal 1/3/7-day TLEs)\n"
                      "vertical lines: suspected manoeuvres (step in mean semi-major axis)", fontsize=10)
    axes[1].set_title("Position error vs TLE age (window t_ref ± 12 h)", fontsize=10)
    fig.tight_layout()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES_DIR / "wp4_pointing_error_vs_tle_age.png", dpi=150)
    plt.close(fig)
    print("wrote outputs/figures/wp4_pointing_error_vs_tle_age.png")


def _figure_ric(infos, norad, names, ages) -> None:
    info = infos[norad]
    th = (info["t"] - info["t_ref"]) / 3600
    fig, axes = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True)
    ser = info["series"]
    for a in ages:
        k = min(ser, key=lambda k: abs(ser[k]["age"] - a))
        for j, lab in enumerate(("radial", "in-track", "cross-track")):
            axes[j].plot(th, ser[k]["ric"][:, j], lw=1, label=f"TLE age {ser[k]['age']:.2f} d")
            axes[j].set_ylabel(f"{lab} (km)")
    for ax in axes:
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8)
    axes[-1].set_xlabel("hours from reference epoch t_ref")
    fig.suptitle(f"{names[norad][0]}: old TLE − newest TLE in the R/I/C frame")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "wp4_ric_iss.png", dpi=150)
    plt.close(fig)
    print("wrote outputs/figures/wp4_ric_iss.png")


if __name__ == "__main__":
    run()
