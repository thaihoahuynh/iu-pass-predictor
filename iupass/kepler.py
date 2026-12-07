"""Two-body Kepler propagator written by the group (WP2), compared against SGP4.

Two initialisations are compared:
  (A) fair:   r0, v0 = SGP4 state at the TLE epoch, propagated with two-body dynamics;
  (B) naive:  TLE *mean* elements (Brouwer/SGP4 theory) treated as osculating elements.
(B) is already wrong at t = 0 by km, because mean ≠ osculating elements (J2 short-period terms).

Propagation uses Lagrange f, g coefficients with the eccentric-anomaly difference ΔE found
by Newton iteration on Kepler's equation in difference form (non-singular for e→0, i→0,
which matters for GEO):
    n·Δt = ΔE + (σ0/√a)(1 − cos ΔE) − (1 − r0/a) sin ΔE,   σ0 = r0·v0/√μ
Element -> state conversion (method B) solves the classic M = E − e·sin E by Newton.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sgp4.api import Satrec

from .config import FIGURES_DIR, MU_EARTH, R_EARTH, TABLES_DIR, load_config
from .frames import sgp4_teme
from .fetch import tle_epoch

J2 = 1.08262668e-3


# ------------------------------------------------------------------ Kepler's equation
def solve_kepler(M: float, e: float, tol: float = 1e-13) -> float:
    """E from M = E − e sin E (Newton)."""
    E = M if e < 0.8 else np.pi
    for _ in range(50):
        dE = (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        E -= dE
        if abs(dE) < tol:
            break
    return E


def coe_to_rv(a, e, i, raan, argp, M, mu=MU_EARTH):
    """Classical elements (rad) -> r, v (km, km/s) in the same inertial frame."""
    E = solve_kepler(M, e)
    nu = 2.0 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    p = a * (1 - e**2)
    r_pf = p / (1 + e * np.cos(nu)) * np.array([np.cos(nu), np.sin(nu), 0.0])
    v_pf = np.sqrt(mu / p) * np.array([-np.sin(nu), e + np.cos(nu), 0.0])
    cO, sO, ci, si, cw, sw = np.cos(raan), np.sin(raan), np.cos(i), np.sin(i), np.cos(argp), np.sin(argp)
    Q = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
                  [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
                  [sw * si, cw * si, ci]])
    return Q @ r_pf, Q @ v_pf


def rv_to_coe(r, v, mu=MU_EARTH) -> dict:
    """Osculating a, e, i, RAAN (rad) from a state vector (enough for the J2 RAAN check)."""
    r, v = np.asarray(r, float), np.asarray(v, float)
    h = np.cross(r, v)
    n = np.cross([0.0, 0.0, 1.0], h)
    rn, vn = np.linalg.norm(r), np.linalg.norm(v)
    e_vec = ((vn**2 - mu / rn) * r - np.dot(r, v) * v) / mu
    energy = vn**2 / 2 - mu / rn
    return {"a": -mu / (2 * energy), "e": np.linalg.norm(e_vec),
            "i": np.arccos(h[2] / np.linalg.norm(h)),
            "raan": np.mod(np.arctan2(n[1], n[0]), 2 * np.pi)}


# ------------------------------------------------------------------ propagator
def kepler_propagate(r0, v0, dt, mu=MU_EARTH):
    """Two-body propagation of (r0, v0) by each dt (s). Returns r, v arrays N×3."""
    r0, v0 = np.asarray(r0, float), np.asarray(v0, float)
    dt = np.atleast_1d(np.asarray(dt, float))
    rn0 = np.linalg.norm(r0)
    a = 1.0 / (2.0 / rn0 - np.dot(v0, v0) / mu)
    if a <= 0:
        raise ValueError("hyperbolic/parabolic orbit not supported")
    n = np.sqrt(mu / a**3)
    sig0 = np.dot(r0, v0) / np.sqrt(mu)
    sa = np.sqrt(a)
    r_out, v_out = np.empty((dt.size, 3)), np.empty((dt.size, 3))
    for k, t in enumerate(dt):
        M = n * t
        dE = M                                    # Newton on the difference form
        for _ in range(60):
            F = dE + sig0 / sa * (1 - np.cos(dE)) - (1 - rn0 / a) * np.sin(dE) - M
            dF = 1 + sig0 / sa * np.sin(dE) - (1 - rn0 / a) * np.cos(dE)
            step = F / dF
            dE -= step
            if abs(step) < 1e-13:
                break
        r = a + (rn0 - a) * np.cos(dE) + sig0 * sa * np.sin(dE)
        f = 1 - a / rn0 * (1 - np.cos(dE))
        g = t - np.sqrt(a**3 / mu) * (dE - np.sin(dE))
        fd = -np.sqrt(mu * a) / (r * rn0) * np.sin(dE)
        gd = 1 - a / r * (1 - np.cos(dE))
        r_out[k] = f * r0 + g * v0
        v_out[k] = fd * r0 + gd * v0
    return r_out, v_out


def ric_errors(r_ref, v_ref, r_test) -> np.ndarray:
    """(r_test − r_ref) in the reference radial / in-track / cross-track frame, N×3 (km)."""
    R = r_ref / np.linalg.norm(r_ref, axis=1)[:, None]
    C = np.cross(r_ref, v_ref)
    C /= np.linalg.norm(C, axis=1)[:, None]
    I = np.cross(C, R)
    d = r_test - r_ref
    return np.stack([np.einsum("ni,ni->n", d, R), np.einsum("ni,ni->n", d, I),
                     np.einsum("ni,ni->n", d, C)], axis=1)


def j2_rates(a, e, i) -> tuple[float, float]:
    """Secular dΩ/dt and dω/dt (rad/s) from J2."""
    n = np.sqrt(MU_EARTH / a**3)
    p = a * (1 - e**2)
    k = n * J2 * (R_EARTH / p) ** 2
    return -1.5 * k * np.cos(i), 0.75 * k * (5 * np.cos(i) ** 2 - 1)


# ------------------------------------------------------------------ study
def _epoch_unix(sat: Satrec) -> float:
    return tle_epoch(sat).timestamp()


def kepler_vs_sgp4(sat: Satrec, days: float = 7.0, step_s: float = 60.0) -> dict:
    t0 = _epoch_unix(sat)
    dt = np.arange(0.0, days * 86400 + step_s, step_s)
    r_s, v_s = sgp4_teme(sat, t0 + dt)
    rA, _ = kepler_propagate(r_s[0], v_s[0], dt)                     # fair init
    a_m = (MU_EARTH / (sat.no_kozai / 60.0) ** 2) ** (1 / 3)        # mean elements as osculating
    r0B, v0B = coe_to_rv(a_m, sat.ecco, sat.inclo, sat.nodeo, sat.argpo, sat.mo)
    rB, _ = kepler_propagate(r0B, v0B, dt)
    return {"dt": dt, "r_sgp4": r_s, "v_sgp4": v_s,
            "ric_A": ric_errors(r_s, v_s, rA), "ric_B": ric_errors(r_s, v_s, rB)}


def raan_check(sat: Satrec) -> dict:
    """ΔRAAN(SGP4 − Kepler) after 1 day vs the J2 secular formula.
    Osculating RAAN is averaged over one orbit at t=0 and at t=1 day to remove short-period terms."""
    t0 = _epoch_unix(sat)
    T = 2 * np.pi / (sat.no_kozai / 60.0)
    def mean_raan(t_start):
        ts = t_start + np.linspace(0, T, 200, endpoint=False)
        r, v = sgp4_teme(sat, ts)
        raans = np.array([rv_to_coe(r[k], v[k])["raan"] for k in range(len(ts))])
        return np.angle(np.mean(np.exp(1j * raans)))
    d_sgp4 = np.degrees(np.angle(np.exp(1j * (mean_raan(t0 + 86400) - mean_raan(t0)))))
    a_m = (MU_EARTH / (sat.no_kozai / 60.0) ** 2) ** (1 / 3)
    dO, dw = j2_rates(a_m, sat.ecco, sat.inclo)
    return {"dRAAN_sgp4_1d_deg": d_sgp4, "dRAAN_kepler_1d_deg": 0.0,
            "dRAAN_J2_formula_1d_deg": np.degrees(dO * 86400),
            "dargp_J2_formula_1d_deg": np.degrees(dw * 86400)}


def run(norads=(25544, 39160, 40105, 32767), threshold_km: float = 1.0) -> pd.DataFrame:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .passes import load_satellites

    cfg = load_config()
    sats = {s["norad"]: s for s in load_satellites(cfg)}
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.5), sharex=True)
    for ax, norad in zip(axes.flat, norads):
        s = sats[norad]
        res = kepler_vs_sgp4(s["satrec"])
        days = res["dt"] / 86400
        A = res["ric_A"]
        tot = np.linalg.norm(A, axis=1)
        for k, (lab, c) in enumerate((("radial", "tab:blue"), ("in-track", "tab:red"), ("cross-track", "tab:green"))):
            ax.plot(days, np.abs(A[:, k]), color=c, lw=0.8, label=lab)
        ax.plot(days, tot, color="k", lw=1.2, label="|Δr| total")
        ax.plot(days, np.linalg.norm(res["ric_B"], axis=1), color="0.6", lw=0.8, ls="--",
                label="|Δr|, init from TLE mean elements")
        ax.axhline(threshold_km, color="m", ls=":", lw=1)
        ax.set_yscale("log")
        ax.set_ylim(1e-3, None)
        ax.set_title(f"{s['name']} ({s['orbit_class']})")
        ax.grid(alpha=0.3, which="both")
        exceed = np.flatnonzero(tot > threshold_km)
        rc = raan_check(s["satrec"])
        rows.append({"norad": norad, "name": s["name"], "orbit_class": s["orbit_class"],
                     "err_init_from_mean_elements_km": float(np.linalg.norm(res["ric_B"][0])),
                     "err_1h_km": float(tot[np.searchsorted(res["dt"], 3600)]),
                     "err_1d_km": float(tot[np.searchsorted(res["dt"], 86400)]),
                     "err_7d_km": float(tot[-1]),
                     f"hours_until_{threshold_km:g}km": float(res["dt"][exceed[0]] / 3600) if exceed.size else np.inf,
                     **rc})
    for ax in axes[1]:
        ax.set_xlabel("days since TLE epoch")
    for ax in axes[:, 0]:
        ax.set_ylabel("Kepler − SGP4 (km)")
    axes[0, 0].legend(fontsize=7, loc="lower right")
    fig.suptitle("Two-body Kepler vs SGP4, initialised from the SGP4 state at epoch (RIC components)")
    fig.tight_layout()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES_DIR / "kepler_vs_sgp4_ric.png", dpi=150)
    plt.close(fig)
    df = pd.DataFrame(rows)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(TABLES_DIR / "kepler_vs_sgp4.csv", index=False, float_format="%.4f")
    with pd.option_context("display.width", 200, "display.float_format", "{:.4g}".format):
        print(df.drop(columns=["dRAAN_kepler_1d_deg"]).to_string(index=False))
    print(f"wrote {FIGURES_DIR / 'kepler_vs_sgp4_ric.png'}")
    return df


if __name__ == "__main__":
    run()
