#!/usr/bin/env python3
"""Diagnostics of the OTOC rates of Table 7, reported in Appendix B.

Computes the raw C(t) curves, the fitting windows, the fitted slopes with their
standard errors, the goodness of fit against a power-law description (R^2 and
AIC), the sensitivity to the choice of probe operators, and the C(0) = 0 point.

Writes otoc_diagnostics.json, which make_figure_b.py and make_tables_b.py read.
"""
import json
import sys

import numpy as np

from icd_toy_model import (SX, SY, SZ, site_op, build_H_ordered,
                           build_H_disordered, build_H_random_couplings,
                           build_H_heisenberg_random_fields,
                           initial_state_domain_wall, otoc_series,
                           dynamical_energy_scale)

N, J, NDIS = 6, 1.0, 12
TS = np.linspace(0.1, 5.0, 30)
LO, HI = 1e-8, 0.1
PSI0 = initial_state_domain_wall(N)
PSI0 = PSI0 / np.linalg.norm(PSI0)


def fit_window(ts, C):
    """The manuscript's window: LO < C(t) < HI. Returns mask and diagnostics."""
    m = (C > LO) & (C < HI)
    return m


def fit_exponential(ts, C, m):
    """log C = a t + b. Returns slope, standard error, R^2, residual sum."""
    if m.sum() <= 3:
        return dict(slope=0.0, stderr=float("nan"), r2=float("nan"),
                    rss=float("nan"), npts=int(m.sum()))
    x, y = ts[m], np.log(C[m])
    p, cov = np.polyfit(x, y, 1, cov=True)
    res = y - np.polyval(p, x)
    rss = float(res @ res)
    r2 = 1.0 - rss / float(((y - y.mean()) ** 2).sum())
    return dict(slope=float(p[0]), stderr=float(np.sqrt(cov[0, 0])),
                r2=float(r2), rss=rss, npts=int(m.sum()))


def fit_power_law(ts, C, m):
    """log C = p log t + c, the power-law alternative on the same window."""
    if m.sum() <= 3:
        return dict(exponent=float("nan"), stderr=float("nan"),
                    r2=float("nan"), rss=float("nan"))
    x, y = np.log(ts[m]), np.log(C[m])
    p, cov = np.polyfit(x, y, 1, cov=True)
    res = y - np.polyval(p, x)
    rss = float(res @ res)
    r2 = 1.0 - rss / float(((y - y.mean()) ** 2).sum())
    return dict(exponent=float(p[0]), stderr=float(np.sqrt(cov[0, 0])),
                r2=float(r2), rss=rss)


def aic(rss, n, k=2):
    """Gaussian AIC on the same n log-residuals; models share k."""
    return float(n * np.log(rss / n) + 2 * k) if n > 0 and rss > 0 else float("nan")


def builders():
    return {
        "ordered": lambda W, s: build_H_ordered(N, J),
        "random_fields": lambda W, s: build_H_disordered(N, J, W, seed=s)[0],
        "random_couplings": lambda W, s: build_H_random_couplings(N, J, W, seed=s)[0],
        "heisenberg_random_fields":
            lambda W, s: build_H_heisenberg_random_fields(N, J, W, seed=s)[0],
    }


def analyse(H, W_op, V_op):
    C = otoc_series(H, W_op, V_op, PSI0, TS)
    m = fit_window(TS, C)
    e, pw = fit_exponential(TS, C, m), fit_power_law(TS, C, m)
    out = dict(C=C.tolist(), mask=m.tolist(), exp=e, pow=pw,
               E_dyn=dynamical_energy_scale(H, PSI0))
    if m.sum() > 3:
        out["window"] = [float(TS[m][0]), float(TS[m][-1])]
        out["dAIC"] = aic(pw["rss"], e["npts"]) - aic(e["rss"], e["npts"])
    else:
        out["window"], out["dAIC"] = None, float("nan")
    return out


def main():
    B = builders()
    Wz0, Vz5 = site_op(SZ, 0, N), site_op(SZ, N - 1, N)
    res = {"grid": TS.tolist(), "window_rule": [LO, HI], "rows": {}, "probes": {},
           "C0": {}}

    # ---- items 1-4: curves, windows, slopes, power-law comparison ----------
    for name, build in B.items():
        Ws = [0] if name == "ordered" else [1, 2, 3, 4]
        for W in Ws:
            seeds = [None] if name == "ordered" else list(range(NDIS))
            per = [analyse(build(W, s), Wz0, Vz5) for s in seeds]
            key = name if name == "ordered" else f"{name}_W{W}"
            res["rows"][key] = {
                "n_real": len(per),
                "slope_mean": float(np.mean([p["exp"]["slope"] for p in per])),
                "slope_std": float(np.std([p["exp"]["slope"] for p in per])),
                "stderr_mean": float(np.nanmean([p["exp"]["stderr"] for p in per])),
                "r2_exp_mean": float(np.nanmean([p["exp"]["r2"] for p in per])),
                "r2_pow_mean": float(np.nanmean([p["pow"]["r2"] for p in per])),
                "exponent_mean": float(np.nanmean([p["pow"]["exponent"] for p in per])),
                "dAIC_mean": float(np.nanmean([p["dAIC"] for p in per])),
                "npts_mean": float(np.mean([p["exp"]["npts"] for p in per])),
                "window_first": per[0]["window"],
                "curve_first": per[0]["C"],
                "mask_first": per[0]["mask"],
            }
            print(f"  {key:28s} slope {res['rows'][key]['slope_mean']:6.3f}"
                  f"  R2_exp {res['rows'][key]['r2_exp_mean']:.3f}"
                  f"  R2_pow {res['rows'][key]['r2_pow_mean']:.3f}"
                  f"  dAIC {res['rows'][key]['dAIC_mean']:+.1f}")

    # ---- item 5: probe operator sensitivity -------------------------------
    probes = {
        "Sz_1, Sz_6 (reported)": (site_op(SZ, 0, N), site_op(SZ, N - 1, N)),
        "Sx_1, Sx_6": (site_op(SX, 0, N), site_op(SX, N - 1, N)),
        "Sy_1, Sy_6": (site_op(SY, 0, N), site_op(SY, N - 1, N)),
        "Sz_1, Sz_4": (site_op(SZ, 0, N), site_op(SZ, 3, N)),
        "Sz_2, Sz_5": (site_op(SZ, 1, N), site_op(SZ, 4, N)),
        "Sx_1, Sz_6": (site_op(SX, 0, N), site_op(SZ, N - 1, N)),
    }
    for label, (Wo, Vo) in probes.items():
        ent = {}
        for name, build in B.items():
            W = 0 if name == "ordered" else 4
            seeds = [None] if name == "ordered" else list(range(NDIS))
            sl = [analyse(build(W, s), Wo, Vo)["exp"]["slope"] for s in seeds]
            ent[name] = [float(np.mean(sl)), float(np.std(sl))]
        res["probes"][label] = ent
        print(f"  probe {label:24s} ordered slope {ent['ordered'][0]:6.3f}")

    # ---- item 6: the C(0) = 0 point ---------------------------------------
    H0 = build_H_ordered(N, J)
    c0 = otoc_series(H0, Wz0, Vz5, PSI0, np.array([0.0]))[0]
    comm0 = Wz0 @ Vz5 - Vz5 @ Wz0
    res["C0"] = {
        "C_at_t0": float(c0),
        "commutator_norm_at_t0": float(np.linalg.norm(comm0)),
        "grid_starts_at": float(TS[0]),
        "C_at_first_grid_point": float(otoc_series(H0, Wz0, Vz5, PSI0, TS[:1])[0]),
        "excluded_by_rule": bool(c0 <= LO),
    }
    print(f"  C(0) = {c0:.3e}; |[W,V]| at t=0 = {res['C0']['commutator_norm_at_t0']:.3e}")

    with open("otoc_diagnostics.json", "w") as f:
        json.dump(res, f, indent=1)
    print("\nwrote otoc_diagnostics.json")
    return res


if __name__ == "__main__":
    main()
