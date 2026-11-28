"""Rows of Tables B.1 to B.3 of Appendix B, from otoc_diagnostics.json.

Writes table_b1_rows.tex, table_b2_rows.tex and table_b3_rows.tex, the body
rows of the three tables as they appear in the paper.
"""
import json
d = json.load(open("otoc_diagnostics.json"))
R = d["rows"]

NAME = {"ordered": "Ordered XX (baseline)",
        "random_fields": "Random fields",
        "random_couplings": "Random couplings",
        "heisenberg_random_fields": "Heisenberg + random fields"}

def rowkeys():
    yield "ordered", "$0$", NAME["ordered"]
    for stem in ("random_fields", "random_couplings", "heisenberg_random_fields"):
        for W in (1, 2, 3, 4):
            yield f"{stem}_W{W}", f"${W}$", (NAME[stem] if W == 1 else "")

# ---- Table B.1: windows and exponential fits -------------------------------
t1 = []
for key, W, label in rowkeys():
    r = R[key]
    w = r["window_first"]
    t1.append(f"{label:28s} & {W:5s} & $[{w[0]:.2f},\\,{w[1]:.2f}]$ & ${r['npts_mean']:.1f}$ "
              f"& ${r['slope_mean']:.3f}\\pm{r['slope_std']:.3f}$ & ${r['stderr_mean']:.3f}$ "
              f"& ${r['r2_exp_mean']:.3f}$ \\\\")
open("table_b1_rows.tex", "w").write("\n".join(t1) + "\n")

# ---- Table B.2: power-law comparison ---------------------------------------
t2 = []
for key, W, label in rowkeys():
    r = R[key]
    t2.append(f"{label:28s} & {W:5s} & ${r['r2_exp_mean']:.3f}$ & ${r['r2_pow_mean']:.3f}$ "
              f"& ${r['exponent_mean']:.2f}$ & ${r['dAIC_mean']:+.1f}$ \\\\")
open("table_b2_rows.tex", "w").write("\n".join(t2) + "\n")

# ---- Table B.3: probe sensitivity ------------------------------------------
LBL = {"Sz_1, Sz_6 (reported)": "$S^z_1,\\,S^z_6$ (reported)",
       "Sx_1, Sx_6": "$S^x_1,\\,S^x_6$", "Sy_1, Sy_6": "$S^y_1,\\,S^y_6$",
       "Sz_1, Sz_4": "$S^z_1,\\,S^z_4$", "Sz_2, Sz_5": "$S^z_2,\\,S^z_5$",
       "Sx_1, Sz_6": "$S^x_1,\\,S^z_6$"}
t3 = []
for lab, ent in d["probes"].items():
    c = [f"${ent[k][0]:.3f}$" if k == "ordered"
         else f"${ent[k][0]:.3f}\\pm{ent[k][1]:.3f}$"
         for k in ("ordered", "random_fields", "random_couplings",
                   "heisenberg_random_fields")]
    t3.append(f"{LBL[lab]:30s} & " + " & ".join(c) + " \\\\")
open("table_b3_rows.tex", "w").write("\n".join(t3) + "\n")

c0 = d["C0"]
print("C(0) =", c0["C_at_t0"], " |[W,V]|_0 =", c0["commutator_norm_at_t0"])
print("first grid point:", c0["grid_starts_at"], "C =", c0["C_at_first_grid_point"])
print("rows:", len(t1), "probes:", len(t3))
