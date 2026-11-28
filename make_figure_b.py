#!/usr/bin/env python3
"""Figures B.1 and B.2 of Appendix B, from otoc_diagnostics.json.

Writes new_fig6.eps/.png (Figure B.1) and new_fig7.eps/.png (Figure B.2).
"""
import json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

mpl.rcParams.update({
    "text.usetex": False, "font.family": "serif",
    "font.serif": ["Times New Roman", "Liberation Serif", "TeX Gyre Termes", "DejaVu Serif"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False,
    "font.size": 9.5, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "legend.fontsize": 8.2, "axes.linewidth": 0.8,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "ps.fonttype": 42, "pdf.fonttype": 42, "savefig.dpi": 600,
})

d = json.load(open("otoc_diagnostics.json"))
ts = np.array(d["grid"])
LO, HI = d["window_rule"]

# ---------------------------------------------------------------- Figure B.1
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.95))

rows = [("ordered", "Ordered XX", "k", "o"),
        ("random_fields_W4", "Random fields, $W/J=4$", "#c0392b", "s"),
        ("random_couplings_W4", "Random couplings, $W/J=4$", "#2471a3", "^"),
        ("heisenberg_random_fields_W4", "Heisenberg + fields, $W/J=4$", "#1e8449", "D")]

for _i, (key, lab, c, mk) in enumerate(rows):
    C = np.array(d["rows"][key]["curve_first"])
    m = np.array(d["rows"][key]["mask_first"], dtype=bool)
    _z = 8 if key == "ordered" else 3 + _i
    ax[0].semilogy(ts, C, "-", color=c, lw=1.0, zorder=_z)
    ax[0].semilogy(ts[m], C[m], mk, color=c, ms=4.0, mfc="white", mew=1.1,
                   label=lab, zorder=_z + 1)
ax[0].axhspan(LO, HI, color="0.88", zorder=0)
from matplotlib.patches import Patch
ax[0].set_xlabel("$t$  (units of $\\hbar/J$)")
ax[0].set_ylabel("$C(t)$")
ax[0].set_ylim(1e-12, 5e0)
ax[0].set_xlim(0, 5.1)
_h, _l = ax[0].get_legend_handles_labels()
_h.append(Patch(facecolor="0.88", edgecolor="none"))
_l.append("fitting window, $10^{-8}\\!<\\!C\\!<\\!10^{-1}$")
ax[0].legend(_h, _l, loc="lower right", frameon=False, handlelength=1.6)

# (b) ordered chain: exponential vs power law on the same window
C = np.array(d["rows"]["ordered"]["curve_first"])
m = np.array(d["rows"]["ordered"]["mask_first"], dtype=bool)
r = d["rows"]["ordered"]
ax[1].loglog(ts, C, "-", color="0.55", lw=1.0, zorder=2)
ax[1].loglog(ts[m], C[m], "o", color="k", ms=4.2, mfc="white", mew=1.0,
             label="computed $C(t)$", zorder=5)
tw = ts[m]
pe = np.polyfit(tw, np.log(C[m]), 1)
pp = np.polyfit(np.log(tw), np.log(C[m]), 1)
tf = np.linspace(tw[0], tw[-1], 120)
ax[1].loglog(tf, np.exp(np.polyval(pe, tf)), "--", color="#c0392b", lw=1.3,
             label=f"exponential, $R^2={r['r2_exp_mean']:.3f}$", zorder=4)
ax[1].loglog(tf, np.exp(np.polyval(pp, np.log(tf))), "-.", color="#2471a3", lw=1.3,
             label=f"power law, $R^2={r['r2_pow_mean']:.3f}$", zorder=4)
ax[1].set_xlabel("$t$  (units of $\\hbar/J$)")
ax[1].set_ylabel("$C(t)$")
ax[1].legend(loc="upper left", frameon=False, handlelength=1.9)

for a, lab in zip(ax, ["(a)", "(b)"]):
    a.set_title("")
    a.text(0.5, -0.30, lab, transform=a.transAxes, ha="center", va="top", fontsize=10)

fig.tight_layout(rect=(0, 0.045, 1, 1))
fig.savefig("new_fig6.eps", format="eps", bbox_inches="tight")
fig.savefig("new_fig6.png", bbox_inches="tight")
plt.close(fig)
print("wrote new_fig6.eps / .png")

# ---------------------------------------------------------------- Figure B.2
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.95))
Ws = [1, 2, 3, 4]
fams = [("random_fields", "Random fields", "#c0392b", "s"),
        ("random_couplings", "Random couplings", "#2471a3", "^"),
        ("heisenberg_random_fields", "Heisenberg + fields", "#1e8449", "D")]

for stem, lab, c, mk in fams:
    r2e = [d["rows"][f"{stem}_W{W}"]["r2_exp_mean"] for W in Ws]
    r2p = [d["rows"][f"{stem}_W{W}"]["r2_pow_mean"] for W in Ws]
    ax[0].plot(Ws, r2e, mk + "-", color=c, ms=5, mfc=c, lw=1.1, label=lab)
    ax[0].plot(Ws, r2p, mk + "--", color=c, ms=5, mfc="white", mew=1.1, lw=1.1)
ax[0].plot([], [], "k-", lw=1.1, label="exponential (filled)")
ax[0].plot([], [], "k--", lw=1.1, label="power law (open)")
ax[0].set_xlabel("$W/J$")
ax[0].set_ylabel("$R^2$ over the fitting window")
ax[0].set_xticks(Ws)
ax[0].set_ylim(0.35, 1.04)
ax[0].legend(loc="lower left", frameon=False, handlelength=1.8, ncol=1)

labels, slopes, errs = [], [], []
for lab, ent in d["probes"].items():
    _m = {"Sz_1, Sz_6 (reported)": "$S^z_1,\\,S^z_6$  (reported)",
      "Sx_1, Sx_6": "$S^x_1,\\,S^x_6$", "Sy_1, Sy_6": "$S^y_1,\\,S^y_6$",
      "Sz_1, Sz_4": "$S^z_1,\\,S^z_4$", "Sz_2, Sz_5": "$S^z_2,\\,S^z_5$",
      "Sx_1, Sz_6": "$S^x_1,\\,S^z_6$"}
    labels.append(_m[lab])
    slopes.append(ent["ordered"][0]); errs.append(ent["ordered"][1])
y = np.arange(len(labels))
ax[1].barh(y, slopes, color="0.80", edgecolor="0.25", height=0.62, zorder=3)
ax[1].axvline(slopes[0], color="#c0392b", ls="--", lw=1.2, zorder=4)
ax[1].text(0.12, -0.78, "dashed line: reported value", color="#c0392b",
           fontsize=8.2, ha="left", va="center")
ax[1].set_yticks(y); ax[1].set_yticklabels(labels, fontsize=8.2)
ax[1].invert_yaxis()
ax[1].set_xlabel("fitted slope $\\lambda_L$  (ordered chain)")
ax[1].set_xlim(0, 3.9)
ax[1].set_ylim(len(labels) - 0.45, -1.05)

for a, lab in zip(ax, ["(a)", "(b)"]):
    a.set_title("")
    a.text(0.5, -0.30, lab, transform=a.transAxes, ha="center", va="top", fontsize=10)

fig.tight_layout(rect=(0, 0.045, 1, 1))
fig.savefig("new_fig7.eps", format="eps", bbox_inches="tight")
fig.savefig("new_fig7.png", bbox_inches="tight")
plt.close(fig)
print("wrote new_fig7.eps / .png")
