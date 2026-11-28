#!/usr/bin/env python3
"""Graphical abstract: finite capacity, branching that spends it, and the
coherence time it fixes. Writes graphical_abstract.png.

The decay curves use the block-completion law of the paper,
C(t) = 1 for t < tau_cap and C(t) = exp[-(t - tau_cap)/tau_dec] afterwards,
with tau_dec = tau_cap / (ln 2 * I_avail) and I_avail = 10 bits.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Liberation Serif", "TeX Gyre Termes", "DejaVu Serif"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False,
})

BLUE, GREEN, RED, ORANGE, GREY = "#2471a3", "#1e8449", "#c0392b", "#e67e22", "0.35"
AVAIL = "#f6d7d3"

fig = plt.figure(figsize=(13.28, 5.31), dpi=200)
fig.patch.set_facecolor("white")
canvas = fig.add_axes([0, 0, 1, 1]); canvas.set_axis_off()
canvas.set_xlim(0, 1); canvas.set_ylim(0, 1)

CAP_Y, CAP_FS = 0.205, 13.2


def caption(x, text):
    canvas.text(x, CAP_Y, text, ha="center", va="top", fontsize=CAP_FS,
                linespacing=1.35, color="0.12")


def arrow(x0, x1, y=0.62):
    canvas.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>",
                     mutation_scale=26, lw=2.2, color="0.45"))


# ------------------------------------------------ stage 1: the finite budget
a1 = fig.add_axes([0.020, 0.25, 0.285, 0.72]); a1.set_axis_off()
a1.set_xlim(-1.25, 1.25); a1.set_ylim(-1.15, 1.15); a1.set_aspect("equal")
a1.add_patch(Circle((0, 0), 1.0, fc="#f4f6f7", ec="0.25", lw=1.8, ls=(0, (5, 3))))
x0, w, h, yb = -0.75, 1.50, 0.28, 0.14
parts = [(0.27, BLUE, "past", "white"), (0.30, GREEN, "present", "white"),
         (0.43, AVAIL, "available", RED)]
x = x0
for frac, col, lab, tc in parts:
    a1.add_patch(Rectangle((x, yb), w * frac, h, fc=col, ec="0.25", lw=1.1,
                           hatch="///" if col == AVAIL else None))
    a1.text(x + w * frac / 2, yb + h / 2, lab, ha="center", va="center",
            fontsize=12.5, color=tc,
            bbox=dict(boxstyle="round,pad=0.12", fc=AVAIL, ec="none") if col == AVAIL else None)
    x += w * frac
a1.annotate("", xy=(x0, yb + h + 0.08), xytext=(x0 + w, yb + h + 0.08),
            arrowprops=dict(arrowstyle="<->", lw=1.2, color="0.25"))
a1.text(0, yb + h + 0.15, r"$I_{\rm Bek}=2\pi RE_{\rm cap}/(\hbar c\ln 2)$", ha="center",
        va="bottom", fontsize=13)
a1.annotate("", xy=(x0 + w * 0.57, yb - 0.10), xytext=(x0 + w, yb - 0.10),
            arrowprops=dict(arrowstyle="<->", lw=1.2, color=RED))
a1.text(x0 + w * 0.785, yb - 0.17, r"$I_{\rm avail}$", ha="center", va="top",
        fontsize=14, color=RED)
ang = np.deg2rad(-135)
a1.plot([0, np.cos(ang)], [0, np.sin(ang)], color="0.25", lw=1.3)
a1.plot(0, 0, "o", ms=3.5, color="0.25")
a1.text(0.5 * np.cos(ang) - 0.06, 0.5 * np.sin(ang) + 0.06, r"$R$",
        ha="right", va="bottom", fontsize=15)
caption(0.163, "A bounded system holds at most $I_{\\rm Bek}$ bits,\n"
               "shared by past memory, present structure\nand future branching")

arrow(0.312, 0.352)

# ------------------------------------------------ stage 2: branching spends it
a2 = fig.add_axes([0.360, 0.25, 0.285, 0.72]); a2.set_axis_off()
a2.set_xlim(-0.35, 4.75); a2.set_ylim(-1.30, 1.12)
levels, cap_level = 4, 3
ys = {0: [0.0]}
for L in range(1, levels + 1):
    n = 2 ** L
    ys[L] = list(np.linspace(-0.92, 0.92, n)) if L == levels else \
        [np.mean(np.linspace(-0.92, 0.92, 2 ** levels)[i * 2 ** (levels - L):(i + 1) * 2 ** (levels - L)])
         for i in range(n)]
for L in range(1, levels + 1):
    for i, y in enumerate(ys[L]):
        yp = ys[L - 1][i // 2]
        col = GREY if L <= cap_level else (RED if i < 2 ** (levels - 1) else ORANGE)
        a2.plot([L - 1, L], [yp, y], color=col, lw=2.0 if L <= cap_level else 2.3,
                solid_capstyle="round")
        a2.plot(L, y, "o", ms=4.6 if L == levels else 4.0, color=col, zorder=3)
a2.plot(0, 0, "o", ms=6.5, color="0.15", zorder=4)
for blk, (lo, hi, col) in enumerate([(ys[levels][0], ys[levels][7], RED),
                                     (ys[levels][8], ys[levels][15], ORANGE)]):
    a2.annotate("", xy=(4.22, lo - 0.03), xytext=(4.22, hi + 0.03),
                arrowprops=dict(arrowstyle="-", lw=2.0, color=col))
    a2.text(4.32, (lo + hi) / 2, r"$2^{I_{\rm avail}}$", ha="left", va="center",
            fontsize=13.5, color=col)
for L in range(levels + 1):
    a2.plot([L, L], [-1.06, -1.00], color="0.3", lw=1.0)
a2.annotate("", xy=(4.35, -1.03), xytext=(-0.15, -1.03),
            arrowprops=dict(arrowstyle="-|>", lw=1.2, color="0.3", mutation_scale=14))
a2.text(0.5, -1.13, r"$\tau_{\rm ML}$", ha="center", va="top", fontsize=13)
a2.text(4.40, -1.03, r"$t$", ha="left", va="center", fontsize=14)
caption(0.503, "Branching spends $I_{\\rm avail}$ at the\nMargolus–Levitin rate, and coherent\n"
               "histories are capped at $2^{I_{\\rm avail}}$")

arrow(0.652, 0.692)

# ------------------------------------------------ stage 3: the coherence time
a3 = fig.add_axes([0.735, 0.355, 0.235, 0.56])
I_avail = 10.0
t = np.linspace(0, 1.75, 900)


def C(t, tc):
    td = tc / (np.log(2) * I_avail)
    return np.where(t < tc, 1.0, np.exp(-(t - tc) / td))


for tc, col, lab in [(1.0, BLUE, r"lower $\chi$"), (0.55, RED, r"higher $\chi$")]:
    a3.plot(t, C(t, tc), color=col, lw=2.6, label=lab)
    a3.plot([tc, tc], [-0.04, 1.0], color=col, ls=":", lw=1.4)
a3.set_xlim(0, 1.75); a3.set_ylim(-0.04, 1.30)
a3.set_xticks([0.55, 1.0]); a3.set_xticklabels([r"$\tau_{\rm cap}'$", r"$\tau_{\rm cap}$"], fontsize=13)
a3.set_yticks([0, 1]); a3.set_yticklabels(["0", "1"], fontsize=12)
a3.set_xlabel(r"$t$", fontsize=14, labelpad=2)
a3.set_ylabel("coherence", fontsize=13.5)
for sp in ("top", "right"):
    a3.spines[sp].set_visible(False)
a3.tick_params(direction="in", length=4)
a3.legend(loc="upper right", frameon=False, fontsize=12.5, handlelength=1.6,
          borderaxespad=0.1, bbox_to_anchor=(1.0, 1.02))
a3.text(1.75, 1.30, "same mass and size", ha="right", va="bottom",
        fontsize=12, color="0.30", transform=a3.transData)
caption(0.845, "Coherence holds until the budget is spent:\n"
               r"$\tau_{\rm cap}\leq(\pi^2/\ln 2)\,R/(c\chi)$, so higher" "\n"
               r"branching complexity $\chi$ means earlier loss")

fig.savefig("graphical_abstract.png", dpi=200, facecolor="white")
print("wrote graphical_abstract.png")
