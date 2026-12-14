"""WP4 figures from the stored data (no smoothing, no data removed).  -> figs/*.pdf, *.png"""
import os
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common4 import *
import core

FIG = os.path.join(core.HERE, "figs")
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 0.7,
                     "lines.linewidth": 1.2, "legend.frameon": False, "savefig.bbox": "tight", "pdf.fonttype": 42})
COL = ["#000000", "#0072B2", "#D55E00", "#009E73", "#CC79A7"]
NAME = {"x12": "x12 (incident $b_1$)", "x34": "x34 (incident $b_3$)", "liu075": "liu075 (incident $b_1$)", "liu10": "liu10 (incident $b_2$)"}
ds = "PZT4C / CoFe$_2$O$_4$, $\\gamma=45^\\circ$, no heat"
def save(f, n):
    f.savefig(os.path.join(FIG, n + ".pdf")); f.savefig(os.path.join(FIG, n + ".png"), dpi=220); plt.close(f)
def lab(m): return f"$b_{m[1:]}$"
def mech(c, H): return np.load(os.path.join(core.OUT, "mech", f"{c}_H{H}.npz"))

# 1  partner conversion vs width
f, ax = plt.subplots(2, 2, figsize=(7.0, 4.8), sharex=True, sharey=True)
for a, c in zip(ax.flat, ["x12", "x34", "liu075", "liu10"]):
    for H, col in ((0.3, COL[1]), (0.1, COL[2])):
        T, _, _ = summary(c, H); a.plot(T.index, T[PARTNER[c]], color=col, ls="-" if H == 0.3 else "--", label=f"$H_0/h={H}$")
    a.set_title(f"{NAME[c]}: into {lab(PARTNER[c])}", fontsize=9); a.set_ylim(0, 1)
for a in ax[1]: a.set_xlabel("dip width $s/\\lambda$")
for a in ax[:, 0]: a.set_ylabel("power fraction")
ax[0, 0].legend(); f.suptitle(ds, fontsize=9); save(f, "fig1_partner_conversion")

# 2  complete distribution
f, ax = plt.subplots(2, 2, figsize=(7.0, 5.0), sharex=True, sharey=True)
for a, (c, H) in zip(ax.flat, [("x12", 0.3), ("x34", 0.3), ("x34", 0.1), ("liu075", 0.3)]):
    T, R, rad = summary(c, H)
    for m in sorted(T.columns):
        a.plot(T.index, T[m], color=COL[int(m[1:])], label=lab(m))
    a.plot(rad.index, rad, color="0.55", ls=":", label="radiated")
    a.set_title(f"{c}, $H_0/h={H}$ (incident {lab(INC[c])})", fontsize=9); a.set_ylim(0, 1)
for a in ax[1]: a.set_xlabel("dip width $s/\\lambda$")
for a in ax[:, 0]: a.set_ylabel("transmitted power fraction")
h, l = ax[0, 1].get_legend_handles_labels(); f.legend(h, l, ncol=6, loc="lower center", bbox_to_anchor=(0.5, -0.04))
f.suptitle(ds, fontsize=9); save(f, "fig2_power_distribution")

# 3  full solution vs derived coupled-mode models
f, ax = plt.subplots(3, 1, figsize=(6.5, 6.0), sharex=True)
for a, (c, H) in zip(ax, [("x12", 0.3), ("x34", 0.3), ("liu075", 0.3)]):
    z = mech(c, H); m = list(z["modes"]); j = m.index(PARTNER[c]); i = m.index(INC[c])
    k = i if c == "x34" else j
    T, _, _ = summary(c, H); y = T[INC[c] if c == "x34" else PARTNER[c]]
    a.plot(z["sl"], z["two"][:, k], color=COL[2], ls="--", label="2 local modes")
    a.plot(z["sl"], z["all"][:, k], color=COL[1], label="all trapped local modes")
    a.plot(y.index[::2], y.values[::2], "k.", ms=2.5, label="full 2-D solution")
    a.set_ylabel(("same-mode " if c == "x34" else "partner ") + "power"); a.set_ylim(0, 1.02)
    a.set_title(f"{c}, $H_0/h={H}$", fontsize=9, loc="right")
ax[-1].set_xlabel("dip width $s/\\lambda$")
h, l = ax[0].get_legend_handles_labels(); f.legend(h, l, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 0.955))
f.suptitle(ds, fontsize=9); save(f, "fig3_reduced_model")

# 4  local spectrum and coupling along the dip
f, ax = plt.subplots(2, 3, figsize=(7.2, 4.4), sharex=True)
for q, c in enumerate(["x12", "x34", "liu075"]):
    z = mech(c, 0.3); m = list(z["modes"]); d = z["d"]; i = m.index(INC[c]); j = m.index(PARTNER[c])
    for n, x in enumerate(m):
        ax[0, q].plot(d, z["k"][:, n] / (2 * np.pi), color=COL[int(x[1:])], label=lab(x))
    for n, x in enumerate(m):
        if n == i: continue
        ax[1, q].plot(d, np.abs(z["C"][:, i, n]), color=COL[int(x[1:])], label=lab(x))
    ax[0, q].set_title(c, fontsize=9); ax[1, q].set_xlabel("local dip depth $d/h$")
    ax[0, q].legend(fontsize=7, ncol=2); ax[1, q].legend(fontsize=7)
ax[0, 0].set_ylabel("local $k_n h/2\\pi$"); ax[1, 0].set_ylabel("coupling $|C_{\\mathrm{inc},n}|$")
f.suptitle(ds, fontsize=9); f.tight_layout(); save(f, "fig4_local_spectrum_coupling")

# 5  edge-controlled envelope
f, ax = plt.subplots(2, 2, figsize=(7.0, 4.6), sharex=True)
for a, (c, H) in zip(ax.flat, [("x12", 0.3), ("x12", 0.1), ("x34", 0.1), ("liu10", 0.3)]):
    z = mech(c, H); T, _, _ = summary(c, H); y = T[PARTNER[c]]; sl = np.linspace(10, 100, 400)
    a.semilogy(y.index, np.maximum(y, 1e-6), color=COL[1], label="full 2-D solution")
    a.semilogy(sl, np.minimum((float(z["env_sl"]) / sl)**2, 1), "k--", label="edge slope-jump estimate (no fit)")
    a.set_ylim(1e-4, 1); a.set_title(f"{c}, $H_0/h={H}$", fontsize=9)
for a in ax[1]: a.set_xlabel("dip width $s/\\lambda$")
for a in ax[:, 0]: a.set_ylabel("partner power")
h, l = ax[0, 0].get_legend_handles_labels(); f.legend(h, l, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.05)); f.suptitle(ds, fontsize=9); save(f, "fig5_edge_envelope")
# 6  sensitivity to rounding the two dip edges
if os.path.exists(os.path.join(core.OUT, "edge.csv")):
    rows = [l.strip().split(",") for l in open(os.path.join(core.OUT, "edge.csv")) if not l.startswith("#")][1:]
    f, ax = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
    for a, (c, col_T) in zip(ax, [("x12", 10), ("x34", 9)]):   # column of the partner mode (ascending-k order)
        for n, sl in enumerate((6.75, 14, 20, 45, 57.75, 95)):
            q = [(float(r[3].split("_f")[1]), float(r[col_T])) for r in rows if r[0] == c and r[3].startswith("smooth") and float(r[2]) == sl]
            if q: a.plot(*zip(*q), "o-", ms=3, color=(COL + ["#E69F00"])[n], label=f"$s/\\lambda={sl:g}$")
        a.set_title(c + ", $H_0/h=0.3$", fontsize=9); a.set_xlabel("blend half-width / $(s/2)$"); a.set_ylim(0, 1)
    ax[0].set_ylabel("partner power"); h, l = ax[0].get_legend_handles_labels()
    f.legend(h, l, ncol=6, loc="lower center", bbox_to_anchor=(0.5, -0.1), fontsize=8); save(f, "fig6_smoothed_edges")
print("ok")
