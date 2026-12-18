"""Figures and derived numbers of the paper-2 draft (temperature).  Reads only stored outputs of
code/thermo_inclined/temp_pilot/out/ (steps 1-5, and step 6 for Fig. 1(b)); writes paper2/figures/fig*.pdf/.png and
paper2/programs/derived_numbers.txt.  Nothing is solved here.

Derived quantities (post-processing of stored flat-guide wavenumbers, no new solve):
  phase speed   c_n / c_L = Omega / (k_n H)              with Omega = r Omega0
  group speed   v_n / c_L = dOmega / d(k_n H) = Omega0 / (d(k_n H)/dr)
from out/step3_flat.csv (k_b1 H, k_b2 H on r = 1.00-1.25, step 0.01, at 20, 70, 120 C), cubic spline in r.
Fig. 1(b) (gap against r) reads out/step6_fig1b_gap_curves.csv, r = 1.00-1.30, so that each minimum is inside the range.
Style as paper/programs/style.py (copied, not imported, so that paper/ is not used at run time).
Run: python3 paper2/programs/make_figs.py"""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "code", "thermo_inclined", "temp_pilot", "out")
FIG = os.path.join(HERE, "..", "figures"); os.makedirs(FIG, exist_ok=True)
OM0_LOW, LAM0_LOW = 5.449107, 1.078167          # Omega0 and lambda0/H of set A, x12 (step1_flat.json, docs/27)
R_P1 = 1.0847314614                              # paper-1 set-B operating point, lower pair

NAVY, BRICK, SAGE, OCHRE, GREY, PURPLE = "#0072BD", "#D95319", "#77AC30", "#EDB120", "#7F7F7F", "#7E2F8E"
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9,
    "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8, "lines.linewidth": 1.3, "axes.linewidth": 0.7,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
W = 6.5
TCOL = {20: NAVY, 70: SAGE, 120: BRICK}


def grid(r, c, h, **kw):
    f, ax = plt.subplots(r, c, figsize=(W, h), layout="constrained", squeeze=False, **kw)
    for k, a in enumerate(ax.flat if r * c > 1 else []):
        a.set_title(f"({chr(97 + k)})", loc="left", fontsize=9, pad=3)
    return f, ax


def save(f, n):
    f.savefig(os.path.join(FIG, n + ".pdf"), dpi=400); f.savefig(os.path.join(FIG, n + ".png"), dpi=200); plt.close(f)


s1 = pd.read_csv(os.path.join(OUT, "step1_flat.csv"))
s3 = pd.read_csv(os.path.join(OUT, "step3_flat.csv"))
w2 = pd.read_csv(os.path.join(OUT, "step2_width_scan.csv"))
s2 = pd.read_csv(os.path.join(OUT, "step2_sem.csv"))
best = pd.read_csv(os.path.join(OUT, "step4_best.csv"))
fq = pd.read_csv(os.path.join(OUT, "step4_flatq.csv"))
cm = pd.read_csv(os.path.join(OUT, "step5_coupled_mode.csv"))
cur = pd.read_csv(os.path.join(OUT, "step5_curves.csv"))
lines = ["Derived numbers for the paper-2 draft (make_figs.py); sources in the module docstring.", ""]

# ---------- phase and group speed (post-processing of step3_flat) ----------
spl = {}
for T in (20, 70, 120):
    d = s3[(s3.T_C == T) & (s3.skip == 0)].sort_values("r")
    spl[T] = {b: CubicSpline(d.r.values, d[f"k_{b}_h"].values) for b in ("b1", "b2")}
lines.append("Phase and group speed / c_L (b1, b2), from step3_flat.csv by cubic spline in r:")
lines.append(" T    r       c_b1    c_b2    v_b1    v_b2")
for T in (20, 70, 120):
    rb = float(best[(best.pair == "low") & (best.T_C == T)].r_best.iloc[0])
    for r in (R_P1, rb):
        vals = []
        for b in ("b1", "b2"):
            k = float(spl[T][b](r)); vals += [r * OM0_LOW / k, OM0_LOW / float(spl[T][b](r, 1))]
        lines.append(f" {T:<4} {r:.4f}  {vals[0]:.4f}  {vals[2]:.4f}  {vals[1]:.4f}  {vals[3]:.4f}")
lines.append("")

# ---------- Fig. 1: normal modes versus temperature ----------
f, ax = grid(1, 3, 2.45)
a = ax[0, 0]
a.plot(s1.T_C, s1.dk_h, "o-", color=NAVY, ms=3, label=r"$r=1.0847$")
a.set_xlabel(r"$T$ ($^\circ$C)"); a.set_ylabel(r"$(k_{M_1}-k_{M_2})H$")
a2 = a.twinx(); a2.plot(s1.T_C, s1.k_b1_h, "s--", color=GREY, ms=2.5, lw=0.9); a2.plot(s1.T_C, s1.k_b2_h, "^--", color=GREY, ms=2.5, lw=0.9)
a2.set_ylabel(r"$k_{M_1}H$, $k_{M_2}H$ (grey)", color=GREY); a2.tick_params(axis="y", colors=GREY, direction="in")
a = ax[0, 1]
# Panel (b) only: gap curves on r = 1.00-1.30 from out/step6_fig1b_gap_curves.csv (rows r <= 1.25 copied there from
# step3_flat.csv, rows 1.26-1.30 from the step-6 flat solves). The extra nearest-approach row of each T
# (source step4_flatq_min, off the 0.01 grid) is not plotted, so each curve is the 0.01 grid only.
g6 = pd.read_csv(os.path.join(OUT, "step6_fig1b_gap_curves.csv"))
g6 = g6[g6.source.isin(["step3_flat", "step6_safe"])]
for T in (20, 70, 120):
    d = g6[g6.T_C == T].sort_values("r")
    a.plot(d.r, d.gap_h, color=TCOL[T], label=f"{T} $^\\circ$C")
    rb = float(best[(best.pair == "low") & (best.T_C == T)].r_best.iloc[0])
    a.plot(rb, float(np.interp(rb, d.r, d.gap_h)), "o", color=TCOL[T], ms=4)
a.set_xlabel(r"$r=\Omega/\Omega_0$"); a.set_ylabel(r"$(k_{M_1}-k_{M_2})H$"); a.legend(loc="upper right")
a = ax[0, 2]
rr = np.linspace(1.0, 1.25, 101)
for T in (20, 120):
    for b, ls in (("b1", "-"), ("b2", "--")):
        a.plot(rr, rr * OM0_LOW / spl[T][b](rr), ls, color=TCOL[T], lw=1.1)
        a.plot(rr, OM0_LOW / spl[T][b](rr, 1), ls, color=TCOL[T], lw=0.8, alpha=0.6)
a.plot([], [], "-", color="k", lw=1.1, label=r"$M_1$"); a.plot([], [], "--", color="k", lw=1.1, label=r"$M_2$")
a.plot([], [], "-", color=GREY, lw=1.4, label="phase"); a.plot([], [], "-", color=GREY, lw=0.8, alpha=0.6, label="group")
a.plot([], [], "-", color=NAVY, label=r"20 $^\circ$C"); a.plot([], [], "-", color=BRICK, label=r"120 $^\circ$C")
a.set_xlabel(r"$r=\Omega/\Omega_0$"); a.set_ylabel(r"$c/c_L$ (thick), $v_g/c_L$ (thin)"); a.legend(ncol=3, loc="lower left", fontsize=6.5)
a.set_ylim(0.62, 1.05)
save(f, "fig1_modes")

# ---------- Fig. 2: detuning at fixed frequency and width ----------
f, ax = grid(1, 1, 2.5)
a = ax[0, 0]
for T in (20, 70, 120):
    a.plot(w2.s_over_lambda0, w2[f"partner_{T}C"], color=TCOL[T], label=f"{T} $^\\circ$C")
    sb = s2[(s2["T_C"] == T)] if "T_C" in s2 else None
a.axvline(9.707198, color=GREY, lw=0.7, ls=":")
for T, s_, p_ in ((20, 9.7076, 0.908915), (70, 10.5730, 0.883375), (120, 11.3516, 0.827551)):
    a.plot(s_, p_, "o", color=TCOL[T], ms=4)
a.set_xlabel(r"$s/\lambda_0$"); a.set_ylabel(r"partner power $T_{M_1\to M_2}$"); a.legend(loc="lower center")
a.set_xlim(4, 16)
f.set_size_inches(3.4, 2.5)
save(f, "fig2_detuning")

# ---------- Fig. 3: retune curve, both pairs ----------
f, ax = grid(1, 2, 2.6)
a = ax[0, 0]
lo = best[best.pair == "low"].sort_values("T_C"); flo = fq[fq.pair == "low"].sort_values("T_C")
r20 = float(lo.r_best.iloc[0])
a.plot(lo.T_C, lo.r_best / r20, "o-", color=NAVY, ms=3.5, label=r"$\eta_{\rm best}$, lower pair")
a.plot(flo.T_C, flo.r_x / float(flo.r_x.iloc[0]), "s--", color=SAGE, ms=3, label=r"$\eta_x$ (closest approach)")
a.plot(flo.T_C, flo.r_iso_gap / r20, "^:", color=GREY, ms=3, label=r"$\eta_{\Delta k}$ (gap kept)")
up = best[best.pair == "up"].sort_values("T_C"); fup = fq[fq.pair == "up"].sort_values("T_C")
a.plot(up.T_C, up.r_best / float(up.r_best.iloc[0]), "D-", color=BRICK, ms=3.5, label=r"$\eta_{\rm best}$, upper pair")
a.plot(fup.T_C, fup.r_iso_gap / float(up.r_best.iloc[0]), "v:", color=OCHRE, ms=3, label=r"$\eta_{\Delta k}$, upper pair")
a.set_xlabel(r"$T$ ($^\circ$C)"); a.set_ylabel(r"$\eta=r(T)/r(20\,^\circ\mathrm{C})$"); a.legend(loc="upper left")
a = ax[0, 1]
a.plot(lo.T_C, lo.partner, "o-", color=NAVY, ms=3.5, label="lower pair, re-tuned $r$ and $s$")
a.plot(up.T_C, up.partner, "D-", color=BRICK, ms=3.5, label="upper pair, re-tuned $r$ and $s$")
fixed = s2[s2.columns[0:]].copy()
a.plot([20, 70, 120], [0.908915, 0.869771, 0.788699], "x--", color=GREY, ms=4, label="lower pair, paper-1 $r$ and $s$")
a.plot([20, 70, 120], [0.908915, 0.883375, 0.827551], "+:", color=GREY, ms=5, label="lower pair, paper-1 $r$, best $s$")
a.set_xlabel(r"$T$ ($^\circ$C)"); a.set_ylabel("partner power"); a.legend(loc="lower left")
save(f, "fig3_retune")

# ---------- Fig. 4: coupled-mode prediction ----------
f, ax = grid(1, 3, 2.45)
for pair, ls in (("low", "-"), ("up", "--")):
    for T in (20, 70, 120):
        c = cur[(cur.pair == pair) & (cur.T_C == T)]
        ax[0, 0].plot(c.d_h, c.absC_h, ls, color=TCOL[T], lw=1.1)
        ax[0, 1].plot(c.d_h, c.dk_h, ls, color=TCOL[T], lw=1.1)
ax[0, 0].set_xlabel(r"$d/H$"); ax[0, 0].set_ylabel(r"$|C_{\rm p,inc}|\,H$ (coupling)")
ax[0, 1].set_xlabel(r"$d/H$"); ax[0, 1].set_ylabel(r"$\Delta k\,H$ (local)")
for T in (20, 70, 120):
    ax[0, 1].plot([], [], color=TCOL[T], label=f"{T} $^\\circ$C")
ax[0, 1].plot([], [], "-", color="k", label="lower"); ax[0, 1].plot([], [], "--", color="k", label="upper")
ax[0, 1].legend(ncol=2, loc="lower left")
a = ax[0, 2]
cl = cm[cm.pair == "low"].sort_values("T_C"); cu = cm[cm.pair == "up"].sort_values("T_C")
a.semilogy(cl.T_C, cl.d_2, "s-", color=NAVY, ms=3, label="lower, two modes")
a.semilogy(cl.T_C, cl.d_all, "^:", color=NAVY, ms=3, label="lower, all trapped")
a.semilogy(cu.T_C, cu.d_2, "s-", color=BRICK, ms=3, label="upper, two modes")
a.semilogy(cu.T_C, cu.d_3, "x-.", color=BRICK, ms=4, label=r"upper, with $M_2$")
a.semilogy(cu.T_C, cu.d_all, "^:", color=BRICK, ms=3, label="upper, all trapped")
a.set_ylim(2e-4, 1.0)
a.set_xlabel(r"$T$ ($^\circ$C)"); a.set_ylabel(r"$P_{\rm cm}-P_{\rm full}$"); a.legend(loc="upper left", ncol=2, fontsize=6.5)
save(f, "fig4_coupled")

lines.append("Coupled-mode check (step5): max |P_2 - SEM| low "
             f"{cl.d_2.abs().max():.4f}, up {cu.d_2.abs().max():.4f}; max |P_all - SEM| low {cl.d_all.abs().max():.4f}, up {cu.d_all.abs().max():.4f}")
lines.append(f"Drop 20 -> 120 C, lower pair: SEM {cl.P_sem.iloc[-1] - cl.P_sem.iloc[0]:+.4f}, two modes {cl.P_2.iloc[-1] - cl.P_2.iloc[0]:+.4f}, "
             f"all trapped {cl.P_all.iloc[-1] - cl.P_all.iloc[0]:+.4f}")
lines.append(f"|C|max H lower pair 20 -> 120 C: {cl.Cmax_h.iloc[0]:.4f} -> {cl.Cmax_h.iloc[-1]:.4f} ({cl.Cmax_h.iloc[-1] / cl.Cmax_h.iloc[0] - 1:+.2%}); "
             f"Delta phi {cl.dphi.min():.4f} to {cl.dphi.max():.4f}")
lines.append("")
lines.append("Coupling area Theta = int |d'||C21| dx = 2 int_0^H0 |C21| dd (trapezoid on the 61 stored d of step5_curves.csv),")
lines.append("first-order bound P_Born <= Theta^2, largest slope 4*eps, neglected d'^2 terms (4*eps)^2:")
lines.append(" pair T    eps      Theta   Theta^2  P_Born  4eps    (4eps)^2")
_cv = pd.read_csv(os.path.join(OUT, "step5_curves.csv"))
for _, row in cm.sort_values(["pair", "T_C"]).iterrows():
    g = _cv[(_cv.pair == row.pair) & (_cv.T_C == row.T_C)].sort_values("d_h")
    th = 2 * np.trapezoid(g.absC_h.values, g.d_h.values)
    lines.append(f" {row.pair:<4} {int(row.T_C):<4} {row.eps:.5f}  {th:.4f}  {th**2:.4f}   {row.P_born:.4f}  {4*row.eps:.4f}  {(4*row.eps)**2:.4f}")
open(os.path.join(HERE, "derived_numbers.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
