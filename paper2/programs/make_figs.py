"""Figures and derived numbers of the paper-2 draft (temperature), expanded version (docs/33_paper2_expand.md).
Reads only stored outputs of code/thermo_inclined/temp_pilot/out/ (steps 1-6) and the new flat-guide (SAFE) files of
step 7 (made by paper2/programs/safe_extra.py, which is run here only if its outputs are missing; no scattering solve).
Writes paper2/figures/fig01_geometry ... fig10_coupled (.pdf and .png) and paper2/programs/derived_numbers.txt.

Figures (stored files behind every panel are listed in docs/33_paper2_expand.md):
  fig01_geometry  (a) structure, dip, ports, absorbing layer; (b) inclined poling                    (drawing only)
  fig02_checks    (a) SEM - FEM; (b) reciprocity defect; (c) energy closure; (d) power outside, direct and SEM
  fig03_modes     (a) k_n H against r; (b) gap against T; (c) gap against r; (d) phase and group speed
  fig04_shapes    (a) u3; (b) phi_hat; (c) psi_hat; (d) u1, u2 of M1, M2 at r = 1.0847, 20 and 120 C
  fig05_detuning  (a) partner power against width; (b)-(d) partner, incident, outside against T
  fig06_maps      (a)-(c) partner power maps at 20, 70, 120 C; (d) profile along r at s/lambda0 = 10
  fig07_retune    (a) eta of the best frequency and six flat-guide candidates; (b) width; (c) power; (d) phase, Theta
  fig08_upper     (a) upper gap against r; (b) map at 120 C; (c) r_best, s_best; (d) partner power
  fig09_local     (a) |C21| H against d; (b) local gap; (c) accumulated phase; (d) coupling density against x1
  fig10_coupled   (a) lower pair P; (b) differences; (c) upper pair P; (d) differences

Derived quantities (post-processing of stored flat-guide wavenumbers, no new solve):
  phase speed   c_n / c_L = Omega / (k_n H)              with Omega = r Omega0
  group speed   v_n / c_L = dOmega / d(k_n H) = Omega0 / (d(k_n H)/dr)
from out/step3_flat.csv (k_b1 H, k_b2 H on r = 1.00-1.25, step 0.01, at 20, 70, 120 C), cubic spline in r.
Style: Times-like STIX font, one width (6.3 in) for all figures, Okabe-Ito colours (colour-blind safe), the same colour
and line style for the same temperature in every figure (20 C blue solid, 70 C green dashed, 120 C vermillion dash-dot).
The old files fig1_modes ... fig4_coupled are not regenerated and are kept as history.
2026-12-19 (docs/36_final_polish.md): text inside the figures made generic (no material names, no "paper-1");
the plotted data are unchanged (checked array by array against the previous version).
Run: python3 paper2/programs/make_figs.py"""
import os, re, subprocess, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "code", "thermo_inclined", "temp_pilot", "out")
FIG = os.path.join(HERE, "..", "figures"); os.makedirs(FIG, exist_ok=True)
OM0_LOW, LAM0_LOW = 5.449107, 1.078167          # Omega0 and lambda0/H of set A, x12 (step1_flat.json, docs/27)
LAM0_UP = 0.883                                  # lambda0/H of set A, x34 (paper 1)
R_P1 = 1.0847314614                              # paper-1 set-B operating point, lower pair
S_P1 = 9.707198                                  # paper-1 width s/lambda0, lower pair
H0 = 0.3

# Okabe-Ito colours; temperatures keep their colour, line style and marker in every figure
BLUE, GREEN, VERM, ORANGE, SKY, PURPLE, YELLOW, BLACK = ("#0072B2", "#009E73", "#D55E00", "#E69F00", "#56B4E9",
                                                         "#CC79A7", "#F0E442", "#000000")
GREY = "#7F7F7F"
TS = {20: dict(color=BLUE, ls="-", marker="o"), 70: dict(color=GREEN, ls="--", marker="s"),
      120: dict(color=VERM, ls="-.", marker="^")}
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9,
    "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8, "lines.linewidth": 1.2, "axes.linewidth": 0.7,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "lines.markersize": 3.5})
W, H4, H2 = 6.3, 4.9, 2.6                        # width of every figure; height of 2 x 2 and 1 x 2 figures


def tl(T):
    return f"{T} $^\\circ$C"


def tline(a, x, y, T, mark=True, **kw):
    s = dict(TS[T]); m = s.pop("marker")
    return a.plot(x, y, marker=m if mark else None, markevery=kw.pop("markevery", None), **s, **kw)


def letters(ax, pos=None):
    for k, a in enumerate(ax):
        x, y = (pos or {}).get(k, (0.035, 0.955))
        a.text(x, y, f"({chr(97 + k)})", transform=a.transAxes, ha="left", va="top", fontsize=9.5,
               bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85), zorder=10)


def grid4():
    f, ax = plt.subplots(2, 2, figsize=(W, H4), layout="constrained")
    return f, list(ax.flat)


def save(f, n):
    f.savefig(os.path.join(FIG, n + ".pdf")); f.savefig(os.path.join(FIG, n + ".png"), dpi=300); plt.close(f)


if not os.path.exists(os.path.join(OUT, "step7_flat_dispersion.csv")):
    subprocess.run([sys.executable, os.path.join(HERE, "safe_extra.py")], check=True)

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


# ======================================================================================================================
# Figures 1-10 (stored data only; step 7 = flat SAFE solves of safe_extra.py)
# ======================================================================================================================
cl = cm[cm.pair == "low"].sort_values("T_C"); cu = cm[cm.pair == "up"].sort_values("T_C")
disp = pd.read_csv(os.path.join(OUT, "step7_flat_dispersion.csv"))
shp = pd.read_csv(os.path.join(OUT, "step7_mode_shapes.csv"))
g1b = pd.read_csv(os.path.join(OUT, "step6_fig1b_gap_curves.csv"))
grid3 = pd.read_csv(os.path.join(OUT, "step3_grid.csv"))
ref4 = pd.read_csv(os.path.join(OUT, "step4_refine.csv"))
ind_lo = pd.read_csv(os.path.join(OUT, "step3_indep.csv"))
ind_up = pd.read_csv(os.path.join(OUT, "step6_indep_upper.csv"))
en_up = pd.read_csv(os.path.join(OUT, "step6_energy_upper.csv"))
cm6 = pd.read_csv(os.path.join(OUT, "step6_cm_extra_mode.csv")).sort_values("T_C")
TT = [20, 70, 120]
LOWS = dict(color=BLACK, ls="-", marker="o", mfc=BLACK)          # lower pair (series against T)
UPS = dict(color=ORANGE, ls="--", marker="s", mfc="white")       # upper pair (series against T)
bl = best[best.pair == "low"].sort_values("T_C"); bu = best[best.pair == "up"].sort_values("T_C")
fl = fq[fq.pair == "low"].sort_values("T_C"); fu = fq[fq.pair == "up"].sort_values("T_C")


def checks_table():
    """lower-pair rows of the text table in out/step4_checks.txt (SEM and direct outside power, energy closure)"""
    rows = []
    for ln in open(os.path.join(OUT, "step4_checks.txt")):
        p = ln.split()
        if len(p) == 13 and p[0] == "low":
            rows.append(dict(T_C=int(p[1]), out_sem=float(p[8]), out_dir=float(p[9]), closure=float(p[12])))
    return pd.DataFrame(rows)


def theta(pair, T):
    g = cur[(cur.pair == pair) & (cur.T_C == T)].sort_values("d_h")
    return 2 * np.trapezoid(g.absC_h.values, g.d_h.values)


# ---------- Fig. 1: geometry ----------
f, ax = plt.subplots(1, 2, figsize=(W, H2 + 0.2), layout="constrained", gridspec_kw=dict(width_ratios=[1.65, 1]))
a = ax[0]; s = S_P1 * LAM0_LOW; L = s / 2 + 1.0; x = np.linspace(-L - 1.6, L + 1.6, 801)
d = np.where(np.abs(x) <= s / 2, H0 * (1 - 4 * x ** 2 / s ** 2), 0.0) * 1.0
d_vis = d * 3.0                                                   # dip depth drawn three times larger
a.fill_between(x, -1, d_vis, color="#F5D59A", lw=0)
a.fill_between(x, d_vis, 3.0, color="#CFE3F2", lw=0)
a.add_patch(Rectangle((x[0], 3.0), x[-1] - x[0], 1.2, facecolor="#E8E8E8", edgecolor=GREY, hatch="////", lw=0.5))
a.plot(x, d_vis, color=BLACK, lw=1.0); a.plot(x, -np.ones_like(x), color=BLACK, lw=1.0)
for xp, nm in ((-L, "port 1"), (L, "port 2")):
    a.plot([xp, xp], [-1.15, 4.2], color=BLUE, ls="--", lw=0.9)
    a.text(xp + 0.15, -1.22, nm, ha="left", va="bottom", fontsize=7.5, color=BLUE)
a.annotate("", xy=(-s / 2, 2.35), xytext=(s / 2, 2.35), arrowprops=dict(arrowstyle="<->", lw=0.7))
a.text(0, 2.25, "$s$", ha="center", va="bottom", fontsize=8.5)
a.annotate("", xy=(0.0, 0.0), xytext=(0.0, 3 * H0), arrowprops=dict(arrowstyle="<->", lw=0.7))
a.text(0.25, 1.5 * H0, "$H_0$", ha="left", va="center", fontsize=8.5)
a.annotate("", xy=(L + 0.9, 0.0), xytext=(L + 0.9, -1.0), arrowprops=dict(arrowstyle="<->", lw=0.7))
a.text(L + 1.05, -0.3, "$H$", ha="left", va="center", fontsize=8.5)
a.text(-3.2, -0.5, "piezoelectric layer", ha="center", va="center", fontsize=8)
a.text(-3.2, 1.6, "piezomagnetic half-space", ha="center", va="center", fontsize=8)
a.text(0, 3.6, "absorbing layer", ha="center", va="center", fontsize=7.5, bbox=dict(fc="#E8E8E8", ec="none", pad=0.6))
a.text(0.4, 0.05, "$x_2=d(x_1)$", ha="left", va="top", fontsize=7.5)
a.annotate("", xy=(-L + 2.6, -0.62), xytext=(-L + 0.3, -0.62), arrowprops=dict(arrowstyle="-|>", lw=0.9, color=VERM))
a.text(-L + 1.45, -0.75, "$M_1$", ha="center", va="bottom", fontsize=7.5, color=VERM)
a.annotate("", xy=(L + 0.75, -0.62), xytext=(L - 1.6, -0.62), arrowprops=dict(arrowstyle="-|>", lw=0.9, color=VERM))
a.text(L - 0.45, -0.75, "$M_2$", ha="center", va="bottom", fontsize=7.5, color=VERM)
a.set_xlim(x[0], x[-1]); a.set_ylim(4.2, -1.75)
a.set_xlabel("$x_1/H$"); a.set_ylabel("$x_2/H$")
a = ax[1]; g = np.deg2rad(45.0)
a.set_aspect("equal"); a.set_xlim(-1.35, 1.45); a.set_ylim(1.3, -1.45); a.axis("off")
for (dx, dy, lab, c) in ((1.2, 0, "$x_3$", BLACK), (0, 1.15, "$x_2$", BLACK)):
    a.add_patch(FancyArrowPatch((0, 0), (dx, dy), arrowstyle="-|>", mutation_scale=9, lw=0.9, color=c))
    a.text(dx * 1.08 + (0.05 if dx else 0.08), dy * 1.08, lab, ha="left", va="center", fontsize=9)
a.plot([0], [0], marker="o", mfc="white", mec=BLACK, ms=7); a.plot([0], [0], marker=".", color=BLACK, ms=3)
a.text(-0.12, 0.13, "$x_1$", ha="right", va="top", fontsize=9)
px, py = np.cos(g), -np.sin(g)                                   # layer polar axis (0, -sin g, cos g) in (x3, x2)
a.add_patch(FancyArrowPatch((0, 0), (1.15 * px, 1.15 * py), arrowstyle="-|>", mutation_scale=10, lw=1.3, color=VERM))
a.text(1.2 * px + 0.03, 1.2 * py - 0.04, "polar axis\nof the layer", ha="left", va="bottom", fontsize=7.5, color=VERM)
th = np.linspace(0, g, 40); a.plot(0.55 * np.cos(th), -0.55 * np.sin(th), color=VERM, lw=0.8)
a.text(0.62 * np.cos(g / 2) + 0.02, -0.62 * np.sin(g / 2), "$\\gamma$", ha="left", va="center", fontsize=9, color=VERM)
a.add_patch(FancyArrowPatch((0.25, 0.72), (1.15, 0.72), arrowstyle="-|>", mutation_scale=9, lw=1.0, color=BLUE, ls="--"))
a.text(0.25, 0.8, "polar axis\nof the substrate", ha="left", va="top", fontsize=7.5, color=BLUE)
letters(ax, {1: (0.0, 0.98)})
save(f, "fig01_geometry")

# ---------- Fig. 2: checks of the full solution ----------
f, ax = grid4()
a = ax[0]; mesh_pos = {"coarse": 0, "fine": 1, "finest": 2}
for lab, dd, sty in (("lower, 20 $^\\circ$C, reference point", ind_lo[ind_lo["T"] == 20], dict(color=BLUE, marker="o", ls="-")),
                     ("lower, 120 $^\\circ$C, best point", ind_lo[ind_lo["T"] == 120], dict(color=VERM, marker="^", ls="-.")),
                     ("upper, 20 $^\\circ$C, best point", ind_up[ind_up.point == "20 C best"], dict(color=BLUE, marker="o", ls="-", mfc="white")),
                     ("upper, 120 $^\\circ$C, best point", ind_up[ind_up.point == "120 C best"], dict(color=VERM, marker="^", ls="-.", mfc="white")),
                     ("upper, 20 $^\\circ$C, reference point", ind_up[ind_up.point.str.contains("control")], dict(color=GREY, marker="D", ls=":", mfc="white"))):
    xm = [mesh_pos[m] for m in dd.mesh]
    y = -dd["diff"].values if "diff" in dd else dd.sem_minus_fem.values   # lower: diff = indep - SEM
    a.plot(xm, 1e3 * y, label=lab, lw=1.0, **sty)
a.axhline(0, color=GREY, lw=0.6); a.set_xticks([0, 1, 2], ["coarse", "fine", "finest"]); a.set_xlim(-0.25, 2.25)
a.set_xlabel("mesh of the independent program"); a.set_ylabel("$(T^{\\rm SEM}-T^{\\rm FEM})\\times10^{3}$")
a.legend(loc="upper right", fontsize=6.6)
a = ax[1]
a.semilogy(bl.T_C, bl.recip_defect, label="lower pair", **LOWS); a.semilogy(bu.T_C, bu.recip_defect, label="upper pair", **UPS)
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("reciprocity defect $\\|\\mathbf{T}-\\mathbf{T}^{\\top}\\|$")
a.set_ylim(1e-10, 1e-7); a.legend(loc="upper right")
a = ax[2]; ck = checks_table()
a.semilogy(ck.T_C, ck.closure.abs(), label="lower pair", **LOWS)
a.semilogy(en_up.T_C, en_up.closure_in_out_abs.abs(), label="upper pair", **UPS)
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("energy-balance residual (absolute)"); a.set_ylim(1e-16, 1e-12)
a.legend(loc="upper right")
a = ax[3]
a.semilogy(ck.T_C, ck.out_sem, color=BLACK, ls="-", label="lower pair, SEM")
a.semilogy(ck.T_C, ck.out_dir, color=BLACK, ls="none", marker="o", mfc="white", label="lower pair, direct")
a.semilogy(en_up.T_C, en_up.sem_outside, color=ORANGE, ls="--", label="upper pair, SEM")
a.semilogy(en_up.T_C, en_up.outside_direct, color=ORANGE, ls="none", marker="s", mfc="white", label="upper pair, direct")
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$\\mathcal{P}_{\\rm out}$"); a.set_ylim(1e-3, 1e-1)
a.legend(loc="center right", ncol=1)
for a in ax[1:]:
    a.set_xticks(range(20, 121, 20))
letters(ax)
save(f, "fig02_checks")

# ---------- Fig. 3: normal modes of the lower pair ----------
f, ax = grid4()
a = ax[0]
for T in (20, 120):
    dd = disp[(disp.pair == "low") & (disp.T_C == T)].sort_values("r")
    for j, b in enumerate(("b0", "b1", "b2", "b3")):
        tline(a, dd.r, dd[f"k_{b}_h"], T, mark=False, label=tl(T) if j == 0 else None)
    if T == 20:
        for j, b in enumerate(("b0", "b1", "b2", "b3")):
            a.text(1.305, dd[f"k_{b}_h"].iloc[-1], f"$M_{j}$", fontsize=8, va="center", ha="left")
a.axvline(R_P1, color=GREY, ls=":", lw=0.8); a.set_xlim(1.0, 1.30)
a.set_xlabel("$r=\\Omega/\\Omega_0$"); a.set_ylabel("$k_nH$"); a.legend(loc="lower right")
a = ax[1]
a.plot(s1.T_C, s1.dk_h, color=BLACK, ls="-", marker="o", label="$(k_1-k_2)H$")
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$(k_1-k_2)H$"); a.set_xticks(range(20, 121, 20))
a2 = a.twinx(); a2.tick_params(direction="in")
a2.plot(s1.T_C, s1.k_b1_h, color=PURPLE, ls="--", marker="s", mfc="white", label="$k_1H$")
a2.plot(s1.T_C, s1.k_b2_h, color=SKY, ls=":", marker="D", mfc="white", label="$k_2H$")
a2.set_ylabel("$k_1H$, $k_2H$"); a2.set_ylim(5.8, 6.9); a.set_ylim(0.44, 0.53)
h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.legend(h1 + h2, l1 + l2, loc="center left")
a = ax[2]
for T in TT:
    dd = g1b[(g1b.T_C == T) & (g1b.source != "step4_flatq_min")].sort_values("r")
    tline(a, dd.r, dd.gap_h, T, mark=False, label=tl(T))
    m = fl[fl.T_C == T].iloc[0]; a.plot(m.r_x, m.gap_min_h, marker=TS[T]["marker"], color=TS[T]["color"], ls="none")
a.axvline(R_P1, color=GREY, ls=":", lw=0.8); a.set_xlim(1.0, 1.30)
a.set_xlabel("$r$"); a.set_ylabel("$(k_1-k_2)H$"); a.legend(loc="upper right")
a = ax[3]
for T in (20, 120):
    dd = s3[(s3.T_C == T) & (s3.skip == 0)].sort_values("r"); rr = np.linspace(1.0, 1.25, 101)
    for b, mk, mf in (("b1", TS[T]["marker"], TS[T]["color"]), ("b2", TS[T]["marker"], "white")):
        sp = spl[T][b]
        st = dict(color=TS[T]["color"], ls=TS[T]["ls"], marker=mk, mfc=mf, markevery=20)
        a.plot(rr, rr * OM0_LOW / sp(rr), **st)
        a.plot(rr, OM0_LOW / sp(rr, 1), **st)
for txt, xy in (("$c_2$", (1.12, 0.995)), ("$c_1$", (1.12, 0.921)), ("$v_1$", (1.02, 0.80)), ("$v_2$", (1.02, 0.745))):
    a.text(*xy, txt, fontsize=8.5, va="bottom", ha="left")
a.set_xlabel("$r$"); a.set_ylabel("$c_n/c_L$, $v_n/c_L$"); a.set_xlim(1.0, 1.25); a.set_ylim(0.6, 1.05)
hh = [Line2D([], [], **{k: v for k, v in TS[T].items() if k != "marker"}) for T in (20, 120)] + \
     [Line2D([], [], color=GREY, marker="o", ls="none"), Line2D([], [], color=GREY, marker="o", mfc="white", ls="none")]
a.legend(hh, [tl(20), tl(120), "$M_1$", "$M_2$"], loc="lower right", ncol=4, columnspacing=0.8, handlelength=1.6)
letters(ax)
save(f, "fig03_modes")

# ---------- Fig. 4: mode shapes ----------
f, ax = grid4()
qty = (("u3_real", "$u_3$"), ("phi_real", "$\\hat\\phi$"), ("psi_real", "$\\hat\\psi$"), ("u2_real", "$u_2$"))
for a, (col, lab) in zip(ax, qty):
    for T in (20, 120):
        for mode, lw, mf in (("b1", 1.5, None), ("b2", 0.9, "white")):
            dd = shp[(shp.T_C == T) & (shp["mode"] == mode)].sort_values("x_h"); dd = dd[dd.x_h <= 2.0]
            st = dict(TS[T]); mk = st.pop("marker")
            a.plot(dd[col], dd.x_h, lw=lw, marker=mk, mfc=mf or st["color"], markevery=4, ms=3,
                   label=f"$M_{mode[1]}$, {tl(T)}", **st)
    a.axhline(0, color=GREY, lw=0.6); a.axvline(0, color=GREY, lw=0.4)
    a.set_ylim(2.0, -1.0); a.set_xlabel(lab); a.set_ylabel("$x_2/H$")
ax[0].legend(loc="lower right", fontsize=6.8)
letters(ax)
save(f, "fig04_shapes")

# ---------- Fig. 5: detuning at the reference frequency ----------
f, ax = grid4()
a = ax[0]
for T in TT:
    tline(a, w2.s_over_lambda0, w2[f"partner_{T}C"], T, markevery=4, label=tl(T))
a.axvline(S_P1, color=GREY, ls=":", lw=0.8)
a.set_xlabel("$s/\\lambda_0$"); a.set_ylabel("$T_{12}$"); a.legend(loc="lower right")
cases = (("(a) paper-1 width", "reference width", dict(color=BLACK, ls="-", marker="o")),
         ("(b) s(T) rule", "width rule $s(T)$", dict(color=ORANGE, ls="--", marker="s", mfc="white")),
         ("(c) local best width", "best width", dict(color=SKY, ls=":", marker="D", mfc="white")))
for a, col, yl in ((ax[1], "partner_T12", "$T_{12}$"), (ax[2], "left_in_b1", "$T_{11}$"),
                   (ax[3], "outside", "$\\mathcal{P}_{\\rm out}\\times10^{3}$")):
    for key, lab, st in cases:
        dd = s2[s2.case == key].sort_values("T_C"); a.plot(dd.T_C, dd[col] * (1e3 if col == "outside" else 1), label=lab, **st)
    a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel(yl); a.set_xticks([20, 70, 120])
ax[1].legend(loc="lower left")
letters(ax)
save(f, "fig05_detuning")

# ---------- Fig. 6: partner power maps of the lower pair ----------
f, ax = grid4(); lev = np.linspace(0.3, 0.92, 32)
for a, T in zip(ax[:3], TT):
    dd = grid3[grid3.T_C == T].pivot(index="s_over_lambda0", columns="r", values="partner_T12")
    cs = a.contourf(dd.columns, dd.index, dd.values, levels=lev, cmap="YlGnBu", extend="both")
    cn = a.contour(dd.columns, dd.index, dd.values, levels=[0.6, 0.7, 0.8, 0.85], colors="k", linewidths=0.5)
    a.clabel(cn, fontsize=6, fmt="%.2f", inline_spacing=2)
    b = bl[bl.T_C == T].iloc[0]
    a.plot(b.r_best, b.s_over_lambda0, marker="*", color="white", mec=BLACK, ms=10, ls="none")
    a.set_xlabel("$r$"); a.set_ylabel("$s/\\lambda_0$")
    a.text(0.96, 0.05, tl(T), transform=a.transAxes, ha="right", va="bottom", fontsize=8.5,
           bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85))
cax = ax[0].inset_axes([0.50, 0.88, 0.46, 0.045])
cb = f.colorbar(cs, cax=cax, orientation="horizontal", ticks=[0.3, 0.5, 0.7, 0.9])
cb.ax.tick_params(labelsize=6.5, direction="out", top=False, length=2); cb.set_label("$T_{12}$", fontsize=7.5, labelpad=1)
a = ax[3]
for T in TT:
    dd = grid3[(grid3.T_C == T) & (np.isclose(grid3.s_over_lambda0, 10.0))].sort_values("r")
    tline(a, dd.r, dd.partner_T12, T, markevery=3, label=tl(T))
a.axvline(R_P1, color=GREY, ls=":", lw=0.8)
a.set_xlabel("$r$"); a.set_ylabel("$T_{12}$ at $s/\\lambda_0=10$"); a.legend(loc="lower center")
letters(ax)
save(f, "fig06_maps")

# ---------- Fig. 7: re-tuning path of the lower pair ----------
f, ax = grid4()
a = ax[0]
cand = (("r_best", bl.r_best.values, dict(color=BLACK, ls="-", marker="o", lw=1.6), "best point"),
        ("r_iso_k_inc", fl.r_iso_k_inc.values, dict(color=PURPLE, ls="--", marker="s", mfc="white"), "equal $k_1H$"),
        ("r_iso_k_out", fl.r_iso_k_out.values, dict(color=SKY, ls=":", marker="D", mfc="white"), "equal $k_2H$"),
        ("r_iso_gap", fl.r_iso_gap.values, dict(color=ORANGE, ls="-.", marker="v", mfc="white"), "equal gap"),
        ("r_x", fl.r_x.values, dict(color=GREEN, ls="--", marker="^", mfc="white"), "nearest approach"),
        ("r_cut_out", fl.r_cut_out.values, dict(color=VERM, ls=":", marker="<", mfc="white"), "cut-off of $M_2$"),
        ("r_cut_next", fl.r_cut_next.values, dict(color=GREY, ls="-", marker=">", mfc="white"), "cut-off of $M_3$"))
for _, v, st, lab in cand:
    a.plot(bl.T_C, v / v[0], label=lab, ms=3, **st)
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$\\eta=r(T)/r(20\\,^\\circ\\mathrm{C})$"); a.set_ylim(0.995, 1.112)
a.legend(loc="upper left", fontsize=6.2, ncol=2, bbox_to_anchor=(0.1, 1.0), columnspacing=0.8)
a = ax[1]
a.plot(bl.T_C, bl.s_over_lambda0, **LOWS, label="best width")
a.axhline(S_P1, color=GREY, ls=":", lw=0.8, label="reference width")
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$s/\\lambda_0$"); a.set_ylim(9.5, 10.0); a.legend(loc="lower right")
a = ax[2]
a.plot(bl.T_C, bl.partner, **LOWS, label="re-tuned $(r,s)$")
dd = s2[s2.case == "(a) paper-1 width"].sort_values("T_C")
a.plot(dd.T_C, dd.partner_T12, color=VERM, ls="--", marker="s", mfc="white", label="fixed reference configuration")
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$T_{12}$"); a.set_ylim(0.78, 0.925); a.legend(loc="lower left")
a = ax[3]; tht = [theta("low", T) for T in cl.T_C]
a.plot(cl.T_C, cl.dphi, **LOWS, label="$\\Delta\\varphi$")
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$\\Delta\\varphi$ (rad)"); a.set_ylim(3.85, 3.99)
a2 = a.twinx(); a2.tick_params(direction="in")
a2.plot(cl.T_C, tht, color=ORANGE, ls="--", marker="s", mfc="white", label="$\\Theta$"); a2.set_ylabel("$\\Theta$"); a2.set_ylim(1.33, 1.42)
h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.legend(h1 + h2, l1 + l2, loc="lower left")
for a in ax:
    a.set_xticks(range(20, 121, 20))
letters(ax)
save(f, "fig07_retune")

# ---------- Fig. 8: upper pair ----------
f, ax = grid4()
a = ax[0]
for T in TT:
    dd = disp[(disp.pair == "up") & (disp.T_C == T)].sort_values("r")
    tline(a, dd.r, dd.k_b3_h - dd.k_b4_h, T, mark=False, label=tl(T))
    m = fu[fu.T_C == T].iloc[0]
    if bool(m.r_x_interior):
        a.plot(m.r_x, m.gap_min_h, marker=TS[T]["marker"], color=TS[T]["color"], ls="none")
a.set_xlim(1.0, 1.30); a.set_xlabel("$r$"); a.set_ylabel("$(k_3-k_4)H$"); a.legend(loc="upper right")
a = ax[1]; dd = ref4[(ref4.pair == "up") & (ref4.T_C == 120)].pivot(index="s_over_lambda0", columns="r", values="partner")
cs = a.pcolormesh(dd.columns, dd.index, np.ma.masked_invalid(dd.values), shading="nearest", cmap="YlGnBu", vmin=0.76, vmax=0.96)
a.set_facecolor("white")
b = bu[bu.T_C == 120].iloc[0]; a.plot(b.r_best, b.s_over_lambda0, marker="*", color="white", mec=BLACK, ms=10, ls="none")
a.set_xlabel("$r$"); a.set_ylabel("$s/\\lambda_0$")
f.colorbar(cs, ax=a, location="right", label="$T_{34}$ at 120 $^\\circ$C", ticks=[0.76, 0.80, 0.84, 0.88, 0.92, 0.96])
a = ax[2]
a.plot(bu.T_C, bu.r_best, **LOWS, label="$r$")
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$r$")
a2 = a.twinx(); a2.tick_params(direction="in")
a2.plot(bu.T_C, bu.s_over_lambda0, color=ORANGE, ls="--", marker="s", mfc="white", label="$s/\\lambda_0$")
a2.set_ylabel("$s/\\lambda_0$")
h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.legend(h1 + h2, l1 + l2, loc="lower right")
a.set_xticks([20, 70, 120])
a = ax[3]
fx = ref4[(ref4.pair == "up") & np.isclose(ref4.r, 1.03) & np.isclose(ref4.s_over_lambda0, 17.8)].sort_values("T_C")
a.plot(bu.T_C, bu.partner, **LOWS, label="re-tuned $(r,s)$")
a.plot(fx.T_C, fx.partner, color=VERM, ls="--", marker="s", mfc="white", label="20 $^\\circ$C best point fixed")
a.set_xlabel("$T$ ($^\\circ$C)"); a.set_ylabel("$T_{34}$"); a.set_xticks([20, 70, 120]); a.set_ylim(0.85, 0.975); a.legend(loc="center right")
letters(ax)
save(f, "fig08_upper")

# ---------- Fig. 9: local coupling of the dip (lower pair) ----------
f, ax = grid4()
for T in (20, 120):
    g = cur[(cur.pair == "low") & (cur.T_C == T)].sort_values("d_h"); row = cl[cl.T_C == T].iloc[0]
    sh = row.s_h; xx = np.linspace(-sh / 2, sh / 2, 801); dx = H0 * (1 - 4 * xx ** 2 / sh ** 2)
    dk = np.interp(dx, g.d_h, g.dk_h); cc = np.interp(dx, g.d_h, g.absC_h)
    ph = np.concatenate([[0.0], np.cumsum(0.5 * (dk[1:] + dk[:-1]) * np.diff(xx))])
    dens = np.abs(-8 * H0 * xx / sh ** 2) * cc
    tline(ax[0], g.d_h, g.absC_h, T, markevery=10, label=tl(T))
    tline(ax[1], xx, dk, T, markevery=100, label=tl(T))
    tline(ax[2], xx, ph, T, markevery=100, label=tl(T))
    tline(ax[3], xx, dens, T, markevery=100, label=tl(T))
ax[0].set_xlabel("$d/H$"); ax[0].set_ylabel("$|C_{21}|H$")
ax[1].set_ylabel("$\\Delta k\\,H=(k_1-k_2)H$"); ax[1].set_ylim(0.33, 0.475); ax[2].set_ylabel("$\\varphi(x_1)$ (rad)")
ax[3].set_ylabel("$|d'(x_1)|\\,|C_{21}(d(x_1))|\\,H$")
for a in ax[1:]:
    a.set_xlabel("$x_1/H$")
for a, loc in zip(ax, ("lower right", "upper right", "lower right", "upper center")):
    a.legend(loc=loc)
letters(ax)
save(f, "fig09_local")

# ---------- Fig. 10: coupled-mode model against the full solution ----------
f, ax = grid4()
a = ax[0]
a.plot(cl.T_C, cl.P_sem, **LOWS, label="full solution")
a.plot(cl.T_C, cl.P_2, color=SKY, ls="--", marker="s", mfc="white", label="two modes")
a.plot(cl.T_C, cl.P_all, color=PURPLE, ls=":", marker="D", mfc="white", label="all trapped modes")
a.set_ylabel("$T_{12}$"); a.set_ylim(0.87, 0.917); a.legend(loc="lower left")
a = ax[1]
a.plot(cl.T_C, 1e3 * cl.d_2, color=SKY, ls="--", marker="s", mfc="white", label="two modes")
a.plot(cl.T_C, 1e3 * cl.d_all, color=PURPLE, ls=":", marker="D", mfc="white", label="all trapped modes")
a.axhline(0, color=GREY, lw=0.6); a.set_ylim(-0.2, 3.0)
a.set_ylabel("$(T_{12}^{\\rm CM}-T_{12}^{\\rm SEM})\\times10^{3}$"); a.legend(loc="center right")
a = ax[2]; US = (("P_2", "two modes", dict(color=SKY, ls="--", marker="s", mfc="white")),
                 ("P_3", "three modes", dict(color=GREEN, ls="-.", marker="v", mfc="white")),
                 ("P_all", "five modes", dict(color=PURPLE, ls=":", marker="D", mfc="white")))
a.plot(cu.T_C, cu.P_sem, **LOWS, label="full solution")
for c, lab, st in US:
    a.plot(cu.T_C, cu[c], label=lab, **st)
a.plot(cm6.T_C, cm6.P_6, color=VERM, ls="none", marker="x", ms=5, label="five modes and $b_5$")
a.set_ylabel("$T_{34}$"); a.set_ylim(0.945, 1.005); a.legend(handles=a.get_lines()[:1], loc="lower right")
a = ax[3]
for c, lab, st in US:
    a.plot(cu.T_C, 1e3 * cu["d" + c[1:]], label=lab, **st)
a.plot(cm6.T_C, 1e3 * cm6.dP_6, color=VERM, ls="none", marker="x", ms=5, label="five modes and $b_5$")
a.axhline(0, color=GREY, lw=0.6); a.set_ylim(0, 50)
a.set_ylabel("$(T_{34}^{\\rm CM}-T_{34}^{\\rm SEM})\\times10^{3}$"); a.legend(loc="lower right", fontsize=6.6, ncol=2)
for k, a in enumerate(ax):
    a.set_xlabel("$T$ ($^\\circ$C)"); a.set_xticks(range(20, 121, 20) if k < 2 else [20, 70, 120])
letters(ax)
save(f, "fig10_coupled")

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
