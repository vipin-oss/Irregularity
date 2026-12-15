"""Fig. 1: scattering geometry, material axes and computational truncation (2D schematic, not to scale).
Run: python3 make_fig01.py  -> ../figures/fig01_geometry.pdf (vector; the matte texture is a low-resolution raster layer)."""
import os, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyArrowPatch, Arc
from scipy.ndimage import gaussian_filter
plt.rcParams.update({"font.family": "STIX Two Text" if False else "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix", "font.size": 9.5, "pdf.fonttype": 42})
NAVY, TEAL, BRICK = "#1F3A5F", "#1F6F66", "#A23B2A"
LAY, SUB, LAY_E, SUB_E = "#DCE7F5", "#DDEBDD", "#7F95B5", "#7FA58C"
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
rng = np.random.default_rng(3)

def texture(ax, poly, ext, base, amp=0.05):
    n = gaussian_filter(rng.normal(size=(260, 520)), 1.1); n = (n - n.mean()) / n.std()
    rgb = np.array(matplotlib.colors.to_rgb(base)); img = np.clip(rgb[None, None, :] * (1 + amp * n[..., None]), 0, 1)
    im = ax.imshow(img, extent=ext, aspect="auto", zorder=0, interpolation="bilinear"); im.set_clip_path(poly)

def arrow(ax, p, q, col, lw=1.3, ms=9, style="-|>", **k): ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, color=col, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0, **k))

f = plt.figure(figsize=(6.3, 5.0), layout="constrained"); gs = f.add_gridspec(2, 2, height_ratios=[1.75, 1], width_ratios=[1, 1.25])
# ---------------- (a) -----------------
a = f.add_subplot(gs[0, :]); a.set_title("(a) Scattering geometry", loc="left", fontweight="bold", fontsize=10.5)
X0, X1, YT, YB = -5.6, 5.6, -1.3, 2.7; s, H0 = 4.0, 0.9
xx = np.linspace(-s / 2, s / 2, 201); dd = H0 * (1 - 4 * xx**2 / s**2)
lay = Polygon(np.r_[[[X0, YT], [X1, YT], [X1, 0.0]], np.c_[xx[::-1], 0 * xx + 0.0][:0], np.c_[xx[::-1], dd[::-1]], [[X0, 0.0]]], closed=True, fc=LAY, ec="none", zorder=1)
sub = Polygon(np.r_[[[X0, 0.0]], np.c_[xx, dd], [[X1, 0.0], [X1, YB], [X0, YB]]], closed=True, fc=SUB, ec="none", zorder=1)
a.add_patch(lay); a.add_patch(sub); texture(a, lay, (X0, X1, 0.0, YT), LAY); texture(a, sub, (X0, X1, YB, 0.0), SUB)
a.plot([X0, -s / 2], [0, 0], color="k", lw=1.2, zorder=3); a.plot(xx, dd, color="k", lw=1.6, zorder=3); a.plot([s / 2, X1], [0, 0], color="k", lw=1.2, zorder=3)
a.plot([X0, X1], [YT, YT], color="k", lw=1.2, zorder=3)
for xg in (-s / 2, s / 2): a.plot([xg, xg], [YT, 0], color="0.35", lw=0.8, ls=":", zorder=3)
a.plot([0, 0], [YT, 0], color="0.35", lw=0.8, ls=":", zorder=3); a.plot([-s / 2, s / 2], [0, 0], color="0.35", lw=0.8, ls=":", zorder=3)
# labels and arrows
a.text(0, -0.92, "Piezoelectric layer", ha="center", va="center", color=NAVY, fontweight="bold", fontsize=10.5, zorder=5)
a.text(0, 2.3, "Piezomagnetic half-space", ha="center", va="center", color=TEAL, fontweight="bold", fontsize=10.5, zorder=5)
a.text(0.0, YT - 0.30, r"Traction-free surface: $\sigma_{i2}=D_2=B_2=0$", ha="center", va="center", fontsize=9.5)
a.text(X1 + 0.05, YT - 0.30, r"$x_2=-h$", ha="right", va="center", fontsize=9.5)
arrow(a, (-5.35, -0.88), (-3.0, -0.88), NAVY); a.text(-4.2, -0.95, "Incident $m$", ha="center", va="bottom", color=NAVY, fontsize=9.5)
arrow(a, (-3.0, -0.40), (-5.35, -0.40), NAVY); a.text(-4.2, -0.29, "Reflected $n$", ha="center", va="top", color=NAVY, fontsize=9.5)
arrow(a, (3.0, -0.68), (5.35, -0.68), NAVY); a.text(4.2, -0.76, "Transmitted $n$", ha="center", va="bottom", color=NAVY, fontsize=9.5)
a.text(-s / 2 - 0.12, -1.02, r"$-s/2$", ha="right", va="center", fontsize=9.5, zorder=5); a.text(s / 2 + 0.12, -1.02, r"$s/2$", ha="left", va="center", fontsize=9.5, zorder=5)
arrow(a, (-s / 2, -0.45), (s / 2, -0.45), "k", lw=0.9, ms=7, style="<|-|>"); a.text(0, -0.45, "$s$", ha="center", va="center", fontsize=9.5, bbox=dict(fc=LAY, ec="none", pad=0.6), zorder=6)
arrow(a, (0, 0.0), (0, H0), BRICK, lw=1.2, ms=7, style="<|-|>"); a.text(0.14, 0.38, "$H_0$", color=BRICK, ha="left", va="center", fontsize=9.5)
a.text(X1 - 0.05, 0.14, r"Flat interface, $x_2=0$", ha="right", va="top", fontsize=9.5, zorder=5)
for sg in (-1, 1):
    xs = sg * 1.35; ys = H0 * (1 - 4 * xs**2 / s**2); arrow(a, (xs, ys + 0.08), (sg * 2.25, 1.55), TEAL, lw=1.5, ms=10)
a.text(3.0, 1.15, "Substrate radiation", color=TEAL, ha="left", va="center", fontsize=9.5, zorder=5)
xl = -2.0; yl = H0 * (1 - 4 * xl**2 / s**2)
a.annotate("", xy=(xl, yl), xytext=(-3.75, 0.62), arrowprops=dict(arrowstyle="-", color="0.25", lw=0.8, shrinkA=0, shrinkB=0), zorder=4)
a.text(-3.80, 0.68, r"Bonded interface $x_2=d(x_1)$", ha="right", va="center", fontsize=9.5, zorder=5)
arrow(a, (X0 - 0.12, YT), (X0 - 0.12, 0), "k", lw=0.9, ms=7, style="<|-|>"); a.text(X0 - 0.30, YT / 2, "$h$", ha="right", va="center", fontsize=10)
a.set_xlim(X0 - 0.6, X1 + 0.05); a.set_ylim(YB, YT - 0.55); a.axis("off")
# ---------------- (b) -----------------
b = f.add_subplot(gs[1, 0]); b.set_title("(b) Material axes", loc="left", fontweight="bold", fontsize=10.5); b.set_aspect("equal"); b.axis("off"); b.set_xlim(-1.3, 3.0); b.set_ylim(-1.5, 2.1)
arrow(b, (0, 0), (1.55, 0), "k", lw=1.2, ms=9); b.text(1.62, 0.0, "$x_3$", va="center", fontsize=10)
arrow(b, (0, 0), (0, -1.15), "k", lw=1.2, ms=9); b.text(0.0, -1.32, "$x_2$", ha="center", va="center", fontsize=10)
b.add_patch(plt.Circle((0, 0), 0.13, fc="w", ec="k", lw=1.0, zorder=4)); b.add_patch(plt.Circle((0, 0), 0.03, fc="k", ec="k", zorder=5)); b.text(-0.2, 0.0, "$x_1$", ha="right", va="center", fontsize=10)
g = np.deg2rad(45); arrow(b, (0, 0), (1.45 * np.cos(g), 1.45 * np.sin(g)), BRICK, lw=1.6, ms=10); b.text(1.12, 1.25, "Poling direction", color=BRICK, ha="left", va="center", fontsize=9.5)
b.add_patch(Arc((0, 0), 1.0, 1.0, theta1=0, theta2=45, color=BRICK, lw=1.0)); b.text(0.72, 0.17, r"$45^\circ$", color=BRICK, ha="left", va="center", fontsize=9.5)
b.text(1.62, -0.33, r"Polar axis: $x_3$", color=TEAL, ha="left", va="center", fontsize=9.5)
# ---------------- (c) -----------------
c = f.add_subplot(gs[1, 1]); c.set_title("(c) Computational truncation", loc="left", fontweight="bold", fontsize=10.5); c.axis("off"); c.set_xlim(-6.3, 6.3); c.set_ylim(4.3, -1.9)
Ls, Lp, L, hh = 2.0, 1.3, 5.0, 0.55
c.add_patch(Rectangle((-L, 0), 2 * L, Ls, fc=SUB, ec="none")); c.add_patch(Rectangle((-L, Ls), 2 * L, Lp, fc="#D9DDE6", ec="none", hatch="////", lw=0)); c.add_patch(Rectangle((-L, -hh), 2 * L, hh, fc=LAY, ec="none"))
c.add_patch(Rectangle((-L, -hh), 2 * L, hh + Ls + Lp, fc="none", ec="k", lw=1.2)); c.plot([-L, L], [Ls, Ls], color="0.3", lw=0.9, ls="--"); c.plot([-L, L], [0, 0], color="0.3", lw=0.9)
c.text(0, -hh / 2, "Piezoelectric layer", ha="center", va="center", fontsize=9, color=NAVY)
c.text(0, Ls / 2 + 0.05, "Physical substrate", ha="center", va="center", fontsize=9.5, color=TEAL); c.text(0, Ls + Lp / 2, "Perfectly matched layer (PML)", ha="center", va="center", fontsize=9.5, bbox=dict(fc="#EEF0F5", ec="none", pad=1.5))
for sg, nm in ((-1, "left"), (1, "right")):
    c.text(sg * (L + 0.18), -hh - 0.38, r"$x_1=%sL$" % ("-" if sg < 0 else ""), ha="center", va="center", fontsize=9.5)
    c.text(sg * (L + 1.25), 0.75, "modal\nradiation\nport", rotation=0, ha="center", va="center", fontsize=8.5, color=BRICK, linespacing=1.0)
    c.plot([sg * L] * 2, [-hh, Ls], color=BRICK, lw=2.4, solid_capstyle="butt")
c.text(-L - 0.12, Ls, r"$x_2=L_s$", ha="right", va="center", fontsize=9.5); c.text(L + 0.12, Ls + Lp, r"$x_2=L_s+L_p$", ha="left", va="center", fontsize=9.5)
c.set_xlim(-7.6, 8.6)
f.savefig(os.path.join(FIG, "fig01_geometry.pdf"), dpi=300)
