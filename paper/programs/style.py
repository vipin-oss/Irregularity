"""One shared figure style: the MATLAB default colour order (blue, orange, yellow, purple, green, cyan, maroon); STIX as the Times-compatible fallback."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
NAVY, BRICK, SAGE, OCHRE, GREY = "#0072BD", "#D95319", "#77AC30", "#EDB120", "#7F7F7F"; PURPLE, CYAN, MAROON = "#7E2F8E", "#4DBEEE", "#A2142F"
C = [NAVY, BRICK, SAGE, OCHRE]; LS = ["-", "--", "-.", ":"]
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "lines.linewidth": 1.3, "axes.linewidth": 0.7,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
W = 6.5
def grid(r, c, h, **kw):
    f, ax = plt.subplots(r, c, figsize=(W, h), layout="constrained", squeeze=False, **kw)
    for k, a in enumerate(ax.flat):
        a.set_title(f"({chr(97+k)})", loc="left", fontsize=9, pad=3)
    return f, ax
def top_legend(f, a, ncol=4):
    h, l = a.get_legend_handles_labels(); f.legend(h, l, loc="outside upper center", ncol=ncol)

def zoom_inset(ax, rect, xlim, ylim, lw=None, ticks=None):
    """enlarged copy of the curves of ax inside an inset (no data altered); the zoomed window is outlined on the parent"""
    ins = ax.inset_axes(rect)
    for ln in ax.get_lines():
        x, y = ln.get_xdata(), ln.get_ydata()
        ins.plot(x, y, color=ln.get_color(), ls=ln.get_linestyle(), lw=lw or ln.get_linewidth())
    ins.set_xlim(*xlim); ins.set_ylim(*ylim); ins.tick_params(labelsize=8, length=2.5, pad=1.5); ins.locator_params(nbins=3)
    if ticks: ins.set_xticks(ticks[0]); ins.set_yticks(ticks[1])
    for sp in ins.spines.values(): sp.set_linewidth(0.8)
    ax.indicate_inset_zoom(ins, edgecolor="0.25", lw=0.8, alpha=1.0)
    return ins

# softened MATLAB-jet colour map: same hue order, pulled 58 % towards white (pastel) so it is bright but not glaring
import numpy as _np
from matplotlib.colors import ListedColormap as _LC
_j = matplotlib.colormaps["jet"](_np.linspace(0.06, 0.95, 256))[:, :3]
SOFTJET = _LC(_np.clip(0.42 * _j + 0.58, 0, 1), name="softjet")

TEAL = "#0F766E"
