"""One shared figure style (navy, brick, sage, ochre; STIX as the Times-compatible fallback)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
NAVY, BRICK, SAGE, OCHRE, GREY = "#2B4162", "#B0523C", "#5E8C6A", "#C29B4B", "#7A7A7A"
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
