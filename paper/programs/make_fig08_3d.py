"""Optional graphical-abstract figure: 3D view of the long-dip power ridge (M3 -> M4, set A, H0/h = 0.3)
from the stored 7 x 7 nodes in data/map_x34_peak_zoom.npz.  Faceted surface = linear interpolation between computed nodes only
(no smoothing).  Python3 make_fig08_3d.py -> ../figures/fig08_peak_3D.pdf"""
import os, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix", "font.size": 9, "pdf.fonttype": 42})
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"); FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "extras")
q = np.load(os.path.join(D, "map_x34_peak_zoom.npz")); S, R = np.meshgrid(q["s"], q["r"]); T = q["T"]
ro = json.load(open(os.path.join(D, "reopt_long.json")))["refined_A"]; so = json.load(open(os.path.join(D, "optima.json")))["x34_CLEVITE_long"]
zlo = float(np.floor(T.min() * 10) / 10); nrm = Normalize(zlo, 1.0)
f = plt.figure(figsize=(6.6, 3.6), layout="constrained"); gs = f.add_gridspec(1, 2, width_ratios=[1.25, 1], wspace=0.12); ax = f.add_subplot(gs[0], projection="3d"); a2 = f.add_subplot(gs[1])
ax.plot_surface(S, R, T, cmap="YlGnBu", norm=nrm, edgecolor="0.35", linewidth=0.4, alpha=0.95, rstride=1, cstride=1)
ax.scatter(S.ravel(), R.ravel(), T.ravel(), s=7, c="k", depthshade=False, label="computed nodes")
ax.scatter([ro["s_over_lambda0"]], [ro["r"]], [ro["T"]], s=45, marker="D", c="#D95319", edgecolors="k", linewidths=0.6, depthshade=False, label="refined SEM optimum", zorder=10)
ax.set_xlabel(r"$s/\lambda_0$", labelpad=4); ax.set_ylabel(r"$\Omega/\Omega_0$", labelpad=6); ax.set_zlabel("partner power", labelpad=6)
ax.set_zlim(zlo, 1.0); ax.set_box_aspect((1.1, 1, 0.7)); ax.view_init(elev=28, azim=-58); ax.tick_params(labelsize=7); ax.set_yticks([0.916, 0.920, 0.924]); ax.set_xticks([54, 58, 62])
ax.legend(loc="upper left", fontsize=7, frameon=False); ax.set_title("(a) faceted surface through the 7 × 7 nodes", loc="left", fontsize=9)
im = a2.contourf(q["s"], q["r"], T, levels=np.linspace(zlo, 1.0, 17), cmap="YlGnBu", norm=nrm, extend="neither")
a2.plot(S.ravel(), R.ravel(), "k.", ms=3); a2.plot(ro["s_over_lambda0"], ro["r"], "D", ms=6, mfc="#D95319", mec="k", mew=0.6)
a2.set_xlabel(r"$s/\lambda_0$"); a2.set_ylabel(r"$\Omega/\Omega_0$"); a2.set_title("(b) same nodes, plan view", loc="left", fontsize=9)
f.colorbar(im, ax=a2, label="partner power (same scale as (a))", ticks=np.round(np.linspace(zlo, 1.0, 5), 2))
f.savefig(os.path.join(FIG, "fig08_peak_3D.pdf"), dpi=400)
print("max node", float(T.max()), "refined", ro["T"])
