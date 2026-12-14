"""Addendum figures from out/*.csv -> figs/."""
import os, csv
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)); out = os.path.join(here, "out"); figs = os.path.join(here, "figs")
ds = "PZT4C / CoFe$_2$O$_4$, $\\gamma=45^\\circ$, $H_0/h=0.3$, no heat"
def save(f, n):
    for e in ("pdf", "png"): f.savefig(os.path.join(figs, f"{n}.{e}"), dpi=200, bbox_inches="tight")
f, ax = plt.subplots(1, 2, figsize=(8, 3.2), sharey=True)
for a, c in zip(ax, ("x12", "x34")):
    d = pd.read_csv(os.path.join(out, f"freq_{c}.csv"))
    for name, lab in (("peak1", "width of 1st max"), ("node1", "width of 1st min"), ("peak2", "width of 2nd max")):
        q = d[d["set"] == name].sort_values("r"); a.plot(q.r, q.partner, ".-", ms=3, label=lab)
    q = d[d["set"] == "opt_max"].sort_values("r"); a.plot(q.r, q.partner, "ks--", ms=4, label="1st max, width re-optimised")
    a.set_title(c); a.set_xlabel(r"$\Omega/\Omega_0$")
ax[0].set_ylabel("partner power"); ax[0].legend(fontsize=7); f.suptitle(ds, fontsize=9); save(f, "figA1_frequency")
e = pd.read_csv(os.path.join(out, "edge_asym.csv"))
f, a = plt.subplots(figsize=(5.5, 3.5))
for (c, H), q in e.groupby(["case", "H0"]):
    a.semilogx(q.window, q.reduced_max / (q.estimate), "o-", ms=3, label=f"{c}, $H_0$={H}")
a.axhline(1, color="k", lw=0.8, ls="--"); a.set_xlabel(r"window $s/\lambda$"); a.set_ylabel("period maximum / edge estimate")
a.legend(fontsize=7); a.set_title("coupled-mode model (checked by 2D solution up to 200)", fontsize=8); save(f, "figA2_edge_ratio")
