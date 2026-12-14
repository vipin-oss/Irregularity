"""WP5 figures from out/*.csv -> figs/."""
import os
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)); out = os.path.join(here, "out"); figs = os.path.join(here, "figs")
ds = "PZT4C / CoFe$_2$O$_4$, $\\gamma=45^\\circ$, $H_0/h=0.3$"
def save(f, n):
    for e in ("pdf", "png"): f.savefig(os.path.join(figs, f"{n}.{e}"), dpi=200, bbox_inches="tight")
f, ax = plt.subplots(1, 3, figsize=(9.5, 3.2), sharey=True)
for a, c in zip(ax, ("x12", "x34", "liu075")):
    d = pd.read_csv(os.path.join(out, f"predict_{c}.csv")); d = d[d.observable == "max1"]
    for pre, lab, mk in (("P1 k only, dT", "k only (P1)", "x"), ("P2 rebuilt model, dT", "rebuilt model (P2)", "o"), ("R  2-D solver, dT", "2-D solver (R)", "s")):
        q = d[d.variant.str.startswith(pre)]; T = q.variant.str.split().str[-1].astype(float)
        o = np.argsort(T.values); a.plot(T.values[o], q.dT.astype(float).values[o], mk + "-", ms=5, mfc="none", label=lab)
    a.set_title(c); a.set_xlabel("uniform $\\Delta T$ (K)")
ax[0].set_ylabel("change of 1st-maximum value"); ax[0].legend(fontsize=7); f.suptitle(ds + ", static prestress", fontsize=9); save(f, "figW1_prestress")
q = pd.read_csv(os.path.join(out, "freq_low.csv")); w4 = pd.read_csv(os.path.join(here, "..", "wp4_addendum", "out", "freq_x12.csv"))
w4 = w4[w4["set"] == "opt_max"]
f, a = plt.subplots(figsize=(5, 3.2))
r = np.r_[q.r.values, w4.r.values]; v = np.r_[q.partner.values, w4.partner.values]; o = np.argsort(r)
a.plot(r[o], v[o], "ko-", ms=4); a.plot(0.9096, 0.987556, "r*", ms=10, label="local 2-parameter optimum 0.9876")
a.set_xlabel(r"$\Omega/\Omega_0$"); a.set_ylabel("largest partner power over width"); a.legend(fontsize=7); a.set_title("x12, " + ds + ", heat off", fontsize=8)
save(f, "figW2_frequency")
