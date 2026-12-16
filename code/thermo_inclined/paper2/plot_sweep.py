"""Figure for docs/22: partner power and radiated fraction against the gap g for the three cases (from sweep_<case>.csv).
Run: python3 plot_sweep.py -> out/array/sweep.png"""
import os, sys, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "out", "array")
CASES = (("low", "b2", "lower pair, s/λ0 = 9.915 (one dip 0.988)"), ("low_half", "b2", "lower pair, s/λ0 = 5.0 (one dip 0.501, added case)"),
         ("up", "b4", "upper pair, s/λ0 = 6.75 (one dip 0.817)"))
fig, ax = plt.subplots(3, 2, figsize=(11, 8.5), sharex="row")
for i, (name, par, title) in enumerate(CASES):
    f = os.path.join(OUT, f"sweep_{name}.csv"); hdr = open(f).readlines()[2].strip().split(",")
    d = np.loadtxt(f, delimiter=",", skiprows=3); col = {h: j for j, h in enumerate(hdr)}; g = d[:, 0]
    for k, st in (("M0", dict(color="C1", ls="--", lw=1.2, label="M0 two-path (prediction)")),
                  ("M2", dict(color="C2", ls=":", lw=1.4, label="M2 trapped-mode cascade")),
                  ("M3", dict(color="k", lw=0.9, label="M3 full-trace cascade"))):
        P = d[:, col[f"t_{k}_{par}_re"]]**2 + d[:, col[f"t_{k}_{par}_im"]]**2
        ax[i, 0].plot(g, P, **st)
    ax[i, 0].set_ylabel(f"partner power |t|² ({par})"); ax[i, 0].set_title(title, fontsize=9)
    for k, c in (("M2", "C2"), ("M3", "k")):
        ax[i, 1].plot(g, d[:, col[f"rad_{k}"]], color=c, lw=0.9, ls=":" if k == "M2" else "-", label=k)
    ax[i, 1].set_ylabel("1 − T − R (trapped modes)")
ax[0, 0].legend(fontsize=8); ax[0, 1].legend(fontsize=8)
for a in ax[-1]: a.set_xlabel("gap g / λ0")
ax[1, 0].set_xlabel("gap g / λ0"); ax[1, 1].set_xlabel("gap g / λ0")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "sweep.png"), dpi=150)
