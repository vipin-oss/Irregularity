"""Reproduce Figs. 2, 4 and 5 of Liu et al. (2008) with the general determinant in love_pe_pm.py.
Surface conditions as in the paper, Eqs. (16)-(17): traction free, D2 = 0, B2 = 0 (vacuum neglected)
-> elec='open0', mag='open0'. Axes as in the paper: k~ = kh/(2 pi), c~ = c / c_sh(layer).
Reference points were read by eye from the published figures (accuracy about +-0.02 on the c~ axis)."""
import numpy as np, matplotlib, warnings
warnings.filterwarnings("ignore")
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from love_pe_pm import roots_in_c, bulk_speed, group_velocity
from liu2008_table1 import BaTiO3, PZT4, PZT7, CoFe2O4, TerfenolD

BC = dict(elec="open0", mag="open0")

def curves(L, S, kt, nmodes, n=3000):
    cL, cS = bulk_speed(L), bulk_speed(S)
    C = np.full((len(kt), nmodes), np.nan)
    for i, k in enumerate(kt):
        r = roots_in_c(2 * np.pi * k, cL * (1 + 1e-7), cS * (1 - 1e-9), L, S, n=n, **BC)
        r = sorted(r)
        for j, c in enumerate(r[:nmodes]):
            C[i, j] = c / cL
    return C

def gvel(kt, ct):
    g = np.full_like(ct, np.nan); ok = ~np.isnan(ct)
    if ok.sum() > 3:
        g[ok] = group_velocity(kt[ok], ct[ok])
    return g

def at(kt, C, k):
    return float(np.interp(k, kt[~np.isnan(C)], C[~np.isnan(C)]))

report = []
# ---------- Fig. 2: Terfenol-D layer on BaTiO3 half-space, 4 modes ----------
kt = np.concatenate([np.linspace(0.002, 0.8, 200), np.linspace(0.81, 2.6, 60)])
C2 = curves(TerfenolD, BaTiO3, kt, 4)
ref2 = {1: [(0.1, 1.75), (0.2, 1.37), (0.3, 1.22), (0.5, 1.10), (1.0, 1.03)],
        2: [(0.3, 2.16), (0.4, 1.86), (0.5, 1.65), (0.7, 1.41), (1.0, 1.25)]}
fig, ax = plt.subplots(figsize=(6, 4.5))
for m in range(4):
    ax.plot(kt, C2[:, m], "-", label=f"phase, mode {m+1} (ours)")
    ax.plot(kt, gvel(kt, C2[:, m]), ":", lw=1)
for m, pts in ref2.items():
    ax.plot(*zip(*pts), "ko", ms=4, mfc="none", label="Liu Fig. 2 (read)" if m == 1 else None)
ax.set_ylim(0.4, 2.8); ax.set_xlabel("k~ = kh/2pi"); ax.set_ylabel("c/c_sh(Terfenol-D)")
ax.set_title("Fig. 2 check: Terfenol-D layer on BaTiO3"); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig("cmp_fig2.png", dpi=150)
report.append("Fig 2: c~ at k~->0 (ours) = %.3f ; paper text says 2.589" % C2[0, 0])
for m, pts in ref2.items():
    for k, v in pts:
        report.append("Fig 2 mode %d k~=%.2f: ours %.3f, paper %.2f" % (m, k, at(kt, C2[:, m - 1], k), v))
for m in range(1, 4):
    first = kt[np.where(~np.isnan(C2[:, m]))[0][0]]
    report.append("Fig 2 mode %d first appears at k~ = %.3f" % (m + 1, first))
g1 = gvel(kt, C2[:, 0]); report.append("Fig 2 mode 1 group velocity minimum %.3f at k~ = %.3f" % (np.nanmin(g1), kt[np.nanargmin(g1)]))

# ---------- Fig. 4: Terfenol-D layer on BaTiO3 / PZT-4 / PZT-7, lowest mode ----------
kt4 = np.linspace(0.002, 1.0, 300)
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
G = {}
for name, S in [("PZT-7", PZT7), ("PZT-4", PZT4), ("BaTiO3", BaTiO3)]:
    c = curves(TerfenolD, S, kt4, 1)[:, 0]; g = gvel(kt4, c); G[name] = g
    ax[0].plot(kt4, c, label=name); ax[1].plot(kt4, g, label=name)
    report.append("Fig 4 %s: c~ at k~->0 = %.3f, at k~=0.2: %.3f, at 0.4: %.3f" % (name, c[0], at(kt4, c, 0.2), at(kt4, c, 0.4)))
d = G["BaTiO3"] - G["PZT-4"]; i = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
report.append("Fig 4b: group velocity of Terfenol-D/BaTiO3 crosses Terfenol-D/PZT-4 at k~ = %s ; paper: 0.1094"
              % [round(float(kt4[j]), 4) for j in i])
d = G["BaTiO3"] - G["PZT-7"]; i = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
report.append("Fig 4b: BaTiO3 vs PZT-7 crossing at k~ = %s" % [round(float(kt4[j]), 4) for j in i])
for a, t in zip(ax, ["phase", "group"]):
    a.set_xlabel("k~"); a.set_ylabel(f"{t} velocity / c_sh(Terfenol-D)"); a.legend()
ax[0].set_ylim(0.9, 2.7); ax[1].set_ylim(0.8, 2.7)
fig.suptitle("Fig. 4 check"); fig.tight_layout(); fig.savefig("cmp_fig4.png", dpi=150)

# ---------- Fig. 5: PZT-4 layer on CoFe2O4 half-space, 4 modes ----------
kt5 = np.concatenate([np.linspace(0.005, 1.0, 120), np.linspace(1.02, 4.6, 120)])
C5 = curves(PZT4, CoFe2O4, kt5, 4)
ref5 = {1: [(0.1, 1.137), (0.3, 1.072), (0.5, 1.043), (1.0, 1.02)]}
fig, ax = plt.subplots(figsize=(6, 4.5))
for m in range(4):
    ax.plot(kt5, C5[:, m], "-", label=f"phase, mode {m+1} (ours)")
    ax.plot(kt5, gvel(kt5, C5[:, m]), ":", lw=1)
ax.plot(*zip(*ref5[1]), "ko", ms=4, mfc="none", label="Liu Fig. 5 (read)")
ax.axhline(bulk_speed(CoFe2O4) / bulk_speed(PZT4), color="gray", lw=0.6)
ax.axhline(1.163, color="r", lw=0.6, ls="--", label="paper's start value 1.163")
ax.set_ylim(0.9, 1.22); ax.set_xlabel("k~"); ax.set_ylabel("c/c_sh(PZT-4)")
ax.set_title("Fig. 5 check: PZT-4 layer on CoFe2O4"); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig("cmp_fig5.png", dpi=150)
report.append("Fig 5: start value (ours) %.4f = c_sh(CoFe2O4)/c_sh(PZT-4) from Table 1 inputs; paper plots 1.163" % (bulk_speed(CoFe2O4) / bulk_speed(PZT4)))
for k, v in ref5[1]:
    report.append("Fig 5 mode 1 k~=%.2f: ours %.3f, paper %.3f" % (k, at(kt5, C5[:, 0], k), v))
for m in range(1, 4):
    first = kt5[np.where(~np.isnan(C5[:, m]))[0][0]]
    report.append("Fig 5 mode %d first appears at k~ = %.3f (paper about %s)" % (m + 1, first, ["0.85", "1.67", "2.55"][m - 1]))
open("compare_report.txt", "w").write("\n".join(report) + "\n")
print("\n".join(report))
