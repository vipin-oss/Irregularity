"""Phase and group velocity curves for the two Liu et al. (2008) configurations. Run: python3 run_liu2008.py"""
import numpy as np, matplotlib, warnings
warnings.filterwarnings("ignore")
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from love_pe_pm import BaTiO3, CoFe2O4, bulk_speed, dispersion_curves, group_velocity

kh = np.linspace(0.05, 10, 160)
cases = [("open", "short"), ("short", "short"), ("open", "open"), ("short", "open")]
configs = {"a_PM_layer_on_PE": (CoFe2O4, BaTiO3), "b_PE_layer_on_PM": (BaTiO3, CoFe2O4)}
rows = []
for name, (L, S) in configs.items():
    cL, cS = bulk_speed(L), bulk_speed(S)
    print(f"{name}: layer bulk {cL:.2f} m/s, half-space bulk {cS:.2f} m/s")
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for el, mg in cases:
        C = dispersion_curves(L, S, kh, nmodes=3, elec=el, mag=mg)
        for m in range(C.shape[1]):
            c = C[:, m]
            if np.all(np.isnan(c)):
                continue
            ok = ~np.isnan(c)
            cg = np.full_like(c, np.nan); cg[ok] = group_velocity(kh[ok], c[ok])
            ls = {"open": "-", "short": ":"}[el]
            col = {"short": "tab:blue", "open": "tab:red"}[mg]
            ax[0].plot(kh[ok], c[ok], ls, color=col, lw=1.2 + 0.8 * (m == 0), label=f"elec {el}, mag {mg}, mode {m+1}")
            ax[1].plot(kh[ok], cg[ok], ls, color=col, lw=1.2 + 0.8 * (m == 0))
            for k_, c_, g_ in zip(kh[ok], c[ok], cg[ok]):
                rows.append((name, el, mg, m + 1, k_, c_, g_))
    for a, t in zip(ax, ["phase velocity c (m/s)", "group velocity c_g (m/s)"]):
        a.axhline(cL, color="k", lw=0.5); a.axhline(cS, color="k", lw=0.5)
        a.set_xlabel("kh"); a.set_ylabel(t)
    ax[0].legend(fontsize=7); fig.suptitle(name.replace("_", " ")); fig.tight_layout()
    fig.savefig(f"fig_{name}.png", dpi=150)
    for kk in [0.5, 1, 2, 5]:
        C = dispersion_curves(L, S, [kk], nmodes=1, elec="open", mag="short")
        print(f"   kh={kk}: first mode (elec open, mag short) c = {C[0,0]:.3f} m/s")
np.savetxt("liu2008_curves.csv", np.array([r[4:] for r in rows]), delimiter=",",
           header="kh,c_phase,c_group (config/BC/mode in liu2008_curves_index.txt)", comments="")
with open("liu2008_curves_index.txt", "w") as f:
    for r in rows:
        f.write(f"{r[0]},{r[1]},{r[2]},{r[3]}\n")
