"""WP3 figures B (scattering vs WKB) and C (thermal trends).  Every figure carries the data-set label.
Usage: python3 make_figs.py  -> out/fig_B_scatter.png, out/fig_C_thermal.png"""
import csv
from common3 import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import run_scatter as RS
LAB = header("PZT4_CLEVITE", "gamma 45 deg").replace("DATASET: ", "")
def rows(fn):
    return list(csv.DictReader(l for l in open(os.path.join(OUT3, fn)) if not l.startswith("#")))
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
cols = {"iso05": "C0", "liu075": "C1", "x12": "C3", "liu10": "C2", "x34": "C4"}
for name, (b, kt, c) in RS.FREQ.items():
    for H0, ls in ((0.1, ":"), (0.3, "-")):
        rr = [r for r in rows(f"scatter_{name}.csv") if r["incident"] == f"b{b}" and float(r["H0"]) == H0]
        sl = np.array([float(r["s_over_lambda"]) for r in rr]); Ts = np.array([float(r[f"T_b{b}"]) for r in rr])
        dph = np.array([abs(np.angle(np.exp(1j * (float(r["phase_T_same_vs_flat"]) - float(r["WKB_phase_unwrapped"]))))) for r in rr])
        lb = f"{name} (b{b}, k~ {kt})" if H0 == 0.3 else None
        ax[0].loglog(sl, np.maximum(1 - Ts, 1e-7), ls, marker="o", color=cols[name], label=lb)
        ax[1].loglog(sl, np.maximum(dph, 1e-5), ls, marker="o", color=cols[name], label=lb)
ax[0].set_xlabel("dip width s / wavelength"); ax[0].set_ylabel("1 - |T_same|^2 (power leaving the incident mode)")
ax[1].set_xlabel("dip width s / wavelength"); ax[1].set_ylabel("|phase(full) - phase(single-mode WKB)| [rad]")
ax[0].set_title("solid: H0 = 0.3 h, dotted: H0 = 0.1 h", fontsize=9); ax[1].set_title("single-mode WKB predicts |T_same|^2 = 1", fontsize=9)
ax[0].legend(fontsize=7); fig.suptitle(LAB + "; heat off", fontsize=8); fig.tight_layout()
fig.savefig(os.path.join(OUT3, "fig_B_scatter.png"), dpi=140)
# thermal
tr = rows("thermal_trends.csv")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for j, hh in enumerate(("1e-06", "1e-07")):
    for st, mk in (("A", "o"), ("B", "s")):
        for b, col in ((1, "C3"), (2, "C0")):
            rr = [r for r in tr if r["h_m"] == hh and r["thermal_set"] == st and int(r["branch"]) == b]
            kt = [float(r["k_tilde"]) for r in rr]
            for law, ls in (("LS wt0=1", "-"), ("MGT wt=1; tK*/K=0.9", "--")):
                ax[j].plot(kt, [float(r[law]) / float(r["Fourier"]) for r in rr], ls, marker=mk, color=col, ms=4,
                           label=f"b{b}, set {st}, {law.replace(';', ',')}")
    ax[j].axvline(0.9275, color="k", lw=0.6); ax[j].set_xlabel("k~ = k h / 2 pi"); ax[j].set_title(f"h = {float(hh)*1e9:.0f} nm", fontsize=9)
ax[0].set_ylabel("delta(law) / delta(Fourier), delta = -Im c / Re c"); ax[1].legend(fontsize=6)
fig.suptitle(LAB + "; thermal constants ASSUMED (sets A, B); dimensionless trends only", fontsize=8); fig.tight_layout()
fig.savefig(os.path.join(OUT3, "fig_C_thermal.png"), dpi=140)
print("figures written")
