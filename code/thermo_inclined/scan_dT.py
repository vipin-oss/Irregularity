"""Quasi-Love mode 1 with uniform dT (thermal initial stress in the layer) and heat coupling (LS),
for poling angles 0, 30, 45 deg.  At each k~ the root is followed in gamma (2.5 deg steps) from Liu's root,
and the SH fraction |u3|^2/|u|^2 at the interface is printed so mode mixing is visible.  h = 1 um."""
import sys, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "../benchmark_liu2008")
from love_pe_pm import roots_in_c, bulk_speed
import liu2008_table1 as T1
from materials import PZT4, CoFe2O4, tensors, thermal_prestress
from solver import find_root, sh_fraction
h = 1e-6; cL = bulk_speed(T1.PZT4); law = dict(law="LS", tau0=1e-12)
kts = np.array([0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0])
gams = np.arange(0, 45.01, 2.5)
def media(g, dT):
    a, b = tensors(PZT4, np.radians(g), True), tensors(CoFe2O4, np.radians(g), True)
    a["s0"] = thermal_prestress(a, b, dT)[0, 0]; return a, b
lines = []; res = {}
for dT in [0, 100]:
    for kt in kts:
        kh = 2*np.pi*kt
        tL, tS = media(0, dT)
        c = roots_in_c(kh, 0.5*cL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4,
                       elec="open0", mag="open0", sigma0_L=tL["s0"])[0] + 0j
        for g in gams:
            tL, tS = media(g, dT)
            c = find_root(c, kh, h, tL, tS, law)
            if g in (0, 30, 45):
                f = sh_fraction(c, kh, h, tL, tS, law)
                res[(g, dT, kt)] = (c, f)
                lines.append(f"dT={dT:3d} k~={kt:.2f} gamma={g:4.1f}  c/c_sh={c.real/cL:.8f}  Im c/c={c.imag/c.real:+.2e}  SH fraction={f:.3f}")
                print(lines[-1], flush=True)
open("scan_dT.txt", "w").write("\n".join(lines) + "\n")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for g, col in zip([0, 30, 45], ["k", "C0", "C3"]):
    for dT, ls in [(0, "-"), (100, "--")]:
        c = np.array([res[(g, dT, kt)][0] for kt in kts])
        ax[0].plot(kts, c.real/cL, ls + "o", ms=3, color=col, label=f"γ={g}°, ΔT={dT} K")
        if g: ax[1].semilogy(kts, -c.imag/c.real, ls + "o", ms=3, color=col, label=f"γ={g}°, ΔT={dT} K")
ax[0].set_xlabel("k~ = kh/2π"); ax[0].set_ylabel("c / c_sh(PZT-4)"); ax[0].legend(fontsize=7)
ax[0].set_title("Quasi-Love mode 1, PZT-4 on CoFe2O4, LS, h = 1 μm", fontsize=9)
ax[1].set_xlabel("k~"); ax[1].set_ylabel("−Im c / Re c"); ax[1].legend(fontsize=7); ax[1].set_title("Attenuation (γ = 0 has none)", fontsize=9)
fig.tight_layout(); fig.savefig("fig_dT.png", dpi=150)
