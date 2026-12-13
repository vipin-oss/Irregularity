"""Effective phase speed across the parabolic dip vs k~ for H0/h = 0, 0.1, 0.2, 0.3,
gamma = 0 and 45 deg, dT = 0 and 100 K, LS heat conduction, h = 1 um.
Also checks: H0 = 0 gives the flat root; gamma = 0, dT = 0, heat off gives Liu's SH solver at each local thickness."""
import sys, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "../benchmark_liu2008")
from love_pe_pm import roots_in_c, bulk_speed
import liu2008_table1 as T1
from materials import PZT4, CoFe2O4, tensors, thermal_prestress
from solver import find_root
from irregular import across_dip, local_k
h = 1e-6; cL = bulk_speed(T1.PZT4); law = dict(law="LS", tau0=1e-12)
lines = []
# --- check A: gamma = 0, heat off, dT = 0: local k at thickness H equals Liu's 9x9 root at k*H
tL, tS = tensors(PZT4, 0, False), tensors(CoFe2O4, 0, False)
kh0 = 2*np.pi*0.5
c0 = roots_in_c(kh0, 0.5*cL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0")[0]
om = kh0 / h * c0
for H in [1.1e-6, 1.3e-6]:
    k = local_k(om, H, kh0/h, tL, tS, dict(law="fourier"))
    cl = roots_in_c(k.real*H, 0.5*cL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0")[0]
    lines.append(f"check A  H/h={H/h:.1f}: local c = {om/k.real/cL:.10f}, Liu 9x9 at kH = {cl/cL:.10f}, rel diff {abs(om/k.real-cl)/cl:.1e}")
print("\n".join(lines), flush=True)
def media(g, dT):
    a, b = tensors(PZT4, np.radians(g), True), tensors(CoFe2O4, np.radians(g), True)
    a["s0"] = thermal_prestress(a, b, dT)[0, 0]; return a, b
kts = np.array([0.2, 0.3, 0.5, 0.75, 1.0])
ratios = [0.0, 0.1, 0.2, 0.3]
res = {}
for g in [0, 45]:
    for dT in [0, 100]:
        for kt in kts:
            kh = 2*np.pi*kt
            tL, tS = media(0, dT)
            c = roots_in_c(kh, 0.5*cL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4,
                           elec="open0", mag="open0", sigma0_L=tL["s0"])[0] + 0j
            for gg in np.arange(0, g + 0.01, 2.5):
                tL, tS = media(gg, dT); c = find_root(c, kh, h, tL, tS, law)
            k0 = kh / h; om = k0 * c          # complex omega? keep real frequency:
            om = (k0 * c).real
            kf = local_k(om, h, k0, tL, tS, law)
            for r in ratios:
                mk, t, ks = across_dip(om, h, r*h, kf, tL, tS, law, n=21)
                ceff = om / mk.real
                res[(g, dT, kt, r)] = (ceff, mk.imag)
                lines.append(f"gamma={g:2d} dT={dT:3d} k~={kt:.2f} H0/h={r:.1f}  c_eff/c_sh={ceff/cL:.8f}  <Im k> h={mk.imag*h:+.2e}")
                print(lines[-1], flush=True)
open("scan_irregular.txt", "w").write("\n".join(lines) + "\n")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for g, a in zip([0, 45], ax):
    for r, col in zip(ratios, ["k", "C0", "C1", "C3"]):
        for dT, ls in [(0, "-"), (100, "--")]:
            y = [res[(g, dT, kt, r)][0]/cL for kt in kts]
            a.plot(kts, y, ls + "o", ms=3, color=col, label=f"H0/h={r}, ΔT={dT} K")
    a.set_title(f"γ = {g}°: effective phase speed across the dip (LS, h = 1 μm)", fontsize=8)
    a.set_xlabel("k~ = kh/2π (flat part)"); a.set_ylabel("c_eff / c_sh(PZT-4)"); a.legend(fontsize=6)
fig.tight_layout(); fig.savefig("fig_irregular.png", dpi=150)
