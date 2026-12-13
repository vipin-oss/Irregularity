"""Fourier vs LS vs DPL vs MGT on quasi-Love mode 1 at gamma = 45 deg, k~ = 1, several thicknesses.
Relaxation times 1e-12 s are ILLUSTRATIVE (no measured values for these ceramics)."""
import sys, numpy as np
sys.path.insert(0, "../benchmark_liu2008")
from love_pe_pm import roots_in_c, bulk_speed
import liu2008_table1 as T1
from materials import PZT4, CoFe2O4, tensors
from solver import find_root
cL = bulk_speed(T1.PZT4); kt = 1.0; kh = 2*np.pi*kt; gr = np.radians(45)
c0 = 0.9881502491 * cL
tLo, tSo = tensors(PZT4, gr, False), tensors(CoFe2O4, gr, False)
tL, tS = tensors(PZT4, gr, True), tensors(CoFe2O4, gr, True)
laws = [dict(law="fourier"), dict(law="LS", tau0=1e-12), dict(law="DPL", tauq=1e-12, tauT=0.5e-12),
        dict(law="MGT", tau=1e-12, kstar_ratio=1e11)]
lines = []
for h in [1e-3, 1e-6, 1e-7, 1e-8, 1e-9]:
    coff = find_root(c0, kh, h, tLo, tSo, dict(law="fourier"))
    f = kh / h * coff.real / (2*np.pi)
    row = [f"h={h:.0e} m (f = {f:.2e} Hz)"]
    for L in laws:
        c = find_root(coff, kh, h, tL, tS, L)
        row.append(f"{L['law']}: dRe/c {(c.real-coff.real)/coff.real:+.3e}, Im/c {c.imag/c.real:+.3e}")
    lines.append("  |  ".join(row)); print(lines[-1], flush=True)
open("compare_laws.txt", "w").write("\n".join(lines) + "\n")
