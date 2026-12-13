"""Quasi-Love mode 1 vs poling angle gamma: thermal off vs on, and its size vs layer thickness h."""
import sys, numpy as np
sys.path.insert(0, "../benchmark_liu2008")
from love_pe_pm import roots_in_c, bulk_speed
import liu2008_table1 as T1
from materials import PZT4, CoFe2O4, tensors
from solver import find_root
cL = bulk_speed(T1.PZT4)
lines = []
for kt in [0.3, 1.0]:
    kh = 2*np.pi*kt
    c0 = roots_in_c(kh, 0.5*cL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0")[0]
    for h in [1e-3, 1e-6, 1e-8]:
        c_off = c_on = c0
        for g in np.arange(0, 46, 5):
            gr = np.radians(g)
            tLo, tSo = tensors(PZT4, gr, False), tensors(CoFe2O4, gr, False)
            tL, tS = tensors(PZT4, gr, True), tensors(CoFe2O4, gr, True)
            c_off = find_root(c_off, kh, h, tLo, tSo, dict(law="fourier"))
            c_on = find_root(c_on, kh, h, tL, tS, dict(law="fourier"))
            lines.append(f"k~={kt} h={h:.0e} gamma={g:2.0f}  off {c_off.real/cL:.10f} (Im {c_off.imag/cL:+.1e})  "
                         f"Fourier {c_on.real/cL:.10f}  dRe/c {(c_on.real-c_off.real)/c_off.real:+.2e}  Im/c {c_on.imag/c_on.real:+.2e}")
            print(lines[-1], flush=True)
open("scan_gamma.txt", "w").write("\n".join(lines) + "\n")
