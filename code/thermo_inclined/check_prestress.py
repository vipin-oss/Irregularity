"""Check 2: gamma = 0, heat coupling off, layer initial stress from a uniform dT.
Full 18x18 solver vs the independent 9x9 Liu-type solver with sigma0_11 in the layer."""
import sys, numpy as np
sys.path.insert(0, "../benchmark_liu2008")
from love_pe_pm import roots_in_c, bulk_speed
import liu2008_table1 as T1
from materials import PZT4, CoFe2O4, tensors, thermal_prestress
from solver import find_root
h = 1e-3; cL = bulk_speed(T1.PZT4); out = []
tS = tensors(CoFe2O4, 0.0, False)
for dT in [-100, 100, 200]:
    tL = tensors(PZT4, 0.0, False)
    sig = thermal_prestress(tL, tS, dT); tL["s0"] = sig[0, 0]
    out.append(f"dT={dT:+d} K: layer sigma0_11 = {sig[0,0]/1e6:+.2f} MPa, sigma0_33 = {sig[2,2]/1e6:+.2f} MPa, sigma0_22 = {sig[1,1]:.1e} Pa")
    for kt in [0.3, 1.0]:
        kh = 2*np.pi*kt
        r = roots_in_c(kh, 0.5*cL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0", sigma0_L=sig[0,0])
        c9 = r[0]
        c18 = find_root(c9*(1+1e-3), kh, h, tL, tS, dict(law="fourier"))
        out.append(f"   k~={kt}: 9x9 {c9/cL:.10f}   18x18 {c18.real/cL:.10f}   rel diff {abs(c18-c9)/c9:.1e}")
print("\n".join(out)); open("check_prestress.txt","w").write("\n".join(out)+"\n")
