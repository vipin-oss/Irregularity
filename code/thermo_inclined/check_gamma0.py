"""Check 1: at gamma = 0 the full 18x18 thermo-MEE system must give Liu's SH root exactly,
with thermal coupling ON (SH decouples from P-SV + temperature)."""
import sys, numpy as np
sys.path.insert(0, "../benchmark_liu2008")
from love_pe_pm import roots_in_c, bulk_speed
import liu2008_table1 as T1
from materials import PZT4, CoFe2O4, tensors
from solver import find_root
h = 1e-3
cL = bulk_speed(T1.PZT4)
tL, tS = tensors(PZT4, 0.0, True), tensors(CoFe2O4, 0.0, True)
out = []
for kt in [0.1, 0.3, 0.5, 1.0, 2.0]:
    kh = 2*np.pi*kt
    c_liu = roots_in_c(kh, 0.5*cL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0")[0]
    for law in [dict(law="fourier"), dict(law="LS", tau0=1e-12), dict(law="DPL", tauq=2e-12, tauT=1e-12), dict(law="MGT", tau=1e-12, kstar_ratio=1e9)]:
        c = find_root(c_liu*(1+1e-3), kh, h, tL, tS, law)
        out.append(f"k~={kt:.1f} {law['law']:7s} Liu {c_liu/cL:.10f}  full {c.real/cL:.10f}  Im {c.imag/cL:+.1e}  rel diff {abs(c-c_liu)/c_liu:.1e}")
print("\n".join(out)); open("check_gamma0.txt","w").write("\n".join(out)+"\n")
