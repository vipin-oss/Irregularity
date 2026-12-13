"""Sanity checks of love_pe_pm.py against closed-form limits. Run: python3 check_limits.py"""
import numpy as np
from scipy.optimize import brentq
from love_pe_pm import roots_in_c, bulk_speed, stiff

# Classical Love wave: no coupling, slow layer on fast half-space:
# tan(kh*b) = cbar_S*qm/(cbar_L*b),  b = sqrt(c^2/cL^2 - 1), qm = sqrt(1 - c^2/cS^2)
L = dict(c44=2.0e10, e15=0.0, h15=0.0, eps11=1e-9, mu11=5e-6, rho=4000.0)
S = dict(c44=6.0e10, e15=0.0, h15=0.0, eps11=1e-10, mu11=1e-4, rho=5000.0)
cL, cS = bulk_speed(L), bulk_speed(S)
def love(c, kh):
    b = np.sqrt((c / cL) ** 2 - 1); qm = np.sqrt(1 - (c / cS) ** 2)
    return np.tan(kh * b) - stiff(S) * qm / (stiff(L) * b)
worst = 0
for kh in [0.5, 1.0, 2.0, 5.0]:
    r_num = roots_in_c(kh, cL * 1.0001, cS * 0.9999, L, S, elec="short", mag="short")
    cs = np.linspace(cL * 1.0001, cS * 0.9999, 20000); v = love(cs, kh)
    r_cf = [brentq(love, cs[i], cs[i + 1], args=(kh,)) for i in range(len(cs) - 1)
            if np.sign(v[i]) != np.sign(v[i + 1]) and abs(v[i]) < 50 and abs(v[i + 1]) < 50]
    worst = max([worst] + [abs(a - b) for a, b in zip(r_num, r_cf)])
    print(f"kh={kh}: code {np.round(r_num, 3)}  closed form {np.round(r_cf, 3)}")
print("max difference (m/s):", worst)
assert worst < 1e-3
print("Classical Love limit: PASS")
