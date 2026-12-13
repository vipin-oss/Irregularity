"""Fig. 5 with CoFe2O4 stiffened modulus forced to the Table 1 value cbar44 = 48.33 GPa
(Table 1's c44, h15, mu11 give 47.23 GPa; the paper's plot starts at 3.02/2.596 = 1.163)."""
import numpy as np, warnings
warnings.filterwarnings("ignore")
from love_pe_pm import roots_in_c, bulk_speed
from liu2008_table1 import PZT4, CoFe2O4
S = dict(CoFe2O4); S["mu11"] = S["h15"] ** 2 / (48.33e9 - S["c44"])   # about 9.98e-5
cL, cS = bulk_speed(PZT4), bulk_speed(S)
print("start value", round(cS / cL, 4))
for k, v in [(0.1, 1.137), (0.3, 1.072), (0.5, 1.043), (1.0, 1.02)]:
    r = sorted(roots_in_c(2 * np.pi * k, cL * (1 + 1e-7), cS * (1 - 1e-9), PZT4, S, n=3000, elec="open0", mag="open0"))
    print(f"k~={k}: ours {r[0]/cL:.3f}, paper {v}")
for m, guess in [(2, 0.85), (3, 1.67), (4, 2.55)]:
    for k in np.arange(guess - 0.15, guess + 0.2, 0.005):
        r = roots_in_c(2 * np.pi * k, cL * (1 + 1e-7), cS * (1 - 1e-9), PZT4, S, n=3000, elec="open0", mag="open0")
        if len(r) >= m:
            print(f"mode {m} first appears at k~ = {k:.3f} (paper about {guess})"); break
