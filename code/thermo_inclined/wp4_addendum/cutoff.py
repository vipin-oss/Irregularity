"""The one scan point with negative inferred radiation: incident near-cut-off mode b3 of x12 (H0 0.1, s/l 100).
Substrate depth / mesh dependence; b1 (mode of interest) alongside.  -> out/cutoff.txt"""
from common_add import *
P = Log("cutoff.txt", "near-cut-off mode b3 of x12: H0 0.1, s/lambda 100")
for name, cfg in (("p5 Ls3", SCAN), ("p6 Ls3", FINE), ("p6 Ls4.5", dict(FINE, Ls=4.5, nS=9)), ("p6 Ls6", dict(FINE, Ls=6.0, nS=12)),
                  ("p6 Ls9", dict(FINE, Ls=9.0, nS=18))):
    pb = Problem("x12", cfg); o = solve(pb, 0.1, 100.0); m = o["modes"]
    s = f"{name:16s}: modes {m}; "
    if "b3" in m:
        a = m.index("b3"); kt = o["k"][a].real/(2*np.pi); c = pb.Om/o["k"][a].real
        s += f"b3 k~ {kt:.6f} (c/cL {c:.6f}), radiated {o['rad'][a]:+.2e}, sum T {o['T'][a].sum():.6f}; "
    b = m.index("b1"); s += f"incident b1: radiated {o['rad'][b]:+.2e}, partner b2 {o['T'][b, m.index('b2')]:.6f}"
    s += f"; reciprocity defect {o['recip']:.1e}"
    if "b3" in m:
        keep = [i for i in range(len(m)) if m[i] != "b3"]; T = o["T"][np.ix_(keep, keep)]; s += f", without b3 {np.abs(T-T.T).max():.1e}"
    P(s)
