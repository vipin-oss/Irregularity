"""Paper 2 follow-up, task A (extra check): one dip at the paper-1 lower-pair point (case low, Omega 4.956508,
s/lambda0 9.915) with substrate depth Ls 3, 6, 12 h (PML 2 Ls / 3, scan element size).  Splits the one-dip remainder
(called 'radiated' in paper 1, Ls 3) into the fourth guided mode b3, which is trapped for Ls >= 6, and the rest.
Sensitivity study of one discretisation, not a convergence proof.  Run: python3 followup_onedip_Ls.py
-> out/followup/A_onedip_Ls.txt"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import followup_power as FP, followup_A as FA
L = []
def P(s=""): L.append(s); print(s, flush=True)
P(__doc__.split("\n")[0]); P("Fractions of the incident power (b1 incident).  deficit = 1 - sum T - sum R over the modes trapped at that Ls.")
for Ls in (3, 6, 12):
    c = FP.Case("low", FP.cfg_Ls(Ls)); o = FA.single_dip(c)
    N = c.N; e = np.zeros(N, complex); e[c.jinc] = 1; t = c.Sd[N:, :N] @ e
    T = {c.lab[i]: float(abs(t[j])**2 * c.Pf[j].real / c.Pinc.real) for i, j in enumerate(c.ftr)}
    P(f"Ls {Ls:2d} h: trapped {c.lab}; T " + ", ".join(f"{k} {v:.6f}" for k, v in T.items())
      + f"; deficit {o['deficit']:.6f} = PML {o['pml']:.6f} + end R {o['nong_R']:.6f} + end L {o['nong_L']:.1e} (closure {o['closure']:.1e})")
open(os.path.join(HERE, "out", "followup", "A_onedip_Ls.txt"), "w").write("\n".join(L) + "\n")
