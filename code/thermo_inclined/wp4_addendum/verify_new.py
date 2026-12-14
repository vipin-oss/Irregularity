"""Check of the off-reference-frequency x12 maximum found by freq.py: finer production meshes and the
independent solver (wp4/indep.py).  -> out/verify_new.txt"""
from common_add import *
from indep import Model, Ports, solve as isolve
P = Log("verify_new.txt", "off-reference-frequency maxima, x12, H0 0.3")
ref = Problem("x12", SCAN); Om0, kt0 = ref.Om, ref.kt_ref
M = Model(hx=0.12, nl=6, ns=10, npml=6)
for r, sl in ((0.90, 10.43), (0.95, 8.13)):
    for name, cfg in (("scan p5", SCAN), ("fine p6", FINE), ("p7 Ls4.5 Lp3", dict(FINE, p=7, nS=9, Ls=4.5, Lp=3.0, nP=6))):
        pb = Problem(cfg=cfg, Om=r*Om0, kt_ref=kt0, b_inc=1); o = solve(pb, 0.3, sl); m = o["modes"]; i, j = m.index("b1"), m.index("b2")
        P(f"r {r} s/l0 {sl} [{name}]: modes " + ", ".join(f"{a} k~ {k.real/2/np.pi:.6f}" for a, k in zip(m, o["k"]))
          + f"; partner {o['T'][i, j]:.6f} same {o['T'][i, i]:.6f} radiated {o['rad'][i]:.5f} recip {o['recip']:.1e}")
    kt = o["k"].real/(2*np.pi); q = isolve(M, r*Om0, 0.3, sl/kt0, kt, pt=Ports(M, r*Om0))
    P(f"r {r} s/l0 {sl} [independent I-fine]: partner {q['T'][i, j]:.6f} same {q['T'][i, i]:.6f}; max |dT| vs p7 {np.abs(q['T'][i]-o['T'][i]).max():.1e}")
