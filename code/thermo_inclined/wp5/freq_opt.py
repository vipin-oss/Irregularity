"""Joint refinement of (Omega, width) around the largest sample of freq_low.py / WP4 freq.py, then checks on finer
meshes and with the independent solver.  A LOCAL optimum in two parameters only.  -> out/freq_opt.txt"""
from common5 import *
from scipy.optimize import minimize
sys.path.insert(0, os.path.join(W5, "..", "wp4"))
from indep import Model, Ports, solve as isolve
P = Log("freq_opt.txt", "heat off; x12, H0 0.3: local two-parameter optimum")
ref = Problem("x12", SCAN); Om0, kt0 = ref.Om, ref.kt_ref
def T(r, sl, cfg=SCAN):
    pb = Problem(cfg=cfg, Om=r*Om0, kt_ref=kt0, b_inc=1); o = solve(pb, 0.3, sl); i, j = o["modes"].index("b1"), o["modes"].index("b2")
    return o["T"][i, j], o, pb
res = minimize(lambda x: -T(x[0], x[1])[0], [0.90, 10.43], method="Nelder-Mead",
               options=dict(initial_simplex=[[0.90, 10.43], [0.925, 10.43], [0.90, 9.9]], xatol=2e-3, fatol=2e-6, maxiter=80))
r, sl = res.x
P(f"local optimum: r = {r:.4f} (Omega {r*Om0:.4f}), s/lambda0 = {sl:.3f} (s/h {sl/kt0:.3f}); {res.nfev} evaluations")
for name, cfg in (("scan p5", SCAN), ("fine p6", FINE), ("p7 Ls4.5 Lp3", dict(FINE, p=7, nS=9, Ls=4.5, Lp=3.0, nP=6))):
    v, o, pb = T(r, sl, cfg); i = o["modes"].index("b1")
    P(f"  {name:14s}: partner {v:.6f}, same {o['T'][i, i]:.6f}, radiated {o['rad'][i]:.6f}, recip {o['recip']:.1e}, modes {o['modes']}")
M = Model(hx=0.12, nl=6, ns=10, npml=6); v, o, pb = T(r, sl); kt = o["k"].real/(2*np.pi)
q = isolve(M, r*Om0, 0.3, sl/kt0, kt, pt=Ports(M, r*Om0)); i, j = o["modes"].index("b1"), o["modes"].index("b2")
P(f"  independent   : partner {q['T'][i, j]:.6f}, same {q['T'][i, i]:.6f}")
P("  neighbourhood (scan p5): " + "; ".join(f"r{dr:+.3f} s/l{ds:+.2f}: {T(r+dr, sl+ds)[0]:.5f}" for dr, ds in ((0.01, 0), (-0.01, 0), (0, 0.3), (0, -0.3))))
