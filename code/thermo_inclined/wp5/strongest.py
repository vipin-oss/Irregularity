"""WP5 task 6: thermal effect at the local (Omega, width) optimum of freq_opt.py, 2-D solver only.  -> out/strongest.txt
dT: uniform static prestress.  isentropic: adiabatic moduli in both media (real part of heat conduction)."""
from common5 import *
from thermal import media, CL
from scipy.optimize import minimize_scalar
exec(open(os.path.join(W5, "operators.py")).read())
P = Log("strongest.txt", "x12 at r = 0.9096, s/lambda0 = 9.915, H0 0.3; thermal constants ASSUMED")
r, sl0 = 0.9096, 9.915
ref = Problem("x12", SCAN); Om, kt0 = r*ref.Om, ref.kt_ref
def run(dQ0=0, dQ1=0):
    with modified(dQ0, dQ1):
        pb = Problem(cfg=SCAN, Om=Om, kt_ref=kt0, b_inc=1)
        def T(sl):
                o = solve(pb, 0.3, sl); assert len(pb.fp) == 3
                return o["T"][1, 0]   # by position in k order (incident 2nd, partner 1st), NOT by label: labels can flip under a small k shift
        a = minimize_scalar(lambda s: -T(s), bounds=(sl0-1, sl0+1), method="bounded", options=dict(xatol=1e-5))
        return T(sl0), T(a.x), a.x
v0 = run(); P(f"heat off: partner {v0[0]:.6f} at s/l {sl0}; max over width {v0[1]:.6f} at {v0[2]:.4f}")
cases = [(f"dT {d:+.0f} K", (dQ_prestress(media("A", dT=d)[0]["s0"]), 0)) for d in (100.0, -100.0)]
for setn in "AB":
    tL, tS = media(setn, thermal=True); cases.append((f"isentropic {setn}", (dQ_isentropic(tL), dQ_isentropic(tS))))
for tag, (a, b) in cases:
    v = run(a, b)
    P(f"{tag:14s}: change at fixed width {v[0]-v0[0]:+.2e}; change of max over width {v[1]-v0[1]:+.2e}; width shift ds/s {(v[2]-v0[2])/v0[2]:+.2e}")
