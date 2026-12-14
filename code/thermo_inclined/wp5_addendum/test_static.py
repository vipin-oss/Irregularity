"""static solver checks and size of the equilibrium correction.  -> out/static.txt"""
import time
from static import *
P = Log("static.txt", "static thermoelastic equilibrium, dT = +100 K, constants ASSUMED") if False else None
lines = []
def P(t): print(t, flush=True); lines.append(t)
for setn in "AB":
    (tL, tS), xS, xL, (sig, D, B) = uniform_states(setn, 100.0)
    old = media(setn, dT=100.0)[0]["s0"]
    P(f"set {setn}: flat layer sigma11 {sig[0,0]/1e6:+.3f}, sigma33 {sig[2,2]/1e6:+.3f}, sigma13 {sig[0,2]/1e6:+.3f} MPa "
      f"(coupled, D2=B2=0); WP5 value used (E=H=0 formula) {old/1e6:+.3f} MPa; ratio {sig[0,0]/old:.4f}")
S = Static(0.0, 8.0)
x = np.array([-3.0, 0.1, 2.0]); s11 = S.stress(x, np.full(3, -0.4), True)[0]; sub = S.stress(x, np.full(3, 0.7), False)
P(f"H0 = 0 test: layer s11/s0 - 1 = {np.abs(s11*C0/S.s0-1).max():.1e}; substrate max |sigma|/s0 = {max(np.abs(v).max() for v in sub)*C0/abs(S.s0):.1e}")
for sl, kt, tag in ((6.66, .9275, "x12 max1"), (19.85, .9275, "x12 max2"), (6.76, 1.1325, "x34 max1"), (12.05, .75, "liu075 max1"), (9.915, .9275, "strongest")):
    s = sl/kt; t0 = time.time()
    S = Static(0.3, s); s0 = S.s0/C0
    slope = 4*0.3/s
    P(f"{tag}: s/h {s:.3f}; traction jump of uniform s0 on the curved interface, max |s0 d'|/sqrt(1+d'^2) / s0 = {slope/np.sqrt(1+slope**2):.3f}  ({time.time()-t0:.0f} s)")
    xx = np.linspace(-s/2-2, s/2+2, 801); d = S.depth(xx)
    edge = np.abs(np.abs(xx)-s/2) < 0.25
    for name, lay, y in (("layer mid-thickness", True, -1+0.5*(1+d)), ("layer at interface", True, d-1e-9), ("substrate at interface", False, d+1e-9), ("surface", True, -1+1e-9+0*d)):
        s11, s12, s22 = S.stress(xx, y, lay)
        ref = s0 if lay else 0.0
        P(f"   {name:24s} |s11-ref|/s0 max {np.abs(s11-ref).max()/s0:.3f} (away from dip edges {np.abs(s11-ref)[~edge].max()/s0:.3f}), rms {np.sqrt(np.mean((s11-ref)**2))/s0:.3f}; "
          f"|s12|/s0 {np.abs(s12).max()/s0:.3f}; |s22|/s0 {np.abs(s22).max()/s0:.3f}")
    s11, s12, s22 = S.stress(xx[~edge], (d-1e-9)[~edge], True); b11, b12, b22 = S.stress(xx[~edge], (d+1e-9)[~edge], False)
    dd = np.where(np.abs(xx) < s/2, -8*0.3*xx/s**2, 0)[~edge]
    j1 = (-dd*(s11-b11) + (s12-b12)); j2 = (-dd*(s12-b12) + (s22-b22))
    P(f"   traction jump of the computed field (away from edges) max /s0 {max(np.abs(j1).max(), np.abs(j2).max())/s0:.1e}")
    if tag == "x12 max1":
        a = np.array(S.stress(xx[~edge], (-1+0.5*(1+d))[~edge], True))
        for what, kw in (("finer mesh at the dip edges (h0 0.008)", dict(h0=0.008)), ("smaller domain (Ls 7, margin 7)", dict(Ls=7.0, margin=7.0))):
            b = np.array(Static(0.3, s, **kw).stress(xx[~edge], (-1+0.5*(1+d))[~edge], True))
            P(f"   {what}: max change of stress at mid-thickness /s0 {np.abs(a-b).max()/s0:.1e}")
open(os.path.join(ADIR, "out", "static.txt"), "w").write("\n".join(lines)+"\n")
