"""WP2 part C: sensitivity of the guided roots to the material inputs that WP2 could not verify.
Nothing in ../materials.py is changed: each variant is a copy (variant()).  Writes out/sensitivity.txt.

Case: gamma = 45 deg, k~ = 1 (wavelength = h), LS law (tau0 = 1 ps), dT = 0, both roots of the 45 deg
avoided crossing (seeds 0.9427 and 0.9882 c_L).  For each variant the root is re-solved from the base
root by continuation: the changed constants go from the base to the variant value in NSTEP equal
steps, each step seeded by the previous root and accepted only by S2.accept with MAC >= 0.9 against the
previous step's mode (the step is halved otherwise).  The last column but one is the MAC of the final
mode against the base mode.  A direct solve from the base root is NOT used: for the [N91] stiffness set
at h = 10 nm it jumps to the other branch of the avoided crossing (MAC 0.07), see WP2 report.
Reported: change of Re c (relative), Im c / Re c, and (heat off) change of the elastic speed."""
from common2 import *
lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
LS = dict(law="LS", tau0=1e-12)
N91 = dict(c11=139.00e9, c12=77.84e9, c13=74.28e9, c33=115.41e9, c66=30.58e9)   # check_materials A2
VARS = [("base", {}, {}),
        ("PZT p3 = -2.6e-4 C/m2K", dict(p3=-2.6e-4), {}),
        ("PZT p3 = +2.6e-4 C/m2K", dict(p3=+2.6e-4), {}),
        ("PZT p3 = -4.0e-4 C/m2K", dict(p3=-4.0e-4), {}),
        ("CFO m3 = -36.2e-5 Wb/m2K", {}, dict(m3=-36.2e-5)),
        ("CFO m3 = +36.2e-5 Wb/m2K", {}, dict(m3=+36.2e-5)),
        ("CFO C = 500 J/kgK", {}, dict(C=500.0)),
        ("CFO C = 750 J/kgK", {}, dict(C=750.0)),
        ("PZT K = 1.8 W/mK", dict(K1=1.8, K3=1.8), {}),
        ("PZT in-plane set from [N91]", dict(N91), {})]
SEEDS = (0.9426930341, 0.9881502491)

NSTEP = 8
def blend(base, var, t):
    return {kk: (base[kk] + t*(var[kk]-base[kk]) if isinstance(base[kk], float) else base[kk]) for kk in base}

def follow(Lv, Sv, h, cb, mb, model, thermal=True, g=45):
    """continuation from (PZT4, CoFe2O4) to (Lv, Sv); returns c, info, final mode, min step MAC"""
    t, c, m, dt, macmin = 0.0, cb, mb, 1.0/NSTEP, 1.0
    while t < 1 - 1e-12:
        tn = min(1.0, t + dt)
        cn, inf = solve(blend(PZT4, Lv, tn), blend(CoFe2O4, Sv, tn), h, c/CL, model, thermal, g)
        ok = S2.accept(inf)
        mn = S2.Mode(inf["system"]) if ok else None
        mc = S2.mac(m, mn) if ok else 0.0
        if ok and mc >= 0.9:
            t, c, m, macmin = tn, cn, mn, min(macmin, mc)
        elif dt > 1/512:
            dt /= 2; continue
        else:
            raise RuntimeError(f"continuation failed at t={t}")
    return c, inf, m, macmin

def solve(L, S, h, c0, model, thermal=True, g=45):
    tL, tS = media_v(g, L, S, thermal)
    c, info = S2.solve_c(c0*CL + 0j, 2*np.pi/h, h, tL, tS, model)
    return c, info

P(__doc__.split("\n\n")[0]); P("")
P("C0. gamma = 0 (Liu limit), heat off, h = 1 um, k~ = 1: does the PZT-4 in-plane stiffness set matter?")
for c0 in (1.1, 1.0):
    cb, ib = solve(PZT4, CoFe2O4, 1e-6, c0, FOURIER, False, 0); mb = S2.Mode(ib["system"])
    c, inf, m, ms = follow(variant(PZT4, **N91), CoFe2O4, 1e-6, cb, mb, FOURIER, False, 0)
    P(f"  branch at c/cL {cb.real/CL:.10f} (SH kinetic-energy fraction {mb.sh_fraction():.3f}): with [N91] set "
      f"{c.real/CL:.10f}, rel. change {abs(c-cb)/abs(cb):.1e}, MAC to base {S2.mac(mb, m):.4f}")
P("  -> the SH (Liu) branch at gamma = 0 does not depend on c11, c12, c13, c33, c66; only the in-plane branches do.")
P("")
for h in (1e-6, 1e-8):
    P(f"h = {h:.0e} m")
    for c0 in SEEDS:
        cb, ib = solve(PZT4, CoFe2O4, h, c0, LS); mb = S2.Mode(ib["system"])
        cb0, ib0 = solve(PZT4, CoFe2O4, h, c0, FOURIER, thermal=False)
        P(f"  root {c0:.4f}: base c/cL = {cb.real/CL:.10f}, Im c/Re c = {cb.imag/cb.real:+.3e}, accepted {S2.accept(ib)}, "
          f"SH kinetic-energy fraction {mb.sh_fraction():.3f}")
        P(f"    {'variant':30s} {'dRe c / c':>11s} {'Im c / Re c':>12s} {'d(Im c/Re c)':>13s} {'MAC/base':>8s} {'minstep':>7s} {'heat-off dc/c':>14s}")
        mb0 = S2.Mode(ib0["system"])
        for name, dl, ds in VARS[1:]:
            L, S = variant(PZT4, **dl), variant(CoFe2O4, **ds)
            c, inf, m, mstep = follow(L, S, h, cb, mb, LS)
            c0f, i0f, _, _ = follow(L, S, h, cb0, mb0, FOURIER, thermal=False)
            d0 = (c0f.real - cb0.real)/cb0.real
            P(f"    {name:30s} {(c.real-cb.real)/cb.real:+11.3e} {c.imag/c.real:+12.3e} {c.imag/c.real-cb.imag/cb.real:+13.3e} "
              f"{S2.mac(mb, m):7.4f} {mstep:7.4f} {d0:+14.3e}")
    P("")
save2("sensitivity.txt", lines)
