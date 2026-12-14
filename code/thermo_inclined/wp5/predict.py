"""WP5 tasks 2-6: thermal shifts of conversion maxima, nodes and phases.  CASE -> out/predict_CASE.*
Two separate effects (cross terms neglected):
 (P) static initial stress from a uniform dT (thin layer on a stress-free substrate, uniform in the dip too):
     P1  only k_n(d) shifted (exact partial-wave solver),  C(d) unchanged            [perturbative]
     P2  coupled-mode model rebuilt with the prestressed operator (k and C)           [same model, no linearisation]
     R   2-D solver with the prestressed layer operator                               [reference for P; no heat conduction]
 (H) dynamic heat conduction at T0 = 293 K, dT = 0: complex k_n(d) only, C from heat off.  No 2-D reference.
Widths are s/lambda0 of the heat-off incident mode; heat on and off are compared at the same physical width."""
import sys, csv
from common5 import *
from thermal import *
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
case = sys.argv[1]; H0 = 0.3
P = Log(f"predict_{case}.txt", f"thermal perturbation, case {case}, H0 {H0}; thermal constants ASSUMED; h = 1 um unless stated")
pb = Problem(case, SCAN); L = Local(pb, H0); M = len(L.modes)
i, j = L.modes.index(INC[case]), L.modes.index(PARTNER[case]); kf0 = L.kf
dg = np.linspace(0, H0, 9)

exec(open(os.path.join(W5, "operators.py")).read())

def dk_curve(off_media, on_media, model, h=1e-6):
    """complex shift of k h (reference thickness h) for every mode at every depth; MAC to the heat-off mode."""
    out = np.zeros((len(dg), M), complex); minmac = 1.0
    for a, d in enumerate(dg):
        for n in range(M):
            guess = kf0(d)[n]
            k0, inf0 = k_exact(pb.Om, d, guess, *off_media, dict(law="fourier"), h=h)
            k1, inf1 = k_exact(pb.Om, d, k0.real, *on_media, model, h=h)
            minmac = min(minmac, S2.mac(S2.Mode(inf0["system"]), S2.Mode(inf1["system"])))
            out[a, n] = k1 - k0
    return out, minmac

def reduced(sl, spline=None):
    """phases always relative to the flat guide IN THE SAME thermal state (flat-guide shift k(0) s removed)."""
    L.kf = kf0 if spline is None else (lambda d: kf0(d) + spline(d))
    try: o = L.solve(sl)
    finally: L.kf = kf0
    t = o["t"]
    if spline is not None:
        d0 = spline(0.0).real; sh = sl/pb.kt_ref
        t = t*np.exp(-1j*(d0[:, None]+d0[None, :])*sh/2)
    return t
def full2d(sl): return solve(pb, H0, sl)["t"]

# observables of the heat-off 2-D solution: first maximum, first minimum, second maximum, mid-slope
from common4 import summary
y = summary(case, H0)[0][PARTNER[case]]; x, v = y.index.values, y.values
ext = []; want = 1
for q in range(1, len(v)-1):
    if (v[q]-v[q-1])*want >= 0 and (v[q]-v[q+1])*want > 0: ext.append(float(x[q])); want = -want
    if len(ext) == 3: break
names = ["max1", "min1", "max2"]
def locate(fun, sl, sign):
    r = minimize_scalar(lambda s: -sign*abs(fun(s)[i, j])**2, bounds=(sl-1.0, sl+1.0), method="bounded", options=dict(xatol=1e-5))
    return r.x, abs(fun(r.x)[i, j])**2

mid = 0.5*(ext[0]+ext[1])
P(f"modes {L.modes}, incident {INC[case]}, partner {PARTNER[case]}; heat-off extrema (scan) {dict(zip(names, ext))}, mid-slope {mid}")
base = {}
for nm, sl, sg in zip(names, ext, (1, -1, 1)):
    base[nm] = (locate(reduced, sl, sg), locate(full2d, sl, sg))
    (sr, vr), (sf, vf) = base[nm]
    P(f"heat off {nm}: reduced s/l {sr:.4f} T {vr:.6f} | 2-D s/l {sf:.4f} T {vf:.6f} | model error: position {sr-sf:+.4f}, value {vr-vf:+.1e}")
tr, tf = reduced(mid), full2d(mid)
P(f"heat off mid-slope s/l {mid}: partner reduced {abs(tr[i,j])**2:.6f}, 2-D {abs(tf[i,j])**2:.6f}; model error {abs(tr[i,j])**2-abs(tf[i,j])**2:+.1e}")
rows = []

def report(tag, fun, fun0, t0mid, which):
    line = f"  {tag:34s}"
    for nm, sl, sg in zip(names, ext, (1, -1, 1)):
        (s0, v0) = base[nm][which]
        s1, v1 = locate(fun, s0, sg)
        line += f" | {nm}: ds/s {(s1-s0)/s0:+.3e}, dT {v1-v0:+.2e}"
        rows.append([case, tag, nm, s0, v0, s1-s0, v1-v0])
    t = fun(mid); dTm = abs(t[i,j])**2 - abs(t0mid[i,j])**2
    ph = [np.angle(t[i, q]/t0mid[i, q]) for q in (i, j)]
    line += f" | mid: dT {dTm:+.2e}, phase same {ph[0]:+.2e}, partner {ph[1]:+.2e} rad"
    rows.append([case, tag, "mid", mid, abs(t0mid[i,j])**2, "", dTm, ph[0], ph[1]])
    P(line)

def rebuilt(dQ0, dQ1, tag, dK):
    """P2 and R for a real symmetric operator change."""
    with modified(dQ0, dQ1):
        pbs = Problem(cfg=SCAN, Om=pb.Om, kt_ref=pb.kt_ref, b_inc=pb.b_inc)
        assert len(pbs.fp) == M
        pbs.lab = {a: pb.lab[b] for a, b in zip(pbs.fp, pb.fp)}       # same order in k as the heat-off modes
        L2 = Local(pbs, H0)
        diff = (L2.kf(dg) - kf0(dg))
        P(f"   check: shift of k of this operator vs partial-wave, max relative difference {np.abs(diff - dK.real).max()/np.abs(dK).max():.1e}; "
          f"max change of |C| {np.abs(L2.C - L.C).max():.2e} (max |C| {np.abs(L.C).max():.2f})")
        report(f"P2 rebuilt model, {tag}", lambda s: L2.solve(s)["t"], reduced, tr, 0)
        report(f"R  2-D solver, {tag}", lambda s: solve(pbs, H0, s)["t"], full2d, tf, 1)

P("(P) static initial stress, uniform dT")
off = media("A")
for dT in (100.0, -100.0, 10.0):
    on = media("A", dT=dT); s0 = on[0]["s0"]
    dK, mac = dk_curve(off, on, dict(law="fourier")); sp = CubicSpline(dg, dK)
    rel = (dK[:, j]-dK[:, i]).real / (kf0(dg)[:, j]-kf0(dg)[:, i]).real
    P(f" dT {dT:+.0f} K: s0 {s0/1e6:+.2f} MPa; dk/k of incident at d=0: {(dK[0,i]/kf0(0)[i]).real:+.3e}; "
      f"relative change of modal separation over the dip {rel.min():+.3e} .. {rel.max():+.3e}; min MAC {mac:.6f}")
    report(f"P1 k only, dT {dT:+.0f}", lambda s: reduced(s, sp), reduced, tr, 0)
    rebuilt(dQ_prestress(s0), 0, f"dT {dT:+.0f}", dK)

def heat(setn, h, name, **kw):
    om = pb.Om*CL/h; model = law(name, om, **kw)
    on = media(setn, thermal=True); offm = media(setn)
    dK, mac = dk_curve(offm, on, model, h=h); sp = CubicSpline(dg, dK)
    k = kf0(dg)
    rel = (dK[:, j]-dK[:, i]).real / (k[:, j]-k[:, i]).real
    tag = f"{setn} h={h:.0e} {name}" + (f" wt={kw['wt']}" if 'wt' in kw else "") + (f" r={kw['r']}" if 'r' in kw else "")
    P(f" {tag}: incident d=0 dk/k {(dK[0,i]/k[0,i]).real:+.3e} {(dK[0,i]/k[0,i]).imag:+.3e}i; partner {(dK[0,j]/k[0,j]).real:+.3e} "
      f"{(dK[0,j]/k[0,j]).imag:+.3e}i; rel. change of separation {rel.min():+.2e}..{rel.max():+.2e}; min MAC {mac:.6f}")
    assert (dK.imag > -1e-12).all(), "negative attenuation"
    report(tag, lambda s: reduced(s, sp), reduced, tr, 0)
P("(H-ad) isentropic limit of heat conduction: moduli C + T0 c c^T/(rho C) in both media (real part only, "
  "no conduction, so no boundary layers and no attenuation).  Compared with the exact Fourier shift of k.")
for setn in ("A", "B"):
    tL, tS = media(setn, thermal=True)
    dK, mac = dk_curve(media(setn), (tL, tS), dict(law="fourier"))
    P(f" set {setn}:")
    rebuilt(dQ_isentropic(tL), dQ_isentropic(tS), f"isentropic {setn}", dK)

P("(H) heat conduction, dT = 0 (complex k only)")
for setn in ("A", "B"):
    heat(setn, 1e-6, "Fourier")
    for wt in (0.1, 1.0): heat(setn, 1e-6, "LS", wt=wt)
    heat(setn, 1e-6, "DPL", wt=1.0)
    for r in (0.0, 0.5, 0.9): heat(setn, 1e-6, "MGT", wt=1.0, r=r)
    heat(setn, 1e-7, "Fourier"); heat(setn, 1e-7, "LS", wt=1.0); heat(setn, 1e-7, "MGT", wt=1.0, r=0.9)
with open(os.path.join(OUT5, f"predict_{case}.csv"), "w") as fh:
    w = csv.writer(fh); w.writerow("case variant observable s_over_lambda0 T_off ds dT phase_same phase_partner".split()); w.writerows(rows)
