"""WP1 independent checks of the flat-interface solver (solver_v2):
 A. tensor rotation: invariants and the symmetries gamma -> -gamma and gamma -> 180 - gamma;
 B. gamma = 90 deg: SH decouples exactly -> closed-form orthotropic Love equation (heat on and off);
 C. independent Chebyshev collocation solver (collocation.py) vs partial waves, gamma 0/15/30/45;
 D. field residuals: reconstructed fields put back into the PDEs and boundary conditions with
    finite differences and the constitutive law coded separately (heat ON, LS, gamma 45, dT 100 K).
Writes out/check_independent.txt."""
from common import *
from scipy.optimize import brentq
from collocation import Collocation
from solver import heat_factors, T0
lines = []
P = lambda s: (lines.append(s), print(s, flush=True))

# ---------------- A
def kelvin(C):
    idx = [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]; w = [1,1,1,np.sqrt(2),np.sqrt(2),np.sqrt(2)]
    return np.array([[C[i][j][k][l]*w[I]*w[J] for J,(k,l) in enumerate(idx)] for I,(i,j) in enumerate(idx)])
def kelvin3(e):
    idx = [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]; w = [1,1,1,np.sqrt(2),np.sqrt(2),np.sqrt(2)]
    return np.array([[e[a,i,j]*w[J] for J,(i,j) in enumerate(idx)] for a in range(3)])
P("A. Rotation invariants (max relative change vs gamma = 0)")
for m in (PZT4, CoFe2O4):
    t0 = tensors(m, 0.0, True)
    for g in (15, 30, 45, 90, 137):
        t = tensors(m, np.radians(g), True)
        d = [np.max(abs(np.linalg.eigvalsh(kelvin(t["C"])) - np.linalg.eigvalsh(kelvin(t0["C"])))) / np.max(abs(np.linalg.eigvalsh(kelvin(t0["C"])))),
             np.max(abs(np.linalg.svd(kelvin3(t["e"]), compute_uv=False) - np.linalg.svd(kelvin3(t0["e"]), compute_uv=False))) / (1e-300 + np.max(abs(kelvin3(t0["e"])))),
             np.max(abs(np.linalg.svd(kelvin3(t["h"]), compute_uv=False) - np.linalg.svd(kelvin3(t0["h"]), compute_uv=False))) / (1e-300 + np.max(abs(kelvin3(t0["h"])))),
             max(np.max(abs(np.linalg.eigvalsh(t[q]) - np.linalg.eigvalsh(t0[q]))) / np.max(abs(t0[q])) for q in ("eps","mu","beta","K")),
             np.max(abs(t["C"] - t["C"].transpose(1,0,2,3))) + np.max(abs(t["C"] - t["C"].transpose(2,3,0,1)))]
        P(f"  {m['name']:8s} gamma={g:3d}: C {d[0]:.1e}  e {d[1]:.1e}  h {d[2]:.1e}  eps/mu/beta/K {d[3]:.1e}  C symmetry {d[4]:.1e} Pa")
P("A2. Spectrum symmetry gamma, -gamma, 180-gamma (heat ON, Fourier, h = 1 um): |dc|/c")
for g in (30, 45):
    for kt, c0 in ((0.5, None), (1.0, None)):
        k = 2*np.pi*kt/H
        col = Collocation(*media(g), H, 30, 60)
        roots = [c for c, _, _ in col.modes(k, 1.149*CL)]
        for c0 in roots:
            ref = None; out = []
            for gg in (g, -g, 180 - g):
                c, info = S2.solve_c(c0 + 0j, k, H, *media(gg, True), FOURIER)
                if ref is None: ref = c
                out.append(abs(c - ref) / abs(ref))
            P(f"  gamma={g} k~={kt} c/cL={ref.real/CL:.10f}: -gamma {out[1]:.1e}, 180-gamma {out[2]:.1e}")

# ---------------- B
P("B. gamma = 90 deg: SH part vs closed form tan(k h qL) = c44S sS / (c44L qL)")
tL, tS = media(90)
c66L, c44L, rL = PZT4["c66"], PZT4["c44"], PZT4["rho"]; c66S, c44S, rS = CoFe2O4["c66"], CoFe2O4["c44"], CoFe2O4["rho"]
P(f"  rotated moduli: C1313 layer {tL['C'][0,2,0,2]/1e9:.4f} GPa (c66 {c66L/1e9}), C2323 layer {tL['C'][1,2,1,2]/1e9:.4f} (c44 {c44L/1e9})")
def love90(c, kh):
    X = c*c
    qL = np.sqrt((rL*X - c66L)/c44L); sS = np.sqrt((c66S - rS*X)/c44S)
    return np.tan(kh*qL) - c44S*sS/(c44L*qL)
climS = c_limit(tS)
for kt in (0.5, 1.0, 2.0, 3.0):
    kh = 2*np.pi*kt
    cs = np.linspace(np.sqrt(c66L/rL)*1.000001, min(np.sqrt(c66S/rS), climS)*0.999999, 20000)
    v = np.array([love90(c, kh) for c in cs])
    for j in np.where((np.sign(v[:-1]) != np.sign(v[1:])) & (abs(v[:-1]) < 50) & (abs(v[1:]) < 50))[0]:
        cex = brentq(love90, cs[j], cs[j+1], xtol=1e-14, rtol=1e-15, args=(kh,))
        for th in (False, True):
            c, info = S2.solve_c(cex + 0j, kh/H, H, *media(90, th), dict(law="LS", tau0=1e-12))
            m = S2.Mode(info["system"])
            P(f"  k~={kt} heat {'on ' if th else 'off'}: exact {cex/CL:.12f}  solver {c.real/CL:.12f}  rel {abs(c-cex)/cex:.1e}  Im c/c {c.imag/c.real:+.1e}  SH frac {m.sh_fraction():.12f}  conv {info['converged']} smin {info['smin']:.0e}")

# ---------------- C
P("C. Collocation (independent) vs partial waves, heat off, h = 1 um, all trapped modes")
worst = 0; worst_sh = 0
for g in (0, 15, 30, 45):
    tL, tS = media(g); clim = c_limit(tS)
    for kt in (0.25, 0.5, 1.0, 1.5):
        k = 2*np.pi*kt/H
        m1 = Collocation(tL, tS, H, 30, 70).modes(k, clim*0.998)
        m2 = Collocation(tL, tS, H, 40, 100).modes(k, clim*0.998)
        row = []
        for (c1, sh1, _), (c2, sh2, _) in zip(m1, m2):
            c, info = S2.solve_c(c2 + 0j, k, H, tL, tS, FOURIER)
            sh = S2.Mode(info["system"]).sh_fraction()
            d = abs(c.real - c2)/c2; worst = max(worst, d); worst_sh = max(worst_sh, abs(sh - sh2))
            row.append(f"{c2/CL:.9f}(d {d:.0e}, conv-colloc {abs(c1-c2)/c2:.0e}, SH {sh2:.3f}/{sh:.3f})")
        P(f"  gamma={g:2d} k~={kt}: {len(m2)} modes: " + "; ".join(row))
P(f"  worst |c_colloc - c_partialwave|/c = {worst:.1e}; worst SH-fraction difference = {worst_sh:.1e}")

# ---------------- D
P("D. Field residuals of a reconstructed mode (heat ON, LS tau0 = 1 ps, gamma 45, dT 100 K, k~ = 1)")
tL, tS = media(45, True, 100.0); model = dict(law="LS", tau0=1e-12)
k = 2*np.pi/H
for c0 in (0.9426930341, 0.9881502491):
    c, info = S2.solve_c(c0*CL + 0j, k, H, tL, tS, model)
    S = info["system"]; md = S2.Mode(S); om = k*c; F, G = heat_factors(model, om)
    def flux(t, x2, side):
        d = 1e-4*H; xs = np.array([x2 - d, x2, x2 + d]) if side == 0 else (np.array([x2, x2 + d, x2 + 2*d]) if side > 0 else np.array([x2 - 2*d, x2 - d, x2]))
        f = md.fields(xs)
        if side == 0: f0, fp = f[:, 1], (f[:, 2] - f[:, 0])/(2*d)
        elif side > 0: f0, fp = f[:, 0], (-3*f[:, 0] + 4*f[:, 1] - f[:, 2])/(2*d)
        else: f0, fp = f[:, 2], (3*f[:, 2] - 4*f[:, 1] + f[:, 0])/(2*d)
        g = lambda j: (1j*k*f0[j], fp[j])          # (d/dx1, d/dx2) of field j
        u = range(3); th = k*f0[5]
        T = np.zeros(3, complex); terms = 0.0
        for i in range(3):
            for kk in u:
                for l in range(2):
                    v = t["C"][i, 1, kk, l]*g(kk)[l]; T[i] += v; terms = max(terms, abs(v))
            for a in range(2):
                T[i] += t["e"][a, i, 1]*g(3)[a] + t["h"][a, i, 1]*g(4)[a]
            T[i] -= t["beta"][i, 1]*th
        D2 = sum(t["e"][1, kk, l]*g(kk)[l] for kk in u for l in range(2)) - sum(t["eps"][1, a]*g(3)[a] for a in range(2)) + t["p"][1]*th
        B2 = sum(t["h"][1, kk, l]*g(kk)[l] for kk in u for l in range(2)) - sum(t["mu"][1, a]*g(4)[a] for a in range(2)) + t["m"][1]*th
        q2 = -(F/G)*sum(t["K"][1, a]*k*(g(5)[a]) for a in range(2))
        return f0, T, D2, B2, q2, terms
    # boundary
    fs, Ts, D2s, B2s, q2s, sc = flux(tL, -H, +1)
    fa, Ta, D2a, B2a, q2a, _ = flux(tL, 0.0, -1)
    fb, Tb, D2b, B2b, q2b, _ = flux(tS, 0.0, +1)
    _, _, D2ref, _, _, _ = flux(tL, -H/2, 0)
    P(f"  c/cL = {c.real/CL:.10f}{c.imag/CL:+.1e}i  surface |T|/scale {np.max(abs(Ts))/sc:.1e}  "
      f"interface: field jump {np.max(abs(fa - fb))/np.max(abs(fa)):.1e}, traction jump {np.max(abs(Ta - Tb))/sc:.1e}, "
      f"D2 jump {abs(D2a - D2b)/(abs(D2a)+abs(D2b)):.1e}, B2 jump {abs(B2a-B2b)/(abs(B2a)+abs(B2b)+1e-300):.1e}, q2 jump {abs(q2a-q2b)/(abs(q2a)+abs(q2b)):.1e}; surface D2/|D2 mid| {abs(D2s)/abs(D2ref):.1e}")
    # PDE residual at interior points: sigma_ij,j + s0 u_i,11 + rho omega^2 u_i, by finite differences
    for t, x in ((tL, -0.37*H), (tS, 0.21*H)):
        d = 1e-4*H; xs = x + d*np.arange(-2, 3)
        f = md.fields(xs)
        fx = (f[:, 3] - f[:, 1])/(2*d); fxx = (f[:, 3] - 2*f[:, 2] + f[:, 1])/d**2
        f0 = f[:, 2]; ik = 1j*k
        res = np.zeros(3, complex); scale = 0.0
        for i in range(3):
            for kk in range(3):
                v = t["C"][i,0,kk,0]*ik*ik*f0[kk] + (t["C"][i,0,kk,1] + t["C"][i,1,kk,0])*ik*fx[kk] + t["C"][i,1,kk,1]*fxx[kk]
                res[i] += v; scale = max(scale, abs(v))
            for j, ten in ((3, t["e"]), (4, t["h"])):
                res[i] += ten[0,i,0]*ik*ik*f0[j] + (ten[0,i,1] + ten[1,i,0])*ik*fx[j] + ten[1,i,1]*fxx[j]
            res[i] -= k*(t["beta"][i,0]*ik*f0[5] + t["beta"][i,1]*fx[5])
            res[i] += -t.get("s0", 0.0)*k*k*f0[i] + t["rho"]*om*om*f0[i]
        P(f"    PDE residual {'layer' if t is tL else 'substrate'} x2/h={x/H:+.2f}: max|res|/max|term| = {np.max(abs(res))/scale:.1e}")
save("check_independent.txt", lines)
