"""WP2 part B: admissibility and limits of the four heat-conduction laws, and an independent bulk
benchmark of the thermoelastic coupling.  Writes out/check_heat_laws.txt.

Heat law in the code (solver.py heat_factors), fields ~ exp(-i omega t):
   F K theta_,ii = G (-i omega) [rho C theta + T0 (beta_ij u_i,j - p_i phi_,i - m_i psi_,i)]
   Fourier F = 1, G = 1;  LS F = 1, G = 1 - i w tau0;  DPL F = 1 - i w tauT, G = 1 - i w tauq;
   MGT F = 1 + i (K*/K)/w, G = 1 - i w tau        (code parameter kstar_ratio = K*/K, unit 1/s).
Effective (complex) conductivity K_eff = K F / G.  Time-averaged dissipation of a harmonic temperature
field is proportional to Re K_eff |grad theta|^2 / T0, so passivity needs Re K_eff >= 0 for all real w:
   LS:  Re K_eff = K / (1 + w^2 tau0^2) > 0
   DPL: Re K_eff = K (1 + w^2 tauT tauq) / (1 + w^2 tauq^2) > 0 for tauT, tauq >= 0
   MGT: Re K_eff = (K - tau K*) / (1 + w^2 tau^2)  ->  needs K - tau K* >= 0, i.e. kstar_ratio * tau <= 1.
The last condition is the same as the known MGT stability condition (K - tau K* > 0 in the review's notation)."""
from common2 import *
from solver import heat_factors, field_matrix, T0
import scipy.linalg as sla
lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
TAU = 1e-12
LAWS = {"Fourier": dict(law="fourier"), "LS": dict(law="LS", tau0=TAU),
        "DPL(tq=1ps,tT=0.5ps)": dict(law="DPL", tauq=TAU, tauT=0.5*TAU),
        "MGT(K*tau/K=0.1)": dict(law="MGT", tau=TAU, kstar_ratio=0.1/TAU)}

# ---------------------------------------------------------------- B1 passivity
P("B1. Passivity: min over w of Re(K_eff)/K, w = 1e3 ... 1e16 rad/s (300 points, log spaced)")
ws = np.logspace(3, 16, 300)
cases = dict(LAWS)
for r in (0.0, 0.5, 0.99, 1.0, 1.01, 2.0):
    cases[f"MGT(K*tau/K={r})"] = dict(law="MGT", tau=TAU, kstar_ratio=r/TAU)
cases["DPL(tq=1ps,tT=2ps)"] = dict(law="DPL", tauq=TAU, tauT=2*TAU)
for name, m in cases.items():
    v = np.array([(lambda FG: (FG[0]/FG[1]).real)(heat_factors(m, w)) for w in ws])
    P(f"  {name:22s}: min Re K_eff/K = {v.min():+.3e}  -> {'passive' if v.min() >= -1e-15 else 'NOT passive'}")

# ---------------------------------------------------------------- B2 bulk modes
P("\nB2. Bulk plane waves along x1 in each medium (all 6 fields coupled, full rotated tensors), real k, complex w.")
P("    det M(w) = 0 is turned into a cubic matrix polynomial (row 5 multiplied by w, or w^2 for MGT) and solved")
P("    by QZ on its companion pencil; a root is kept only if the scaled smallest singular value of M(w) < 1e-6. Stable: every finite root has Im w <= 0 (fields ~ exp(-i w t)).")
def snorm_smin(M, Dr, Dc):
    """smallest/largest singular value of Dr M Dc, with FIXED scalings taken from M at a reference
    frequency (scaling at the root itself would blow up a row that vanishes there)"""
    sv = np.linalg.svd(Dr[:, None]*M*Dc[None, :], compute_uv=False); return sv[-1]/sv[0]
RES_TOL = 1e-6
def bulk_roots(t, k, model, cref=3000.0):
    mgt = model.get("law") == "MGT"
    def Mw(w):
        F, G = heat_factors(model, w)
        M = field_matrix(t, 0.0, w/k, k, F, G)
        M[5] *= (w**2 if mgt else w)
        return M
    W = cref*k                                            # frequency scale c k
    xs = np.exp(2j*np.pi*np.arange(8)/8)                  # cubic in x = w/W: exact fit from 8 samples
    V = np.vander(xs, 4, increasing=True)
    Ms = np.array([Mw(W*x) for x in xs])
    coef = np.linalg.lstsq(V, Ms.reshape(8, -1), rcond=None)[0].reshape(4, 6, 6)
    fit_err = max(np.abs(sum(coef[j]*x**j for j in range(4)) - Mw(W*x)).max()/np.abs(Mw(W*x)).max() for x in (0.37+0.21j, -1.3+0.4j))
    A0, A1, A2, A3 = coef
    D = np.diag(1/np.maximum(np.abs(np.concatenate([A0,A1,A2,A3],axis=1)).max(axis=1), 1e-300))   # row balancing
    A0, A1, A2, A3 = D@A0, D@A1, D@A2, D@A3
    n = 6; Z = np.zeros((n, n)); I = np.eye(n)
    if np.abs(A3).max() < 1e-12*np.abs(A2).max():         # Fourier: the polynomial is only quadratic; a cubic
        L = np.block([[Z, I], [-A0, -A1]])                # pencil would turn its infinite roots into huge
        R = np.block([[I, Z], [Z, A2]])                   # spurious finite ones
    else:
        L = np.block([[Z, I, Z], [Z, Z, I], [-A0, -A1, -A2]])
        R = np.block([[I, Z, Z], [Z, I, Z], [Z, Z, A3]])
    ev = sla.eig(L, R, right=False)
    ev = ev[np.isfinite(ev) & (np.abs(ev) < 1e8)] * W
    ev = ev[np.abs(ev) > 1e-9*W]                          # the row scaling adds roots at w = 0
    Mref = sum(np.abs(Mw(W*x)) for x in xs)
    Dr = 1/np.maximum(Mref.max(axis=1), 1e-300); Dc = 1/np.maximum((Dr[:, None]*Mref).max(axis=0), 1e-300)
    res = np.array([snorm_smin(Mw(w), Dr, Dc) for w in ev])
    keep = res < RES_TOL                                  # discard spurious pencil roots (e.g. A3 = 0 for Fourier)
    return ev[keep], res[keep], fit_err, int((~keep).sum())
for mname, L_, S_ in (("PZT-4", PZT4, None), ("CoFe2O4", None, CoFe2O4)):
    for g in (0, 45):
        tL, tS = media_v(g)
        t = tL if mname == "PZT-4" else tS
        for name, m in cases.items():
            worst, nr, rmax, fe, nsp = -np.inf, [], 0.0, 0.0, 0
            for lam in (1e-3, 1e-6, 1e-8, 1e-9):
                k = 2*np.pi/lam
                ev, res, ferr, ns = bulk_roots(t, k, m)
                nr.append(len(ev)); rmax = max(rmax, res.max() if len(res) else 0); fe = max(fe, ferr); nsp += ns
                if len(ev): worst = max(worst, (ev.imag/np.abs(ev)).max())
            P(f"  {mname:7s} g{g:2d} {name:22s}: max Im w/|w| {worst:+.2e} ({'stable' if worst <= 1e-9 else 'UNSTABLE'}); roots per k {nr}; worst kept residual {rmax:.0e}; spurious dropped {nsp}; fit error {fe:.0e}")

# ---------------------------------------------------------------- B3 closed-form Fourier benchmark
P("\nB3. Independent check of the coupling sign and size: gamma 0, PZT-4, longitudinal wave along x1 (u1-theta only).")
P("    Classical Fourier thermoelasticity, low frequency (w << rho C c^2 / K):")
P("    c_ad^2 = (c11 + T0 beta^2/(rho C))/rho,  Im w = -T0 beta^2 K k^2 / (2 rho^3 C^2 c_ad^2)")
tL, _ = media_v(0); b = tL["beta"][0,0]; rho, Cv, K, c11 = tL["rho"], tL["Cv"], tL["K"][0,0], tL["C"][0,0,0,0]
cad = np.sqrt((c11 + T0*b**2/(rho*Cv))/rho); ciso = np.sqrt(c11/rho)
for lam in (1e-3, 1e-6, 1e-7):
    k = 2*np.pi/lam
    ev, res, _, _ = bulk_roots(tL, k, dict(law="fourier"))
    w = ev[np.argmin(np.abs(ev - cad*k))]
    imth = -T0*b**2*K*k**2/(2*rho**3*Cv**2*cad**2)
    P(f"  lambda {lam:.0e}: Re w/(k c_ad) - 1 = {w.real/(k*cad)-1:+.2e} (isothermal would be {ciso/cad-1:+.2e});  Im w code {w.imag:+.4e}, formula {imth:+.4e}, ratio {w.imag/imth:.6f}")

# ---------------------------------------------------------------- B4 limits on the layered guide
P("\nB4. Limits on the layered guide (gamma 45, k~ = 1, both branches, heat on, dT = 0):")
P("    DPL with tauT = tauq -> Fourier;  MGT with K* = 0 -> LS;  LS with tau0 -> 0 -> Fourier.")
tL, tS = media_v(45)
for c0 in (0.9426930341, 0.9881502491):
    for h in (1e-6, 1e-8):
        k = 2*np.pi/h
        sol = lambda m: S2.solve_c(c0*CL + 0j, k, h, tL, tS, m)
        cf, i1 = sol(dict(law="fourier")); cd, i2 = sol(dict(law="DPL", tauq=TAU, tauT=TAU))
        cl, i3 = sol(dict(law="LS", tau0=TAU)); cm, i4 = sol(dict(law="MGT", tau=TAU, kstar_ratio=0.0))
        c0l, i5 = sol(dict(law="LS", tau0=1e-30))
        ok = all(S2.accept(i) for i in (i1, i2, i3, i4, i5))
        P(f"  root {c0:.4f} h={h:.0e}: |DPL(tT=tq)-Fourier|/c {abs(cd-cf)/abs(cf):.1e}, |MGT(K*=0)-LS|/c {abs(cm-cl)/abs(cl):.1e}, "
          f"|LS(1e-30)-Fourier|/c {abs(c0l-cf)/abs(cf):.1e}  (reference: |LS-Fourier|/c {abs(cl-cf)/abs(cf):.1e}) all accepted {ok}")

# ---------------------------------------------------------------- B5 MGT K* dependence
P("\nB5. MGT on the layered guide vs the dimensionless K* tau / K (tau = 1 ps), gamma 45, k~ = 1, h from 1 mm to 100 nm.")
P("    Shown: spatial attenuation k_I/k at real omega, K*/(omega K) at that omega, and the MAC of the mode against the")
P("    K* = 0 (LS) mode of the same seed (branch identity).  '!' would mark a root not accepted.")
for c0 in (0.9426930341, 0.9881502491):
    for h in (1e-3, 1e-6, 1e-7):
        k = 2*np.pi/h; row = []; m0 = None
        for r in (0.0, 0.001, 0.01, 0.1, 0.5, 0.9):
            m = dict(law="MGT", tau=TAU, kstar_ratio=r/TAU)
            c, ic = S2.solve_c(c0*CL + 0j, k, h, tL, tS, m)
            om = (k*c).real
            kk, ik = S2.solve_k(k + 0j, om, h, tL, tS, m)
            md = S2.Mode(ic["system"]); m0 = md if m0 is None else m0
            row.append(f"{r:g}: {kk.imag/kk.real:.3e}{'' if S2.accept(ic) and S2.accept(ik) else '!'} (K*/wK {r/TAU/om:.1e}, MAC {S2.mac(m0, md):.4f})")
        P(f"  root {c0:.4f} h={h:.0e}: " + "; ".join(row))
save2("check_heat_laws.txt", lines)
