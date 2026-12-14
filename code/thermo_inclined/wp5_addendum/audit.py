"""Numerical audit of the complex-symmetric thermal formulation (6-field SAFE of wp5/safe6.py).  -> out/audit.txt
1. transpose symmetry of the matrices;  2. biorthogonality J(m, n) = W_m^T F_n - F_m^T W_n;
3. physical flux P = (Om/2) Im(W^H F) (all 6 fields: mechanical + electric + magnetic + heat flux x theta / T0),
   balance 2 Im k P = dissipation int K |grad theta|^2 / (2 T0)  (Fourier);  4. flux cross term between modes."""
import inspect
import scipy.linalg as sla
from static import *                       # common5, thermal
import safe6
from thermal import law, k_exact
src = inspect.getsource(safe6.thermal_modes)
exec(src[:src.index("    # lambda^2 K11")].replace("def thermal_modes", "def matrices") + "    return K11, K12, K21, K22, M\n", safe6.__dict__)
lines = []
def P(t): print(t, flush=True); lines.append(t)

def eigvec(K11, B, K0, kg):
    n = len(K11); I = np.eye(n); Z = np.zeros((n, n))
    A1 = np.block([[Z, I], [K0, -B]]); B1 = np.block([[I, Z], [Z, K11]])
    sig = 1j*kg*(1+1e-7); lu = sla.lu_factor(A1 - sig*B1); v = np.random.default_rng(1).standard_normal(2*n) + 0j
    for it in range(12):
        y = sla.lu_solve(lu, B1 @ v); mu = np.vdot(v, y)/np.vdot(v, v); v = y/np.linalg.norm(y)
    lam = sig + 1/mu
    return lam, v[:n]/np.linalg.norm(v[:n])

ref = Problem("x12", SCAN); Om = ref.Om
idx = [q for q in ref.fp]; lab = [ref.lab[q] for q in idx]
kg = [ref.md.k[idx[lab.index(m)]].real for m in ("b1", "b2")]
tL, tS = media("A", thermal=True)
for h in (1e-6, 1e-7):
    om = Om*CL/h; model = law("Fourier", om)
    K11, K12, K21, K22, M = safe6.matrices(Om, 0.0, tL, tS, model, None, h=h)
    B = K12 - K21; K0 = K22 - Om**2*M
    rel = lambda A, C: np.abs(A-C).max()/np.abs(A).max()
    P(f"h = {h:.0e} m, Fourier, set A, x12 frequency, d = 0")
    P(f"  symmetry: |K11-K11^T| {rel(K11, K11.T):.1e}, |K12-K21^T| {rel(K12, K21.T):.1e}, |K0-K0^T| {rel(K0, K0.T):.1e}")
    modes = []
    for name, k0 in zip(("inc b1", "partner b2"), kg):
        kc, _ = k_exact(Om, 0.0, k0, tL, tS, model, h=h)
        for sgn in (1, -1):
            lam, w = eigvec(K11, B, K0, sgn*kc)
            modes.append((f"{'+' if sgn > 0 else '-'}{name}", lam, w, lam*(K11 @ w) + K12 @ w))
    J = lambda a, b: a[2] @ b[3] - a[3] @ b[2]
    fw = [modes[0], modes[2]]; bw = [modes[1], modes[3]]
    scale = lambda a, b: np.sqrt(abs(J(fw[a], bw[a])*J(fw[b], bw[b])))
    P(f"  biorthogonality, unconjugated: |J(+1,+2)| {abs(J(fw[0], fw[1]))/scale(0, 1):.1e}, |J(+1,-2)| {abs(J(fw[0], bw[1]))/scale(0, 1):.1e} (relative)")
    theta = np.arange(len(K11)) % 6 == 5
    flux = []
    for name, lam, w, f in fw:
        k = -1j*lam
        Pm = 0.5*Om*np.imag(np.vdot(w, f))
        Pm_em = 0.5*Om*np.imag(np.vdot(w[~theta], f[~theta]))
        wt = w*theta
        Zg = np.vdot(wt, (abs(lam)**2*K11 + np.conj(lam)*K12 + lam*K21 + K22) @ wt)   # capacity part is real
        Dm = -0.5*Om*np.imag(Zg)
        flux.append((Pm, f))
        P(f"  {name}: k h = {k.real:.8f} + {k.imag:.3e} i; P {Pm:+.4e} (of which heat part {(Pm-Pm_em)/Pm:+.1e}); 2 Im k P = {2*k.imag*Pm:+.4e}, "
          f"dissipation {Dm:+.4e}, mismatch {abs(2*k.imag*Pm-Dm)/abs(Dm):.1e}")
    for a in range(2):
        m, b = fw[a], bw[a]
        ratio = J(b, m)/(4j*flux[a][0]/Om)
        P(f"  {m[0]}: reciprocity norm J(-m, m) / (4 i P / Om): magnitude {abs(ratio):.8f}, phase {np.angle(ratio):+.3f} rad (depends on the eigenvector phase)")
    (n1_, l1, w1, f1), (n2_, l2, w2, f2) = fw
    Pc = 0.25*Om*(np.vdot(w1, f2) - np.vdot(f1, w2))/1j
    P(f"  conjugated cross flux between the two modes |P_12| / sqrt(P_1 P_2) = {abs(Pc)/np.sqrt(flux[0][0]*flux[1][0]):.2e}")
K11, K12, K21, K22, M = safe6.matrices(Om, 0.0, *media("A"), dict(law="fourier"), None)
P("heat off (same code, beta = p = m = 0) for reference:")
m = [eigvec(K11, K12-K21, K22-Om**2*M, k) for k in kg]
f = [l*(K11 @ w) + K12 @ w for l, w in m]
pw = [0.5*Om*np.imag(np.vdot(m[a][1], f[a])) for a in range(2)]
pc = 0.25*Om*(np.vdot(m[0][1], f[1]) - np.vdot(f[0], m[1][1]))/1j
P(f"  |P_12| / sqrt(P_1 P_2) = {abs(pc)/np.sqrt(pw[0]*pw[1]):.2e}")
open(os.path.join(ADIR, "out", "audit.txt"), "w").write("\n".join(lines)+"\n")
