"""Independent 6-field (u1,u2,u3,phi,psi,theta) semi-analytical finite-element thermal modes.

Symmetric (unconjugated) bilinear form, so that the reciprocity normalisation J(u,v) = W_u^T F_v - F_u^T W_v
of the coupled-mode model carries over to complex wavenumbers:
  int d_a v.Q_ab d_b w  -  int (d_a v) c_a theta  -  int v_th c_a . d_a w  +  F/(i Om G T0) int K grad v_th . grad th
  -  int rho Cv/T0 v_th th  -  Om^2 int rho v_u . u  = 0,      c_a = (beta_ia, -p_a, -m_a),
plus the initial stress s0 as an addition to Q_11 of the displacement components.
Surface: natural conditions (traction, D2, B2, heat flux = 0).  Substrate: truncated at Ls with PML.
The mesh is graded towards the surface and the interface to resolve the thermal boundary layers."""
import scipy.linalg as sla
from common5 import *
from thermal import CL, L0
RHO0 = 7500.0; T0 = 293.0; BREF = 1e6

def graded(a, b, h0, ratio=3.0):
    """element edges from a to b, refined at both ends with first size h0."""
    mid = 0.5*(a+b); left = [a]; s = h0
    while left[-1] + s < mid: left.append(left[-1] + s); s *= ratio
    right = [a + b - x for x in left]
    return np.unique(np.r_[left, right])

def thermal_modes(Om, d, tL, tS, model, k_guess, h=1e-6, p=6, h0=0.002, Ls=3.0, Lp=2.0, beta=3.0):
    """complex k h nearest to each value in k_guess."""
    om = Om*CL/h; c0 = RHO0*CL**2; sphi, spsi, sth = c0/10.0, c0/500.0, c0/BREF
    edges = np.r_[graded(-1, d, h0*(1+d)), graded(d, Ls, h0)[1:], Ls + np.linspace(0, Lp, 5)[1:]]
    mats = [0 if edges[e] < d - 1e-12 else 1 for e in range(len(edges)-1)]
    mesh = RS.mesh_of(SCAN); xg, w, D = F.gll(p); ne = len(edges)-1; nn = ne*p+1; NF6 = 6
    N = nn*NF6
    K11 = np.zeros((N, N), complex); K12 = K11.copy(); K21 = K11.copy(); K22 = K11.copy(); M = K11.copy()
    Fh, Gh = heat_factors(model, om)
    for e in range(ne):
        t = (tL, tS)[mats[e]]; J = (edges[e+1]-edges[e])/2; x = edges[e] + (xg+1)*J
        z = np.clip((x-Ls)/Lp, 0, None); g = 1 + 1j*beta*z**2
        sc = np.array([1, 1, 1, sphi, spsi])
        Q = np.zeros((2, 2, 6, 6), complex); C = np.zeros((2, 6), complex)
        for a in range(2):
            for b in range(2):
                for i in range(3):
                    for j in range(3): Q[a, b, i, j] = t["C"][i, a, j, b]
                    Q[a, b, i, 3] = t["e"][b, i, a]; Q[a, b, i, 4] = t["h"][b, i, a]
                    Q[a, b, 3, i] = t["e"][a, i, b]; Q[a, b, 4, i] = t["h"][a, i, b]
                Q[a, b, 3, 3] = -t["eps"][a, b]; Q[a, b, 4, 4] = -t["mu"][a, b]
                Q[a, b, :5, :5] *= np.outer(sc, sc)
            C[a, :3] = t["beta"][:3, a]; C[a, 3] = -t["p"][a]*sphi; C[a, 4] = -t["m"][a]*spsi
        for i in range(3): Q[0, 0, i, i] += t.get("s0", 0.0)
        Q /= c0; C = C*sth/c0
        kap = t["K"][:2, :2]*Fh/(1j*om*Gh*T0)*sth**2/(c0*h**2)
        for a in range(2):
            for b in range(2): Q[a, b, 5, 5] = kap[a, b]
        cap = t["rho"]*t["Cv"]/T0*sth**2/c0
        rho = np.array([t["rho"]]*3)/RHO0
        idx = np.arange(e*p, e*p+p+1); n1 = p+1
        k11 = np.zeros((n1, 6, n1, 6), complex); k12, k21, k22, mm = (k11.copy() for _ in range(4))
        S = (w[:, None]*D)                    # S[i,j] = int N_i N_j' (GLL)
        for i in range(n1):
            W_ = w[i]*J*g[i]
            k11[i, :, i, :] = W_*Q[0, 0]
            for f in range(3): mm[i, f, i, f] = W_*rho[f]
            mm[i, 5, i, 5] += 0
            k22[i, 5, i, 5] -= W_*cap
            for j in range(n1):
                k12[i, :, j, :] += w[i]*Q[0, 1]*D[i, j]
                k21[i, :, j, :] += w[j]*Q[1, 0]*D[j, i]
            k12[i, :5, i, 5] -= W_*C[0, :5]; k21[i, 5, i, :5] -= W_*C[0, :5]
        k22 += np.einsum("q,qi,qj,ab->iajb", w/(J*g), D, D, Q[1, 1])
        for i in range(n1):
            for j in range(n1):
                k22[i, :5, j, 5] -= w[j]*D[j, i]*C[1, :5]     # -int (d2 v) c2 theta
                k22[i, 5, j, :5] -= w[i]*D[i, j]*C[1, :5]     # -int v_th c2 d2 w
        dof = (idx[:, None]*6 + np.arange(6)).ravel(); s = n1*6
        for big, small in ((K11, k11), (K12, k12), (K21, k21), (K22, k22), (M, mm)):
            big[np.ix_(dof, dof)] += small.reshape(s, s)
    # clamp u, phi, psi, theta at the bottom
    n = N - 6
    K11, K12, K21, K22, M = (A[:n, :n] for A in (K11, K12, K21, K22, M))
    B = K12 - K21; K0 = K22 - Om**2*M
    # lambda^2 K11 + lambda (K12 - K21) - K0 = 0, lambda = i k; shift-invert near each guess
    I = np.eye(n); Z = np.zeros((n, n))
    A1 = np.block([[Z, I], [K0, -B]]); B1 = np.block([[I, Z], [Z, K11]])
    out = []
    for kg in np.atleast_1d(k_guess):
        sig = 1j*kg*(1 + 1e-7)
        lu = sla.lu_factor(A1 - sig*B1); v = np.random.default_rng(1).standard_normal(2*n) + 0j
        for it in range(25):
            y = sla.lu_solve(lu, B1 @ v); mu = np.vdot(v, y)/np.vdot(v, v); v = y/np.linalg.norm(y)
            lam = sig + 1/mu
            if it > 3 and abs(lam - prev) < 1e-13*abs(lam): break
            prev = lam
        out.append(-1j*lam)
    return np.array(out)

def heat_factors(model, om):
    from solver import heat_factors as hf
    return hf(model, om)
