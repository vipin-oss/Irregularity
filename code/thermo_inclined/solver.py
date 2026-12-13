"""Quasi-Love waves in an inclined-poled thermo-MEE layer on a thermo-MEE half-space.

Fields per medium: u1,u2,u3, phi, psi, theta (anti-plane x3 is the invariant direction, d/dx3 = 0).
All fields ~ exp(i k (x1 + p x2 - c t)).  Layer -h < x2 < 0, half-space x2 > 0, free surface x2 = -h.
theta is carried as theta_hat = theta / k.

Heat conduction, frequency domain (omega = k c), unified as
    F(omega) K_ij theta,ij = (-i omega) G(omega) [rho C theta + T0 beta_kl u_k,l - T0 p_k phi,k - T0 m_k psi,k]
    q_i = -(F/G) K_ij theta,j
  Fourier : F = 1,                      G = 1
  LS      : F = 1,                      G = 1 - i omega tau0
  DPL     : F = 1 - i omega tau_T,      G = 1 - i omega tau_q            (first-order lags)
  MGT     : F = 1 + i Kstar/(omega K),  G = 1 - i omega tau              (Kstar/K given as 'kstar_ratio')
Constitutive (entropy form consistent with the Maxwell relations):
  sigma_ij = C u_k,l + e_kij phi,k + h_kij psi,k - beta_ij theta
  D_i      = e_ikl u_k,l - eps_ik phi,k + p_i theta
  B_i      = h_ikl u_k,l - mu_ik psi,k + m_i theta
"""
import numpy as np
from scipy.optimize import minimize
from materials import tensors

T0 = 293.0

def heat_factors(model, omega):
    md = model.get("law", "fourier")
    if md == "fourier":
        return 1.0, 1.0
    if md == "LS":
        return 1.0, 1 - 1j * omega * model["tau0"]
    if md == "DPL":
        return 1 - 1j * omega * model["tauT"], 1 - 1j * omega * model["tauq"]
    if md == "MGT":
        return 1 + 1j * model["kstar_ratio"] / omega, 1 - 1j * omega * model["tau"]
    raise ValueError(md)

def field_matrix(t, pval, c, k, F, G):
    n = np.array([1.0, pval, 0.0], dtype=complex)
    C, e, h = t["C"], t["e"], t["h"]
    M = np.zeros((6, 6), dtype=complex)
    Gam = np.einsum("ijkl,j,l->ik", C, n, n)
    ge = np.einsum("aib,a,b->i", e, n, n)
    gh = np.einsum("aib,a,b->i", h, n, n)
    bn = t["beta"] @ n
    pn, mn = t["p"] @ n, t["m"] @ n
    M[:3, :3] = Gam + (t.get("s0", 0.0) - t["rho"] * c**2) * np.eye(3)   # s0 = initial sigma0_11
    M[:3, 3] = ge; M[:3, 4] = gh; M[:3, 5] = 1j * bn
    M[3, :3] = ge; M[3, 3] = -(n @ t["eps"] @ n); M[3, 5] = -1j * pn
    M[4, :3] = gh; M[4, 4] = -(n @ t["mu"] @ n); M[4, 5] = -1j * mn
    M[5, :3] = -G * T0 * bn; M[5, 3] = G * T0 * pn; M[5, 4] = G * T0 * mn
    M[5, 5] = 1j * G * t["rho"] * t["Cv"] - (k / c) * F * (n @ t["K"] @ n)
    return M

def modes(t, c, k, F, G):
    M0 = field_matrix(t, 0.0, c, k, F, G)
    Mp = field_matrix(t, 1.0, c, k, F, G)
    Mm = field_matrix(t, -1.0, c, k, F, G)
    A0, A1, A2 = M0, (Mp - Mm) / 2, (Mp + Mm) / 2 - M0
    A2i = np.linalg.inv(A2)
    Z = np.zeros((6, 6)); I = np.eye(6)
    comp = np.block([[Z, I], [-A2i @ A0, -A2i @ A1]])
    p, V = np.linalg.eig(comp)
    return p, V[:6, :]

def boundary_vec(t, pval, U, F, G):
    """(u1,u2,u3, phi, psi, theta_hat, T1,T2,T3, D2, B2, q2) of one partial wave (common factors dropped)."""
    n = np.array([1.0, pval, 0.0], dtype=complex)
    u, ph, ps, th = U[:3], U[3], U[4], U[5]
    T = np.einsum("ikl,l,k->i", t["C"][:, 1, :, :], n, u) + np.einsum("ki,k->i", t["e"][:, :, 1], n) * ph \
        + np.einsum("ki,k->i", t["h"][:, :, 1], n) * ps + 1j * t["beta"][:, 1] * th
    D2 = np.einsum("kl,l,k->", t["e"][1], n, u) - (t["eps"][1] @ n) * ph - 1j * t["p"][1] * th
    B2 = np.einsum("kl,l,k->", t["h"][1], n, u) - (t["mu"][1] @ n) * ps - 1j * t["m"][1] * th
    q2 = -(F / G) * (t["K"][1] @ n) * th
    return np.concatenate([u, [ph, ps, th], T, [D2, B2, q2]])

_RNG = np.random.default_rng(12345)
_P = _RNG.standard_normal((12, 6)) + 1j * _RNG.standard_normal((12, 6))
_ROWS = None

def secular(c, kh, h, tL, tS, model, thermal_bc="insulated", thresh=5.0):
    """Analytic secular function: det(A) / (det(W_layer) det(P^T W_half)).
    Invariant to eigenvector scaling, phase and basis choice inside repeated roots."""
    k = kh / h; omega = k * c
    F, G = heat_factors(model, omega)
    pL, VL = modes(tL, c, k, F, G)
    pS, VS = modes(tS, c, k, F, G)
    idx = np.argsort(-pS.imag)[:6]
    cols, WL = [], []
    for r in range(12):
        W = boundary_vec(tL, pL[r], VL[:, r], F, G)
        sc = 1.0 / np.linalg.norm(W)
        W = W * sc
        if (kh * pL[r]).imag > thresh:
            at_surf, at_int = 1.0, np.exp(1j * kh * pL[r])
        else:
            at_surf, at_int = np.exp(-1j * kh * pL[r]), 1.0
        surf = W[6:] if thermal_bc == "insulated" else np.concatenate([W[6:11], [W[5]]])
        cols.append(np.concatenate([surf * at_surf, W * at_int]))
        WL.append(W)
    WS = []
    for s_ in idx:
        W = boundary_vec(tS, pS[s_], VS[:, s_], F, G)
        W = W / np.linalg.norm(W)
        cols.append(np.concatenate([np.zeros(6), -W]))
        WS.append(W)
    A = np.array(cols).T
    WL, WS = np.array(WL).T, np.array(WS).T
    global _ROWS
    if _ROWS is None or _ROWS[0] != (id(tL), id(tS)):
        _ROWS = ((id(tL), id(tS)), 1.0 / np.linalg.norm(A, axis=1))
    A = A * _ROWS[1][:, None]
    return np.linalg.det(A) / (np.linalg.det(WL) * np.linalg.det(_P.T @ WS)), pS[idx]

def muller(f, x0, x1, x2, tol=1e-14, maxit=60):
    f0, f1, f2 = f(x0), f(x1), f(x2)
    for _ in range(maxit):
        h1, h2 = x1 - x0, x2 - x1
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1); b = a * h2 + d2
        disc = np.sqrt(b * b - 4 * f2 * a + 0j)
        den = b + disc if abs(b + disc) > abs(b - disc) else b - disc
        dx = -2 * f2 / den
        x0, x1, x2 = x1, x2, x2 + dx
        f0, f1, f2 = f1, f2, f(x2)
        if abs(dx) < tol * abs(x2):
            break
    return x2

def find_root(c0, kh, h, tL, tS, model, rel=1e-6, **kw):
    global _ROWS
    _ROWS = None
    f = lambda c: secular(c, kh, h, tL, tS, model, **kw)[0]
    return muller(f, c0 * (1 - rel), c0 * (1 + rel), c0 * (1 + 0.5j * rel))

def sh_fraction(c, kh, h, tL, tS, model, **kw):
    """|u3|^2 / |u|^2 at the interface for the null vector: 1 = pure SH (Love), 0 = pure in-plane."""
    global _ROWS
    _ROWS = None
    k = kh / h; omega = k * c
    F, G = heat_factors(model, omega)
    pS, VS = modes(tS, c, k, F, G)
    idx = np.argsort(-pS.imag)[:6]
    secular(c, kh, h, tL, tS, model, **kw)       # sets row scaling
    # rebuild A (same as in secular) to get the null vector
    pL, VL = modes(tL, c, k, F, G)
    cols = []
    for r in range(12):
        W = boundary_vec(tL, pL[r], VL[:, r], F, G); W = W / np.linalg.norm(W)
        if (kh * pL[r]).imag > 5.0: a_s, a_i = 1.0, np.exp(1j * kh * pL[r])
        else: a_s, a_i = np.exp(-1j * kh * pL[r]), 1.0
        cols.append(np.concatenate([W[6:] * a_s, W * a_i]))
    WS = []
    for s_ in idx:
        W = boundary_vec(tS, pS[s_], VS[:, s_], F, G); W = W / np.linalg.norm(W)
        cols.append(np.concatenate([np.zeros(6), -W])); WS.append(W)
    A = np.array(cols).T * _ROWS[1][:, None]
    v = np.linalg.svd(A)[2][-1].conj()
    u = np.array(WS).T[:3] @ v[12:]
    return abs(u[2])**2 / np.sum(abs(u)**2)
