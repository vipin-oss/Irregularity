"""WP1 solver (version 2) for the flat-interface inclined-poling thermo-MEE layer on a half-space.

Same physics as ../solver.py (field equations and boundary vectors are imported unchanged after
review; see docs/10_WP1_report.md, section 2).  Changes, all numerical:

1. Works with (omega, k) so that either may be complex (temporal vs spatial attenuation).
2. Substrate partial waves: decaying means Im(k p) > 0 (not Im p > 0).  The count of decaying waves
   and the margin to the nearest non-decaying one are returned as diagnostics.
3. Partial-wave eigenproblem: generalized QZ form (no explicit inverse of A2) by default; the old
   explicit-inverse companion form is kept as method="inv" for comparison.  Eigen-residuals and
   cond(A2) are returned.
4. Secular function made analytic in c: the layer columns that are referenced at the free surface
   carry a factor exp(i k h p); it is compensated exactly (in log form, relative to a constant fixed
   per solve), so the function no longer jumps when a partial wave crosses the referencing threshold.
5. Muller returns a status (converged, iterations, last step) and the root is checked with the
   singular values of the row- and column-normalized boundary matrix.
6. Mode shapes: partial-wave coefficients from the null vector; depth-integrated kinetic-energy SH
   fraction and mass-weighted mode overlap (MAC) computed by exact integration of the exponentials.

Fields ~ exp(i (k x1 + k p x2 - omega t)).  Layer -h < x2 < 0, half-space x2 > 0.
"""
import os, sys
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from solver import heat_factors, field_matrix, boundary_vec, T0   # reviewed, unchanged

_RNG = np.random.default_rng(12345)
P_DEFAULT = _RNG.standard_normal((12, 6)) + 1j * _RNG.standard_normal((12, 6))

# ------------------------------------------------------------------ partial waves
def partial_waves(t, omega, k, F, G, method="qz"):
    c = omega / k
    M0 = field_matrix(t, 0.0, c, k, F, G)
    Mp = field_matrix(t, 1.0, c, k, F, G)
    Mm = field_matrix(t, -1.0, c, k, F, G)
    A0, A1, A2 = M0, (Mp - Mm) / 2, (Mp + Mm) / 2 - M0
    # symmetric diagonal balancing (eigenvalues unchanged, v = D v~): the raw entries span
    # ~1e10 (stiffness) to ~1e-6 (permeability), cond(A2) ~ 1e19 before balancing
    D = np.diag(1.0 / np.sqrt(np.abs(np.diag(A2))))
    A0, A1, A2 = D @ A0 @ D, D @ A1 @ D, D @ A2 @ D
    Z, I = np.zeros((6, 6)), np.eye(6)
    if method == "inv":
        comp = np.block([[Z, I], [-np.linalg.solve(A2, A0), -np.linalg.solve(A2, A1)]])
        p, V = np.linalg.eig(comp)
    else:
        L = np.block([[Z, I], [-A0, -A1]])
        B = np.block([[I, Z], [Z, A2]])
        p, V = sla.eig(L, B)
    V = D @ V[:6, :]
    V = V / np.linalg.norm(V, axis=0)
    nA = [np.linalg.norm(A, 2) for A in (A0, A1, A2)]
    Di = np.linalg.inv(D)
    res = max(np.linalg.norm((A0 + pr * A1 + pr**2 * A2) @ (Di @ V[:, r])) / np.linalg.norm(Di @ V[:, r]) /
              (nA[0] + abs(pr) * nA[1] + abs(pr)**2 * nA[2]) for r, pr in enumerate(p))
    return p, V, dict(condA2=np.linalg.cond(A2), eig_res=res)

# ------------------------------------------------------------------ boundary system
class System:
    """Boundary system at (omega, k).  Builds the 18x18 matrix and keeps everything needed for
    the secular function, root diagnostics and mode shapes."""
    def __init__(self, omega, k, h, tL, tS, model, thermal_bc="insulated", method="qz",
                 thresh=5.0, P=None):
        self.omega, self.k, self.h = omega, k, h
        F, G = heat_factors(model, omega)
        self.F, self.G = F, G
        pL, VL, dL = partial_waves(tL, omega, k, F, G, method)
        pS, VS, dS = partial_waves(tS, omega, k, F, G, method)
        kpS = k * pS
        order = np.argsort(-kpS.imag)
        idx, rej = order[:6], order[6:]
        self.n_decay = int(np.sum(kpS.imag > 0))
        self.decay_margin = kpS[idx].imag.min() * h          # >0 needed; small -> near radiation
        self.reject_max = kpS[rej].imag.max() * h            # <0 expected
        self.diag = dict(condA2_L=dL["condA2"], condA2_S=dS["condA2"],
                         eig_res=max(dL["eig_res"], dS["eig_res"]))
        kh = k * h
        cols, WLs, self.layer = [], [], []
        logcomp = 0.0 + 0.0j
        for r in range(12):
            W = boundary_vec(tL, pL[r], VL[:, r], F, G)
            nrm = np.linalg.norm(W); W = W / nrm
            if (kh * pL[r]).imag > thresh:          # decays towards the interface: reference at surface
                a_s, a_i, xref = 1.0, np.exp(1j * kh * pL[r]), -h
                logcomp += -1j * kh * pL[r]          # column = canonical * exp(i k h p)
            else:
                a_s, a_i, xref = np.exp(-1j * kh * pL[r]), 1.0, 0.0
            surf = W[6:] if thermal_bc == "insulated" else np.concatenate([W[6:11], [W[5]]])
            cols.append(np.concatenate([surf * a_s, W * a_i]))
            WLs.append(W)
            self.layer.append((k * pL[r], xref, W[:6]))
        WSs = []
        self.sub = []
        for s_ in idx:
            W = boundary_vec(tS, pS[s_], VS[:, s_], F, G); W = W / np.linalg.norm(W)
            cols.append(np.concatenate([np.zeros(6), -W]))
            WSs.append(W)
            self.sub.append((k * pS[s_], W[:6]))
        self.A_raw = np.array(cols).T
        self.WL, self.WS = np.array(WLs).T, np.array(WSs).T
        self.logcomp = logcomp
        self.P = P_DEFAULT if P is None else P
        self.rhoL, self.rhoS = tL["rho"], tS["rho"]

    def secular(self, rows, logref):
        A = self.A_raw * rows[:, None]
        sgn, ld = np.linalg.slogdet(A)
        s1, l1 = np.linalg.slogdet(self.WL)
        s2, l2 = np.linalg.slogdet(self.P.T @ self.WS)
        return sgn / (s1 * s2) * np.exp(ld - l1 - l2 + self.logcomp - logref)

    def svals(self):
        """Singular values of the row- and column-normalized matrix (largest first)."""
        A = self.A_raw / np.linalg.norm(self.A_raw, axis=1)[:, None]
        A = A / np.linalg.norm(A, axis=0)[None, :]
        return np.linalg.svd(A, compute_uv=False)

    def null_vector(self):
        A = self.A_raw / np.linalg.norm(self.A_raw, axis=1)[:, None]
        return np.linalg.svd(A)[2][-1].conj()

# ------------------------------------------------------------------ Muller with status
def muller(f, x0, x1, x2, tol=1e-13, maxit=80):
    f0, f1, f2 = f(x0), f(x1), f(x2)
    st = dict(converged=False, iters=0, last_step=np.nan)
    for it in range(1, maxit + 1):
        h1, h2 = x1 - x0, x2 - x1
        if h1 == 0 or h2 == 0:
            break
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1); b = a * h2 + d2
        disc = np.sqrt(b * b - 4 * f2 * a + 0j)
        den = b + disc if abs(b + disc) > abs(b - disc) else b - disc
        if den == 0 or not np.isfinite(den):
            break
        dx = -2 * f2 / den
        x0, x1, x2 = x1, x2, x2 + dx
        f0, f1, f2 = f1, f2, f(x2)
        st["iters"] = it; st["last_step"] = abs(dx) / abs(x2)
        if f2 == 0 or abs(dx) < tol * abs(x2):
            st["converged"] = True
            break
    return x2, st

# ------------------------------------------------------------------ root solvers
def _rows_and_ref(build, x0):
    S = build(x0)
    rows = 1.0 / np.linalg.norm(S.A_raw, axis=1)
    return rows, S.logcomp.real

def solve_c(c0, k, h, tL, tS, model, rel=1e-7, deflate=(), **kw):
    """Root in phase speed c at fixed (real or complex) k: omega = k c.  Returns (c, info)."""
    build = lambda c: System(k * c, k, h, tL, tS, model, **kw)
    rows, lref = _rows_and_ref(build, c0)
    def f(c):
        v = build(c).secular(rows, lref)
        for d in deflate:
            v = v / (c - d)
        return v
    c, st = muller(f, c0 * (1 - rel), c0 * (1 + rel), c0 * (1 + 0.5j * rel))
    return c, diagnose(build(c), st)

def solve_k(k0, omega, h, tL, tS, model, rel=1e-7, **kw):
    """Root in wavenumber k at fixed real omega (spatial attenuation).  Returns (k, info)."""
    build = lambda k: System(omega, k, h, tL, tS, model, **kw)
    rows, lref = _rows_and_ref(build, k0)
    f = lambda k: build(k).secular(rows, lref)
    k, st = muller(f, k0 * (1 - rel), k0 * (1 + rel), k0 * (1 + 0.5j * rel))
    return k, diagnose(build(k), st)

def diagnose(S, st):
    sv = S.svals()
    return dict(st, smin=sv[-1] / sv[0], sgap=sv[-2] / sv[0], n_decay=S.n_decay,
                decay_margin=S.decay_margin, reject_max=S.reject_max, **S.diag, system=S)

def accept(info, smin_tol=1e-9):
    """A root is accepted only if Muller converged, the scaled boundary matrix is singular
    (smallest normalized singular value < smin_tol), EXACTLY six substrate partial waves decay
    (Im(kp) > 0), the chosen six have a positive margin and the six rejected ones a negative one."""
    return bool(info["converged"] and info["smin"] < smin_tol and info["n_decay"] == 6
                and info["decay_margin"] > 0 and info["reject_max"] < 0)

# ------------------------------------------------------------------ mode shapes
def _phi1(z):
    z = np.asarray(z, complex)
    out = np.empty_like(z)
    small = np.abs(z) < 1e-6
    out[~small] = np.expm1(z[~small]) / z[~small] if np.iscomplexobj(z) else 0
    zs = z[small]
    out[small] = 1 + zs / 2 + zs**2 / 6 + zs**3 / 24
    return out

def _layer_int(kp_r, x_r, kp_s, x_s, h):
    """int_{-h}^{0} exp(i kp_r (x - x_r)) conj(exp(i kp_s (x - x_s))) dx, stable."""
    a = 1j * (kp_r - np.conj(kp_s))
    E0 = 1j * kp_r * (0 - x_r) - 1j * np.conj(kp_s) * (0 - x_s)
    Eh = E0 - a * h
    if E0.real >= Eh.real:      # integral = exp(E0) * (1 - exp(-a h)) / a = exp(E0) h phi1(-a h)
        return np.exp(E0) * h * _phi1(np.array([-a * h]))[0]
    return np.exp(Eh) * h * _phi1(np.array([a * h]))[0]

class Mode:
    """Displacement profile of a guided mode: layer and substrate partial-wave sums."""
    def __init__(self, S, v=None):
        v = S.null_vector() if v is None else v
        self.h = S.h
        self.L = [(kp, xr, a * W) for (kp, xr, W), a in zip(S.layer, v[:12])]
        self.S = [(kp, b * W) for (kp, W), b in zip(S.sub, v[12:])]
        self.rhoL, self.rhoS = S.rhoL, S.rhoS
        n = np.sqrt(self.inner(self).real)
        self.L = [(kp, xr, U / n) for kp, xr, U in self.L]
        self.S = [(kp, U / n) for kp, U in self.S]

    def inner(self, other, comps=(0, 1, 2)):
        """int rho u_self . conj(u_other) dx2 over layer and substrate (selected components)."""
        comps = list(comps); tot = 0j
        for kp_r, x_r, U_r in self.L:
            for kp_s, x_s, U_s in other.L:
                tot += self.rhoL * np.dot(U_r[comps], np.conj(U_s[comps])) * \
                    _layer_int(kp_r, x_r, kp_s, x_s, self.h)
        for kp_r, U_r in self.S:
            for kp_s, U_s in other.S:
                a = 1j * (kp_r - np.conj(kp_s))
                tot += self.rhoS * np.dot(U_r[comps], np.conj(U_s[comps])) * (-1.0 / a)
        return tot

    def sh_fraction(self):
        """Depth-integrated KINETIC-ENERGY SH fraction: int rho|u3|^2 dx2 / int rho(|u1|^2+|u2|^2+|u3|^2) dx2
        over layer and substrate (time-averaged kinetic energy at fixed omega). It contains no
        electric, magnetic, thermal or strain energy and is a labelling measure, not a flux."""
        return (self.inner(self, (2,)) / self.inner(self)).real

    def layer_fraction(self):
        tot = 0j
        for kp_r, x_r, U_r in self.L:
            for kp_s, x_s, U_s in self.L:
                tot += self.rhoL * np.dot(U_r[:3], np.conj(U_s[:3])) * _layer_int(kp_r, x_r, kp_s, x_s, self.h)
        return (tot / self.inner(self)).real

    def fields(self, x2):
        """(6, n) array of u1,u2,u3,phi,psi,theta_hat at depths x2 (scalar common factor dropped)."""
        x2 = np.atleast_1d(x2); out = np.zeros((6, x2.size), complex)
        for j, x in enumerate(x2):
            if x <= 0:
                for kp, xr, U in self.L:
                    out[:, j] += U * np.exp(1j * kp * (x - xr))
            else:
                for kp, U in self.S:
                    out[:, j] += U * np.exp(1j * kp * x)
        return out

def mac(m1, m2):
    return abs(m1.inner(m2))**2 / (m1.inner(m1).real * m2.inner(m2).real)
