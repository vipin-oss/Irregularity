"""WP3 scattering solver: hybrid spectral-element / modal (SAFE) method for the parabolic interface dip.

Geometry (nondimensional, lengths in units of the flat layer thickness h):
  free surface x2 = -1 (flat); interface x2 = d(x1) = H0 (1 - 4 x1^2 / s^2) for |x1| <= s/2, else 0
  (the AMM 2026 / irregular.py profile: the interface dips into the substrate, layer thickness 1 + d);
  substrate down to x2 = Ls, then a PML (complex stretching) of thickness Lp, clamped and grounded at the end.
  closed=True replaces the PML by an ordinary substrate strip with the same clamped/grounded end (closed
  waveguide: no radiation, exact energy balance over the propagating modes).
Fields w = (u1, u2, u3, phi, psi), heat OFF (thermal coupling is not part of the scattering solver).
Strong form: sum_ab d_a (Q_ab d_b w) + Omega^2 M w = 0 with the symmetric coefficients
  Q^{ik}_{ab} = C_iakb, Q^{i,phi}_{ab} = e_bia, Q^{phi,k}_{ab} = e_akb, Q^{phi,phi}_{ab} = -eps_ab (same for psi with h, mu),
  so the generalized flux J_pa = sum_q Q^{pq}_{ab} d_b w_q is (sigma_ia, D_a, B_a)  -- the constitutive law of solver.py.
Surface: J_2 = 0 (traction free, D2 = 0, B2 = 0, as Liu / solver.py).  Interface: continuity (conforming mesh).
Scaling: x -> x/h, phi -> phi e0/c0, psi -> psi h0/c0, Q -> Q/c0, M = rho/rho0, Omega = omega h / cL,
  c0 = rho0 cL^2, rho0 = 7500 kg/m^3.
Uniform ends: SAFE modes of the flat cross-section (same 1-D mesh) give the exact semi-discrete radiation
condition (Dirichlet-to-Neumann) at x1 = xa and x1 = xb.  No modal truncation (all 2N modes).
Time factor exp(-i omega t); modes exp(i k x1)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, scipy.linalg as sla
from numpy.polynomial import legendre as LEG

NF = 5
RHO0 = 7500.0

def gll(p):
    c = np.zeros(p + 1); c[p] = 1
    x = np.concatenate([[-1.0], np.sort(LEG.legroots(LEG.legder(c))), [1.0]]) if p > 1 else np.array([-1.0, 1.0])
    Pp = LEG.legval(x, c).real; x = x.real; w = 2.0 / (p * (p + 1) * Pp**2)
    D = np.zeros((p + 1, p + 1))
    for i in range(p + 1):
        for j in range(p + 1):
            if i != j: D[i, j] = Pp[i] / Pp[j] / (x[i] - x[j])
    D[0, 0] = -p * (p + 1) / 4; D[p, p] = p * (p + 1) / 4
    return x, w, D

def qmat(t, cL, e0=10.0, h0=500.0):
    c0 = RHO0 * cL**2; sphi = c0 / e0; spsi = c0 / h0
    C, e, hm, eps, mu = t["C"], t["e"], t["h"], t["eps"], t["mu"]
    Q = np.zeros((2, 2, NF, NF))
    for a in range(2):
        for b in range(2):
            for i in range(3):
                for k in range(3):
                    Q[a, b, i, k] = C[i, a, k, b]
                Q[a, b, i, 3] = e[b, i, a] * sphi; Q[a, b, i, 4] = hm[b, i, a] * spsi
                Q[a, b, 3, i] = e[a, i, b] * sphi; Q[a, b, 4, i] = hm[a, i, b] * spsi
            Q[a, b, 3, 3] = -eps[a, b] * sphi**2; Q[a, b, 4, 4] = -mu[a, b] * spsi**2
    Q /= c0
    assert np.allclose(Q, Q.transpose(1, 0, 3, 2))
    M = np.array([t["rho"]] * 3 + [0.0, 0.0]) / RHO0
    return Q, M

class Mesh1D:
    """Vertical GLL mesh of the flat cross-section: layer [-1,0] (nL el.), substrate [0,Ls] (nS el., geometric
    grading g), PML [Ls, Ls+Lp] (nP el.).  Bottom node clamped/grounded."""
    def __init__(self, p, nL, nS, nP, Ls, Lp, beta, grade=1.0, closed=False, dint=0.0):
        """dint: interface position (flat guide of layer thickness 1 + dint; used for local modes)."""
        self.p, self.nL, self.nS, self.nP, self.Ls, self.Lp, self.beta, self.closed = p, nL, nS, nP, Ls, Lp, beta, closed
        r = grade ** np.arange(nS); sb = dint + np.concatenate([[0], np.cumsum(r) / r.sum() * (Ls - dint)])
        self.edges = np.concatenate([np.linspace(-1, dint, nL + 1), sb[1:], Ls + np.linspace(0, Lp, nP + 1)[1:]])
        self.mat = np.array([0] * nL + [1] * (nS + nP))
        self.pml = np.array([False] * (nL + nS) + [not closed] * nP)
        xg, self.w, self.D = gll(p); self.xg = xg
        ne = len(self.edges) - 1
        self.x = np.concatenate([self.edges[:1]] + [self.edges[e] + (xg[1:] + 1) / 2 * (self.edges[e + 1] - self.edges[e]) for e in range(ne)])
        self.nn = len(self.x); self.ne = ne
    def gamma(self, x2):
        """complex stretching factor at x2 (1 outside the PML)."""
        if self.closed: return np.ones_like(x2, dtype=complex)
        z = np.clip((x2 - self.Ls) / self.Lp, 0, None)
        return 1 + 1j * self.beta * z**2

def safe_matrices(mesh, QM):
    """K11, K12, K22, Mm on the free nodes (bottom removed); QM = [(Q, M) of layer, (Q, M) of substrate]."""
    p, w, D = mesh.p, mesh.w, mesh.D; nn = mesh.nn
    K11 = np.zeros((nn * NF, nn * NF), complex); K12 = K11.copy(); K22 = K11.copy(); Mm = K11.copy()
    for e in range(mesh.ne):
        Q, M = QM[mesh.mat[e]]; J = (mesh.edges[e + 1] - mesh.edges[e]) / 2
        idx = np.arange(e * p, e * p + p + 1); xq = mesh.x[idx]; g = mesh.gamma(xq)
        dof = (idx[:, None] * NF + np.arange(NF)).ravel()
        k11 = np.zeros((p + 1, NF, p + 1, NF), complex); k12 = k11.copy(); k22 = k11.copy(); mm = k11.copy()
        for i in range(p + 1):
            k11[i, :, i, :] = w[i] * J * g[i] * Q[0, 0]; mm[i, :, i, :] = w[i] * J * g[i] * np.diag(M)
            for j in range(p + 1):
                k12[i, :, j, :] = w[i] * Q[0, 1] * D[i, j]
        k22 = np.einsum("q,qi,qj,ab->iajb", w / (J * g), D, D, Q[1, 1])
        s = (p + 1) * NF
        for big, small in ((K11, k11), (K12, k12), (K22, k22), (Mm, mm)):
            big[np.ix_(dof, dof)] += small.reshape(s, s)
    free = np.arange((nn - 1) * NF)
    out = SafeMats(A[np.ix_(free, free)] for A in (K11, K12, K22, Mm))
    # nodes inside the PML (bottom node removed), used to tell guided modes from PML/continuum modes
    out.pmlmask = np.repeat(mesh.x[:-1] > mesh.Ls + 1e-12, NF) if not mesh.closed else np.zeros((nn - 1) * NF, bool)
    return out

class SafeMats(list):
    """[K11, K12, K22, Mm] plus the PML node mask."""
    pmlmask = None

class Modes:
    """All 2N SAFE modes of the flat cross-section at frequency Omega: lambda = i k,
    lambda^2 K11 + lambda (K12 - K12^T) - (K22 - Omega^2 M) = 0.  F = (i k K11 + K12) W is the
    consistent nodal x1-flux (traction, D1, B1)."""
    def __init__(self, mats, Om, prop_tol=1e-4, quasi_tol=1e-3, pml_tol=0.05):
        """Direction rule (fix of 2026-12-13, see docs/13 section 4.6): a weakly attenuated mode
        (|Im k| < quasi_tol |Re k|) is outgoing when its x1 power is positive, whatever the sign of the small,
        truncation-induced Im k; other modes are outgoing when Im k > 0.  A mode counts as guided ('prop')
        when |Im k| < prop_tol |Re k| and less than pml_tol of its |W|^2 lies in the PML."""
        K11, K12, K22, Mm = mats; n = K11.shape[0]
        B = K12 - K12.T; K0 = K22 - Om**2 * Mm
        I = np.eye(n); Z = np.zeros((n, n)); Ki = np.linalg.inv(K11)     # K11 is block-diagonal (GLL)
        lam, V = np.linalg.eig(np.block([[Z, I], [Ki @ K0, -Ki @ B]]))
        k = -1j * lam; W = V[:n]; F = (1j * k[None, :] * (K11 @ W)) + K12 @ W
        nrm = np.sqrt(np.sum(abs(W)**2, axis=0)); W /= nrm; F /= nrm
        P = 0.5 * Om * np.imag(np.sum(W.conj() * F, axis=0))          # time-averaged x1 power
        quasi = abs(k.imag) < quasi_tol * abs(k.real)
        pm = getattr(mats, "pmlmask", None)
        pmlfrac = (np.sum(abs(W[pm])**2, axis=0) if pm is not None else np.zeros(len(k)))   # W columns have unit norm
        prop = (abs(k.imag) < prop_tol * abs(k.real)) & (pmlfrac < pml_tol)
        fwd = np.where(quasi, P > 0, k.imag > 0)
        self.pmlfrac = pmlfrac
        self.k, self.W, self.F, self.P, self.prop, self.fwd, self.Om = k, W, F, P, prop, fwd, Om
        self.n = n
        if fwd.sum() != n:
            raise RuntimeError(f"mode split {fwd.sum()} forward vs {n} expected")
        self.Kmats = (K11, K12)
    def pair(self):
        """for each forward mode the backward mode with k_b = -k_f (mirror symmetry x1 -> -x1)."""
        f = np.where(self.fwd)[0]; b = np.where(~self.fwd)[0]
        out = {}
        for i in f:
            j = b[np.argmin(abs(self.k[b] + self.k[i]))]; out[i] = j
        return out
    def recip(self, i, j):
        return self.W[:, i] @ self.F[:, j] - self.W[:, j] @ self.F[:, i]

def element_edges(s, margin, el_per_unit):
    def seg(a, b):
        n = max(1, int(np.ceil((b - a) * el_per_unit - 1e-9))); return np.linspace(a, b, n + 1)
    if s > 0:
        return np.concatenate([seg(-s/2 - margin, -s/2)[:-1], seg(-s/2, s/2)[:-1], seg(s/2, s/2 + margin)])
    return seg(-margin, margin)

class Dip2D:
    def __init__(self, mesh, QM, H0, s, margin, el_per_unit, xe=None):
        """Spectral-element mesh of x1 in [-s/2 - margin, s/2 + margin]; element edges at +-s/2.
        xe: explicit element edges (used for sub-domains of the Schur cascade)."""
        p = mesh.p; self.mesh, self.QM, self.H0, self.s = mesh, QM, H0, s
        if xe is None:
            xe = element_edges(s, margin, el_per_unit)
        self.xe = xe; xg, w, D = mesh.xg, mesh.w, mesh.D
        self.X1 = np.concatenate([xe[:1]] + [xe[e] + (xg[1:] + 1) / 2 * (xe[e + 1] - xe[e]) for e in range(len(xe) - 1)])
        self.NX, self.NY = len(self.X1), mesh.nn
        d = self.depth(self.X1)
        # node x2 positions: layer mapped [-1, d], substrate [d, Ls], PML fixed
        x0 = mesh.x; X2 = np.empty((self.NX, self.NY))
        for I in range(self.NX):
            y = x0.copy(); lay = x0 <= 0; sub = (x0 > 0) & (x0 <= mesh.Ls + 1e-14)
            y[lay] = -1 + (x0[lay] + 1) * (1 + d[I])
            y[sub] = d[I] + x0[sub] * (mesh.Ls - d[I]) / mesh.Ls
            X2[I] = y
        self.X2 = X2
    def depth(self, x1):
        if self.s <= 0: return np.zeros_like(x1)
        return np.where(abs(x1) <= self.s / 2 + 1e-14, self.H0 * (1 - 4 * x1**2 / self.s**2), 0.0)
    def assemble(self, Om):
        mesh = self.mesh; p = mesh.p; xg, w, D = mesh.xg, mesh.w, mesh.D
        n1 = p + 1; NY = self.NY
        rows, cols, vals = [], [], []
        Dxi = np.kron(D, np.eye(n1)); Deta = np.kron(np.eye(n1), D)    # node (a,b) -> a*n1 + b
        Wq = np.kron(w, w)
        for ex in range(len(self.xe) - 1):
            J1 = (self.xe[ex + 1] - self.xe[ex]) / 2
            I0 = ex * p
            for ey in range(mesh.ne):
                J0 = ey * p
                X2 = self.X2[I0:I0 + n1, J0:J0 + n1].ravel()
                x2xi = Dxi @ X2; x2eta = Deta @ X2
                g = mesh.gamma(X2) if mesh.pml[ey] else np.ones(n1 * n1, complex)
                det = J1 * x2eta
                # gradients of all shape functions at all nodes: G[q, n, alpha]
                G1 = Dxi / J1 - (x2xi / (J1 * x2eta))[:, None] * Deta
                G2 = Deta / x2eta[:, None] / g[:, None]
                G = np.stack([G1, G2], axis=2)
                Q, M = self.QM[mesh.mat[ey]]
                wd = Wq * det * g
                Ke = np.einsum("qna,abpr,qmb,q->npmr", G, Q, G, wd)
                for nidx in range(n1 * n1):
                    Ke[nidx, :, nidx, :] -= Om**2 * wd[nidx] * np.diag(M)
                a_ = np.repeat(np.arange(n1), n1); b_ = np.tile(np.arange(n1), n1)
                node = (I0 + a_) * NY + (J0 + b_)
                dof = (node[:, None] * NF + np.arange(NF)).ravel()
                s_ = n1 * n1 * NF
                rows.append(np.repeat(dof, s_)); cols.append(np.tile(dof, s_)); vals.append(Ke.reshape(-1))
        N = self.NX * NY * NF
        A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N)).tocsr()
        keep = np.ones(N, bool)
        for I in range(self.NX):
            keep[((I * NY + NY - 1) * NF + np.arange(NF))] = False
        self.free = np.where(keep)[0]
        self.A = A[self.free][:, self.free]
        newidx = -np.ones(N, int); newidx[self.free] = np.arange(len(self.free))
        self.left = newidx[(np.arange(NY - 1)[:, None] * NF + np.arange(NF)).ravel()]
        self.right = newidx[(((self.NX - 1) * NY + np.arange(NY - 1))[:, None] * NF + np.arange(NF)).ravel()]
        self.newidx = newidx
        return self.A

def scatter(dip, modes, Om, inc_left=(), inc_right=()):
    """Solve for incident forward modes (indices into modes) from the left and backward modes from the right.
    Returns dict with reflection / transmission amplitude matrices over all modes and the factorization."""
    A = dip.assemble(Om).tolil() if False else dip.assemble(Om)
    f = modes.fwd; Wf, Wb, Ff, Fb = modes.W[:, f], modes.W[:, ~f], modes.F[:, f], modes.F[:, ~f]
    Wb_inv = np.linalg.inv(Wb); Wf_inv = np.linalg.inv(Wf)
    DL = Fb @ Wb_inv; DR = Ff @ Wf_inv
    L, R = dip.left, dip.right; nb = len(L)
    rr = np.concatenate([np.repeat(L, nb), np.repeat(R, nb)]); cc = np.concatenate([np.tile(L, nb), np.tile(R, nb)])
    vv = np.concatenate([DL.ravel(), -DR.ravel()])
    Atot = (A + sp.coo_matrix((vv, (rr, cc)), shape=A.shape)).tocsc()
    lu = spla.splu(Atot)
    fi = np.where(f)[0]; bi = np.where(~f)[0]
    cols = []
    GL = Ff - DL @ Wf          # left incidence (forward modes)
    GR = Fb - DR @ Wb          # right incidence (backward modes)
    rhs = np.zeros((A.shape[0], len(inc_left) + len(inc_right)), complex)
    for c, m in enumerate(inc_left):
        j = np.where(fi == m)[0][0]; rhs[L, c] = -GL[:, j]
    for c, m in enumerate(inc_right):
        j = np.where(bi == m)[0][0]; rhs[R, len(inc_left) + c] = GR[:, j]
    sol = lu.solve(rhs)
    out = []
    for c in range(rhs.shape[1]):
        WL, WR = sol[L, c], sol[R, c]
        if c < len(inc_left):
            j = np.where(fi == inc_left[c])[0][0]
            a_b = Wb_inv @ (WL - Wf[:, j]); a_f = Wf_inv @ WR          # reflected (left, backward), transmitted (right, forward)
            out.append(dict(side="L", inc=inc_left[c], refl=dict(zip(bi, a_b)), trans=dict(zip(fi, a_f)), w=sol[:, c]))
        else:
            j = np.where(bi == inc_right[c - len(inc_left)])[0][0]
            a_f = Wf_inv @ (WR - Wb[:, j]); a_b = Wb_inv @ WL
            out.append(dict(side="R", inc=inc_right[c - len(inc_left)], refl=dict(zip(fi, a_f)), trans=dict(zip(bi, a_b)), w=sol[:, c]))
    info = dict(cond_Wb=np.linalg.cond(Wb), cond_Wf=np.linalg.cond(Wf), ndof=A.shape[0], Atot=Atot)
    return out, info


def residuals(dip, w, nL, kink_band=None):
    """Boundary-condition residuals of a solution w (free-DOF vector): jump of the generalized normal flux
    J.n (traction, D_n, B_n) between the layer and substrate elements on the interface x2 = d(x1) (normal of
    each element's own boundary segment), and J.n on the free surface x2 = -1.  Relative to max |J| on the
    interface.  Returned: (interface max away from the dip-edge kinks, interface max at |x1 -+ s/2| <= kink_band,
    surface max).  The truncated parabola has slope jumps at x1 = +-s/2, where the exact fields are singular."""
    mesh = dip.mesh; p = mesh.p; D = mesh.D; n1 = p + 1; NY = dip.NY
    full = np.zeros(dip.NX * NY * NF, complex); full[dip.free] = w
    Dxi = np.kron(D, np.eye(n1)); Deta = np.kron(np.eye(n1), D)
    if kink_band is None: kink_band = 1.01 * max(np.diff(dip.xe))
    def ef(ex, ey):
        I0, J0 = ex * p, ey * p; J1 = (dip.xe[ex + 1] - dip.xe[ex]) / 2
        X2 = dip.X2[I0:I0 + n1, J0:J0 + n1].ravel(); x2xi = Dxi @ X2; x2eta = Deta @ X2
        G1 = Dxi / J1 - (x2xi / (J1 * x2eta))[:, None] * Deta; G2 = Deta / x2eta[:, None]
        a_ = np.repeat(np.arange(n1), n1); b_ = np.tile(np.arange(n1), n1)
        node = (I0 + a_) * NY + (J0 + b_); U = full[(node[:, None] * NF + np.arange(NF))]
        Q, _ = dip.QM[mesh.mat[ey]]
        J = np.einsum("apq,nq->nap", Q[:, 0], G1 @ U) + np.einsum("apq,nq->nap", Q[:, 1], G2 @ U)
        return J.reshape(n1, n1, 2, NF), dip.X1[I0:I0 + n1]
    jmax = 0; ri = 0; rk = 0; rs = 0
    for ex in range(len(dip.xe) - 1):
        Jt, x1 = ef(ex, nL - 1); Jb, _ = ef(ex, nL); Js, _ = ef(ex, 0)
        jmax = max(jmax, abs(Jt[:, -1]).max(), abs(Jb[:, 0]).max())
        xm = (dip.xe[ex] + dip.xe[ex + 1]) / 2
        indip = dip.s > 0 and abs(xm) < dip.s / 2
        dd = -8 * dip.H0 * x1 / dip.s**2 if indip else 0 * x1
        nv = np.stack([-dd, np.ones_like(dd)], 1) / np.sqrt(1 + dd**2)[:, None]
        jt = np.einsum("nap,na->np", Jt[:, -1], nv); jb = np.einsum("nap,na->np", Jb[:, 0], nv)
        jump = abs(jt - jb).max(axis=1)
        nearkink = (abs(abs(x1) - dip.s / 2) <= kink_band) if dip.s > 0 else np.zeros(n1, bool)
        if (~nearkink).any(): ri = max(ri, jump[~nearkink].max())
        if nearkink.any(): rk = max(rk, jump[nearkink].max())
        rs = max(rs, abs(Js[:, 0, 1]).max())
    return ri / jmax, rk / jmax, rs / jmax

def boundary_schur(dip, Om):
    """Schur complement of the sub-domain matrix onto its left and right boundary columns:
    returns (Z, nb) with Z (2nb x 2nb) ordered [left; right]."""
    A = dip.assemble(Om).tocsc(); L, R = dip.left, dip.right; nb = len(L)
    bnd = np.concatenate([L, R]); mask = np.ones(A.shape[0], bool); mask[bnd] = False; inn = np.where(mask)[0]
    Aii = A[inn][:, inn].tocsc(); Aib = A[inn][:, bnd].toarray(); Abi = A[bnd][:, inn]; Abb = A[bnd][:, bnd].toarray()
    X = spla.splu(Aii).solve(Aib)
    return Abb - Abi @ X, nb

def cascade(Zs):
    """Join 2-port Schur matrices in sequence (shared middle columns eliminated)."""
    Z = Zs[0]
    for Z2 in Zs[1:]:
        nb = Z.shape[0] // 2
        LL, LM, ML, MM = Z[:nb, :nb], Z[:nb, nb:], Z[nb:, :nb], Z[nb:, nb:]
        MM2, MR, RM, RR = Z2[:nb, :nb], Z2[:nb, nb:], Z2[nb:, :nb], Z2[nb:, nb:]
        K = MM + MM2
        sol = np.linalg.solve(K, np.hstack([ML, MR]))
        A_ = np.block([[LL, np.zeros_like(LL)], [np.zeros_like(RR), RR]])
        B_ = np.vstack([LM, RM])
        Z = A_ - B_ @ sol
    return Z

def scatter_schur(mesh, QM, H0, s, margin, el_per_unit, modes, Om, inc_left=(), inc_right=(), chunk=8):
    """Same result as scatter(), but via sub-domain Schur complements (memory-light, for long dips).
    Only boundary amplitudes are returned (no interior field)."""
    xe = element_edges(s, margin, el_per_unit); ne = len(xe) - 1
    cache = {}; Zs = []
    for c0 in range(0, ne, chunk):
        sub = xe[c0:min(c0 + chunk, ne) + 1]
        flat = (s <= 0) or (sub[-1] <= -s/2 + 1e-12) or (sub[0] >= s/2 - 1e-12)
        key = ("flat", len(sub), round(sub[1] - sub[0], 12)) if flat else None
        if key in cache:
            Zs.append(cache[key]); continue
        d = Dip2D(mesh, QM, H0, s, 0, 0, xe=sub)
        Z, nb = boundary_schur(d, Om)
        if key: cache[key] = Z
        Zs.append(Z)
    Z = cascade(Zs); nb = Z.shape[0] // 2
    f = modes.fwd; Wf, Wb, Ff, Fb = modes.W[:, f], modes.W[:, ~f], modes.F[:, f], modes.F[:, ~f]
    Wb_inv = np.linalg.inv(Wb); Wf_inv = np.linalg.inv(Wf); DL = Fb @ Wb_inv; DR = Ff @ Wf_inv
    Zt = Z.copy(); Zt[:nb, :nb] += DL; Zt[nb:, nb:] -= DR
    fi = np.where(f)[0]; bi = np.where(~f)[0]; GL = Ff - DL @ Wf; GR = Fb - DR @ Wb
    rhs = np.zeros((2 * nb, len(inc_left) + len(inc_right)), complex)
    for c, m in enumerate(inc_left):
        rhs[:nb, c] = -GL[:, np.where(fi == m)[0][0]]
    for c, m in enumerate(inc_right):
        rhs[nb:, len(inc_left) + c] = GR[:, np.where(bi == m)[0][0]]
    sol = np.linalg.solve(Zt, rhs); out = []
    for c in range(rhs.shape[1]):
        WL, WR = sol[:nb, c], sol[nb:, c]
        if c < len(inc_left):
            j = np.where(fi == inc_left[c])[0][0]
            out.append(dict(side="L", inc=inc_left[c], refl=dict(zip(bi, Wb_inv @ (WL - Wf[:, j]))), trans=dict(zip(fi, Wf_inv @ WR))))
        else:
            j = np.where(bi == inc_right[c - len(inc_left)])[0][0]
            out.append(dict(side="R", inc=inc_right[c - len(inc_left)], refl=dict(zip(fi, Wf_inv @ (WR - Wb[:, j]))), trans=dict(zip(bi, Wb_inv @ WL))))
    return out, dict(nchunks=len(Zs), ncached=len(Zs) - len(set(map(id, Zs))) , length=xe[-1] - xe[0])
