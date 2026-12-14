"""WP4-F: independent scattering solver.  Shares NO code with fe2d.py / core.py / solver.py / materials.py.
  * material constants typed in again (PZT4C from the Clevite compliances, docs/12), own Bond-matrix rotation,
  * Voigt B-matrix weak form, assembled by the third-party library scikit-fem,
  * conventional cubic (P3) triangles, quadratic (isoparametric) geometry, its own substrate depth and cubic PML,
  * radiation condition from the discrete Floquet (Bloch) modes of one flat element column
    (eigenvalues exp(i k hx)), not from the SAFE cross-section eigenproblem,
  * no use of the mirror symmetry.
python3 indep.py  -> out/indep.txt / out/indep.npz"""
import os, sys, time
from dataclasses import replace
import numpy as np, scipy.linalg as sla, scipy.sparse as sp, scipy.sparse.linalg as spla
import skfem as fem

HERE = os.path.dirname(os.path.abspath(__file__))
EPS0, C0, E0, H0S, RHO0 = 8.854187817e-12, 25.6e9 + 12.7**2 / 6.46e-9, 10.0, 500.0, 7500.0
CL = np.sqrt((25.6e9 + 12.7**2 / 6.46e-9) / 7500.0)          # layer SH bulk speed (stiffened), as used for Omega
GAMMA = np.radians(45.0)

def voigt_c(c11, c12, c13, c33, c44, c66):
    C = np.zeros((6, 6)); C[:3, :3] = [[c11, c12, c13], [c12, c11, c13], [c13, c13, c33]]
    C[3, 3] = C[4, 4] = c44; C[5, 5] = c66; return C

def piezo(q31, q33, q15):
    e = np.zeros((3, 6)); e[2, :3] = [q31, q31, q33]; e[0, 4] = e[1, 3] = q15; return e

def layer_pzt4():
    s11, s12, s13, s33, s44 = 12.3e-12, -4.05e-12, -5.31e-12, 15.5e-12, 39.0e-12
    S = voigt_c(s11, s12, s13, s33, s44, 2 * (s11 - s12)); C = np.linalg.inv(S)
    C[3, 3] = C[4, 4] = 25.6e9
    return dict(C=C, e=piezo(-5.2, 15.1, 12.7), h=piezo(0, 0, 0), eps=np.diag([6.46e-9, 6.46e-9, 635 * EPS0]),
                mu=np.diag([5e-6] * 3), rho=7500.0)

def substrate_cfo():
    return dict(C=voigt_c(286e9, 173e9, 170.5e9, 269.5e9, 45.3e9, 56.5e9), e=piezo(0, 0, 0), h=piezo(580.3, 699.7, 550.0),
                eps=np.diag([0.08e-9, 0.08e-9, 0.093e-9]), mu=np.diag([157e-6] * 3), rho=5300.0)

PAIR = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]

def rotate(m, g):
    R = np.array([[1, 0, 0], [0, np.cos(g), -np.sin(g)], [0, np.sin(g), np.cos(g)]])
    M = np.zeros((6, 6))                                     # stress Bond matrix
    for I, (i, j) in enumerate(PAIR):
        for J, (k, l) in enumerate(PAIR):
            M[I, J] = R[i, k] * R[j, l] + (R[i, l] * R[j, k] if k != l else 0)
    return dict(C=M @ m["C"] @ M.T, e=R @ m["e"] @ M.T, h=R @ m["h"] @ M.T, eps=R @ m["eps"] @ R.T,
                mu=R @ m["mu"] @ R.T, rho=m["rho"])

def stiffness(m):
    """10x10 matrix K with flux = K grad, grad ordered (field 0..4, direction 0..1); d/dx3 = 0."""
    Dm = np.zeros((12, 12))
    Dm[:6, :6] = m["C"]; Dm[:6, 6:9] = m["e"].T; Dm[:6, 9:] = m["h"].T
    Dm[6:9, :6] = m["e"]; Dm[9:, :6] = m["h"]; Dm[6:9, 6:9] = -m["eps"]; Dm[9:, 9:] = -m["mu"]
    B = np.zeros((12, 10)); g = lambda f, d: 2 * f + d
    B[0, g(0, 0)] = 1; B[1, g(1, 1)] = 1; B[3, g(2, 1)] = 1; B[4, g(2, 0)] = 1; B[5, g(0, 1)] = 1; B[5, g(1, 0)] = 1
    B[6, g(3, 0)] = 1; B[7, g(3, 1)] = 1; B[9, g(4, 0)] = 1; B[10, g(4, 1)] = 1
    sc = np.ones(10); sc[6:8] = C0 / E0; sc[8:] = C0 / H0S            # phi = phi' c0/e0, psi = psi' c0/h0
    return (B.T @ Dm @ B) * np.outer(sc, sc) / C0

MEDIA = [rotate(layer_pzt4(), GAMMA), rotate(substrate_cfo(), GAMMA)]
KS = [stiffness(m) for m in MEDIA]
RHOS = [m["rho"] / C0 * (CL**2) for m in MEDIA]

class Model:
    def __init__(self, hx=0.25, nl=3, ns=5, npml=4, Ls=4.0, Lp=2.5, beta=4.0, order=3):
        self.hx, self.Ls, self.Lp, self.beta, self.nl, self.ns = hx, Ls, Lp, beta, nl, ns
        sub = Ls * (np.linspace(0, 1, ns + 1)**1.25)
        self.xi = np.concatenate([np.linspace(-1, 0, nl + 1), sub[1:], Ls + np.linspace(0, Lp, npml + 1)[1:]])
        self.elem = fem.ElementVector({3: fem.ElementTriP3, 2: fem.ElementTriP2}[order](), 5)

    def basis(self, x1, H0, s):
        m1 = fem.MeshTri.init_tensor(x1, self.xi)
        m2 = fem.MeshTri2.from_mesh(m1)
        X, xi = m2.doflocs[0].copy(), m2.doflocs[1].copy()
        d = np.where(np.abs(X) <= s / 2 + 1e-12, H0 * (1 - 4 * X**2 / s**2), 0.0) if s > 0 else 0 * X
        x2 = np.where(xi <= 0, -1 + (xi + 1) * (1 + d), np.where(xi <= self.Ls, d + xi * (self.Ls - d) / self.Ls, xi))
        m2 = replace(m2, doflocs=np.array([X, x2]))
        cent = m1.p[1, m1.t].mean(axis=0)                  # reference xi of every triangle
        return m2, cent

    def assemble(self, x1, H0, s, Om):
        mesh, cent = self.basis(x1, H0, s)
        tot, basis = None, None
        for reg, mask in enumerate([cent < 0, (cent > 0) & (cent < self.Ls), cent > self.Ls]):
            mat = 0 if reg == 0 else 1
            b = fem.Basis(mesh, self.elem, elements=np.nonzero(mask)[0], intorder=8)
            K, rho, pml = KS[mat], RHOS[mat], reg == 2

            @fem.BilinearForm(dtype=np.complex128)
            def form(u, v, w, K=K, rho=rho, pml=pml):
                g = 1 + 1j * self.beta * np.clip((w.x[1] - self.Ls) / self.Lp, 0, None)**3 if pml else 1.0
                gu = [u.grad[f][d] / (g if d else 1.0) for f in range(5) for d in range(2)]
                gv = [v.grad[f][d] / (g if d else 1.0) for f in range(5) for d in range(2)]
                out = 0
                for I in range(10):
                    if not np.any(gv[I]): continue
                    for J in range(10):
                        if K[I, J] != 0 and np.any(gu[J]): out = out + K[I, J] * gv[I] * gu[J]
                out = out - Om**2 * rho * (u.value[0] * v.value[0] + u.value[1] * v.value[1] + u.value[2] * v.value[2])
                return out * g
            A = form.assemble(b)
            tot = A if tot is None else tot + A
            basis = basis or b
        full = fem.Basis(mesh, self.elem, intorder=2)
        return tot.tocsr(), full

    def faces(self, basis, xa, xb):
        """free dofs, left and right face dofs ordered by (xi, component)."""
        X = basis.doflocs
        comp = np.zeros(basis.N, int)
        for c, (idx) in enumerate(basis.split_indices()): comp[idx] = c
        bottom = np.abs(X[1] - self.xi[-1]) < 1e-9
        def face(x):
            i = np.nonzero((np.abs(X[0] - x) < 1e-9) & ~bottom)[0]
            return i[np.lexsort((comp[i], np.round(X[1, i], 8)))]
        return np.nonzero(~bottom)[0], face(xa), face(xb), comp

class Ports:
    def __init__(self, M, Om):
        h = M.hx; A, b = M.assemble(np.array([0.0, h]), 0.0, 0.0, Om)
        free, L, R, comp = M.faces(b, 0.0, h)
        B = np.concatenate([L, R]); inner = np.setdiff1d(free, B)
        Aii = A[inner][:, inner].tocsc(); Aib = A[inner][:, B].toarray()
        Z = A[B][:, B].toarray() - A[B][:, inner] @ spla.splu(Aii).solve(Aib)
        n = len(L); ZLL, ZLR, ZRL, ZRR = Z[:n, :n], Z[:n, n:], Z[n:, :n], Z[n:, n:]
        I, O = np.eye(n), np.zeros((n, n))
        lam, V = sla.eig(np.block([[O, I], [-ZRL, -(ZRR + ZLL)]]), np.block([[I, O], [O, ZLR]]))
        W = V[:n]; W = W / np.linalg.norm(W, axis=0)
        ok = np.isfinite(lam) & (np.abs(lam) > 1e-300)
        k = np.full(len(lam), np.inf * 1j); k[ok] = -1j * np.log(lam[ok]) / h
        f = ZLL @ W + (ZLR @ W) * np.where(ok, lam, 0)
        P = -0.5 * Om * np.imag(np.sum(W.conj() * f, axis=0))
        quasi = ok & (np.abs(k.imag) < 1e-3 * np.abs(k.real))
        fwd = np.where(quasi, P > 0, np.abs(lam) < 1)
        if fwd.sum() != n: raise RuntimeError(f"port split {fwd.sum()} != {n}")
        self.n, self.lam, self.W, self.k, self.P, self.fwd = n, lam, W, k, P, fwd
        self.quasi, self.ZLL, self.ZLR, self.ZRL, self.ZRR, self.L = quasi, ZLL, ZLR, ZRL, ZRR, L
        self.x2 = b.doflocs[1, L]; self.comp = comp[L]

def pick(pt, ktilde):
    """port eigen-indices of the right-going modes with the given k/2pi (from any other solver)."""
    cand = np.nonzero(pt.fwd & pt.quasi)[0]
    out = [cand[np.argmin(np.abs(pt.k[cand].real / (2 * np.pi) - kt))] for kt in ktilde]
    iface = np.nonzero((np.abs(pt.x2) < 1e-9) & (pt.comp < 3))[0]
    for j in out:
        v = pt.W[iface, j]; pt.W[:, j] *= np.exp(-1j * np.angle(v[np.argmax(np.abs(v))]))
    return out

def solve(M, Om, H0, s, ktilde, margin=1.0, pt=None):
    pt = pt or Ports(M, Om)
    idx = pick(pt, ktilde)
    a = s / 2
    def seg(p, q):
        n = max(1, int(np.ceil((q - p) / M.hx - 1e-9))); return np.linspace(p, q, n + 1)
    x1 = np.concatenate([seg(-a - margin, -a)[:-1], seg(-a, a)[:-1], seg(a, a + margin)])
    A, b = M.assemble(x1, H0, s, Om)
    free, L, R, _ = M.faces(b, x1[0], x1[-1])
    n = pt.n; fw = np.nonzero(pt.fwd)[0]; bw = np.nonzero(~pt.fwd)[0]
    Wf, Wb = pt.W[:, fw], pt.W[:, bw]; Wfi, Wbi = np.linalg.inv(Wf), np.linalg.inv(Wb)
    KR = pt.ZLL + pt.ZLR @ (Wf * pt.lam[fw]) @ Wfi
    inv = np.where(np.isfinite(pt.lam[bw]), 1 / pt.lam[bw], 0)
    KL = pt.ZRR + pt.ZRL @ (Wb * inv) @ Wbi
    rows = np.concatenate([np.repeat(L, n), np.repeat(R, n)]); cols = np.concatenate([np.tile(L, n), np.tile(R, n)])
    At = (A + sp.csr_matrix((np.concatenate([KL.ravel(), KR.ravel()]), (rows, cols)), shape=A.shape)).tocsr()
    pos = -np.ones(A.shape[0], int); pos[free] = np.arange(len(free))
    rhs = np.zeros((len(free), len(idx)), complex)
    for c, m in enumerate(idx):
        v = pt.W[:, m]
        rhs[pos[L], c] = KL @ v - (pt.ZRR @ v + pt.ZRL @ v / pt.lam[m])
    w = spla.splu(At[free][:, free].tocsc()).solve(rhs)
    Lx = x1[-1] - x1[0]
    nm = len(idx); t = np.zeros((nm, nm), complex); r = t.copy()
    for c, m in enumerate(idx):
        af = Wfi @ w[pos[R], c]; ab = Wbi @ (w[pos[L], c] - pt.W[:, m])
        for j, o in enumerate(idx):
            t[c, j] = af[list(fw).index(o)] * np.sqrt(pt.P[o] / pt.P[m]) * np.exp(-1j * (pt.k[m] + pt.k[o]).real * Lx / 2)
            mo = bw[np.argmin(np.abs(pt.lam[bw] - 1 / pt.lam[o]))]
            r[c, j] = ab[list(bw).index(mo)] * np.sqrt(abs(pt.P[mo] / pt.P[m]))
    T, R_ = np.abs(t)**2, np.abs(r)**2
    return dict(t=t, T=T, R=R_, rad=1 - T.sum(1) - R_.sum(1), k=pt.k[idx].real, ndof=len(free), pt=pt)
