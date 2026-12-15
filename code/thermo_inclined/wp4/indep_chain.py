"""Memory-efficient version of indep.solve: the long guide is assembled one element column at a time, each column is
condensed (Schur) onto its two face lines, and the columns are joined by successive elimination of the shared face.
Memory is O(n_face^2) independent of the length of the dip; no global sparse factorisation.
Same elements, same geometry map, same port operators as indep.py (imported)."""
import numpy as np, scipy.linalg as sla, scipy.sparse.linalg as spla
import indep
from indep import Model, Ports, pick

def column_Z(M, Om, xa, xb, H0, s):
    A, b = M.assemble(np.array([xa, xb]), H0, s, Om)
    free, L, R, _ = M.faces(b, xa, xb)
    B = np.concatenate([L, R]); inner = np.setdiff1d(free, B)
    Aii = A[inner][:, inner].tocsc()
    Z = A[B][:, B].toarray() - A[B][:, inner] @ spla.splu(Aii).solve(A[inner][:, B].toarray())
    return Z, len(L), (len(free), len(inner))

def join(Z1, Z2, n):
    """Z1: (L1,R1), Z2: (L2=R1,R2) -> composite (L1,R2)."""
    A1LL, A1LR, A1RL, A1RR = Z1[:n, :n], Z1[:n, n:], Z1[n:, :n], Z1[n:, n:]
    A2LL, A2LR, A2RL, A2RR = Z2[:n, :n], Z2[:n, n:], Z2[n:, :n], Z2[n:, n:]
    S = A1RR + A2LL
    X = np.linalg.solve(S, np.hstack([A1RL, A2LR]))
    XL, XR = X[:, :n], X[:, n:]
    return np.block([[A1LL - A1LR @ XL, -A1LR @ XR], [-A2RL @ XL, A2RR - A2RL @ XR]])

def solve(M, Om, H0, s, ktilde, margin=1.0, pt=None, verbose=False):
    pt = pt or Ports(M, Om)
    idx = pick(pt, ktilde)
    a = s / 2
    def seg(p, q):
        n = max(1, int(np.ceil((q - p) / M.hx - 1e-9))); return np.linspace(p, q, n + 1)
    x1 = np.concatenate([seg(-a - margin, -a)[:-1], seg(-a, a)[:-1], seg(a, a + margin)])
    Z = None; ncols = len(x1) - 1; ninner = 0
    for c in range(ncols):
        xa, xb = x1[c], x1[c + 1]
        Zc, n, dims = column_Z(M, Om, xa, xb, H0, s)
        ninner += dims[1]
        Z = Zc if Z is None else join(Z, Zc, n)
        if verbose and c % 50 == 0: print("column", c, "/", ncols, flush=True)
    fw = np.nonzero(pt.fwd)[0]; bw = np.nonzero(~pt.fwd)[0]
    Wf, Wb = pt.W[:, fw], pt.W[:, bw]; Wfi, Wbi = np.linalg.inv(Wf), np.linalg.inv(Wb)
    KR = pt.ZLL + pt.ZLR @ (Wf * pt.lam[fw]) @ Wfi
    inv = np.where(np.isfinite(pt.lam[bw]), 1 / pt.lam[bw], 0)
    KL = pt.ZRR + pt.ZRL @ (Wb * inv) @ Wbi
    At = Z.copy(); At[:n, :n] += KL; At[n:, n:] += KR
    nm = len(idx); rhs = np.zeros((2 * n, nm), complex)
    for c, m in enumerate(idx):
        v = pt.W[:, m]; rhs[:n, c] = KL @ v - (pt.ZRR @ v + pt.ZRL @ v / pt.lam[m])
    w = np.linalg.solve(At, rhs)
    wL, wR = w[:n], w[n:]
    Lx = x1[-1] - x1[0]
    t = np.zeros((nm, nm), complex); r = t.copy()
    for c, m in enumerate(idx):
        af = Wfi @ wR[:, c]; ab = Wbi @ (wL[:, c] - pt.W[:, m])
        for j, o in enumerate(idx):
            t[c, j] = af[list(fw).index(o)] * np.sqrt(pt.P[o] / pt.P[m]) * np.exp(-1j * (pt.k[m] + pt.k[o]).real * Lx / 2)
            mo = bw[np.argmin(np.abs(pt.lam[bw] - 1 / pt.lam[o]))]
            r[c, j] = ab[list(bw).index(mo)] * np.sqrt(abs(pt.P[mo] / pt.P[m]))
    T, R_ = np.abs(t)**2, np.abs(r)**2
    # dof count of the equivalent global system (what the old code would have factorised)
    return dict(t=t, T=T, R=R_, rad=1 - T.sum(1) - R_.sum(1), k=pt.k[idx].real, ncols=ncols, nface=n, ndof_equiv=ninner + (ncols + 1) * n, pt=pt, x1=x1)
