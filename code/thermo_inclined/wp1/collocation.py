"""Independent check: spectral (Chebyshev) collocation for the flat layer on a half-space.

Written separately from the partial-wave solver: the field equations and boundary conditions are
coded here directly from the constitutive law with explicit index loops (no code shared with
solver.py except the material tensors).  Heat coupling OFF, optional initial stress s0 in the layer.
Unknowns u1,u2,u3,phi,psi on Chebyshev points: layer [-h, 0] (N1+1 points) and the half-space
[0, inf) mapped by x = L (1 + xi) / (1 - xi) (N2 points; the point at infinity carries zero fields).
At fixed real k this gives a generalized eigenproblem A w = omega^2 B w with all modes at once.
"""
import numpy as np
import scipy.linalg as sla

def cheb(N):
    """Trefethen's Chebyshev differentiation matrix on x_j = cos(pi j / N), j = 0..N."""
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    return D, x

def clenshaw_curtis(N):
    theta = np.pi * np.arange(N + 1) / N
    w = np.zeros(N + 1); v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = w[N] = 1.0 / (N**2 - 1)
        for kk in range(1, N // 2):
            v -= 2 * np.cos(2 * kk * theta[1:-1]) / (4 * kk**2 - 1)
        v -= np.cos(N * theta[1:-1]) / (N**2 - 1)
    else:
        w[0] = w[N] = 1.0 / N**2
        for kk in range(1, (N - 1) // 2 + 1):
            v -= 2 * np.cos(2 * kk * theta[1:-1]) / (4 * kk**2 - 1)
    w[1:-1] = 2 * v / N
    return w

class Collocation:
    def __init__(self, tL, tS, h, N1=40, N2=80, Lmap=None):
        self.tL, self.tS, self.h, self.N1, self.N2 = tL, tS, h, N1, N2
        D1, x1 = cheb(N1)
        self.xL = -h / 2 * (1 - x1)              # x1 = 1 -> 0 (interface), x1 = -1 -> -h (surface)
        self.DL = D1 * (2 / h)                   # d/dx = (2/h) d/dxi  (x = -h/2 (1 - xi))
        self.wL = clenshaw_curtis(N1) * h / 2
        self.Lmap = h if Lmap is None else Lmap
        D2, x2 = cheb(N2)                         # xi_j = cos(pi j/N2): j = 0 is xi = 1 (infinity)
        xi = x2[::-1]                             # ascending: xi = -1 (x = 0) ... xi = 1 (infinity)
        D2 = D2[::-1, ::-1]
        keep = np.arange(N2)                      # drop the last point (infinity)
        L = self.Lmap
        self.xS = L * (1 + xi[keep]) / (1 - xi[keep])
        dxdxi = 2 * L / (1 - xi[keep])**2
        self.DS = (D2[np.ix_(keep, keep)]) / dxdxi[:, None]
        wcc = clenshaw_curtis(N2)[::-1]
        self.wS = wcc[keep] * dxdxi
        self.nL, self.nS = N1 + 1, N2

    def _blocks(self, t, D, k, s0):
        """Operator blocks Op[a][b] (5x5 of n x n matrices) for field rows a and unknown fields b,
        and boundary-flux blocks Fl[a][b] (T1,T2,T3,D2,B2)."""
        n = D.shape[0]; I = np.eye(n); D2 = D @ D; ik = 1j * k
        C, e, hm, eps, mu = t["C"], t["e"], t["h"], t["eps"], t["mu"]
        # generic coefficient: sum over (a,b) in {1,2}^2 of X[a,b] d_a d_b
        def second(X):   # X is 2x2 coefficient array indexed by derivative directions
            return X[0, 0] * ik * ik * I + (X[0, 1] + X[1, 0]) * ik * D + X[1, 1] * D2
        def first2(X):   # flux on x2 = const: sum_b X[b] d_b with X over b in {1,2}
            return X[0] * ik * I + X[1] * D
        Op = [[None] * 5 for _ in range(5)]; Fl = [[None] * 5 for _ in range(5)]
        for i in range(3):
            for kk in range(3):
                X = np.array([[C[i, a, kk, b] for b in range(2)] for a in range(2)])
                Op[i][kk] = second(X) + (-(s0) * k * k * I if i == kk else 0)
                Fl[i][kk] = first2(np.array([C[i, 1, kk, b] for b in range(2)]))
            Xe = np.array([[e[a, i, b] for b in range(2)] for a in range(2)])     # e_{a i b} d_a d_b phi
            Xh = np.array([[hm[a, i, b] for b in range(2)] for a in range(2)])
            Op[i][3] = second(Xe); Op[i][4] = second(Xh)
            Fl[i][3] = first2(np.array([e[a, i, 1] for a in range(2)]))
            Fl[i][4] = first2(np.array([hm[a, i, 1] for a in range(2)]))
        for kk in range(3):
            Xe = np.array([[e[a, kk, b] for b in range(2)] for a in range(2)])    # D_a,a = e_{a k b} u_k,ba
            Xh = np.array([[hm[a, kk, b] for b in range(2)] for a in range(2)])
            Op[3][kk] = second(Xe); Op[4][kk] = second(Xh)
            Fl[3][kk] = first2(np.array([e[1, kk, b] for b in range(2)]))
            Fl[4][kk] = first2(np.array([hm[1, kk, b] for b in range(2)]))
        Op[3][3] = -second(eps[:2, :2]); Op[3][4] = 0 * I
        Op[4][4] = -second(mu[:2, :2]); Op[4][3] = 0 * I
        Fl[3][3] = -first2(eps[1, :2]); Fl[3][4] = 0 * I
        Fl[4][4] = -first2(mu[1, :2]); Fl[4][3] = 0 * I
        return Op, Fl

    def solve(self, k, s0L=0.0):
        nL, nS = self.nL, self.nS; nt = nL + nS
        N = 5 * nt
        A = np.zeros((N, N), complex); B = np.zeros((N, N))
        OL, FL = self._blocks(self.tL, self.DL, k, s0L)
        OS, FS = self._blocks(self.tS, self.DS, k, 0.0)
        iL = lambda f: f * nt + np.arange(nL)
        iS = lambda f: f * nt + nL + np.arange(nS)
        for a in range(5):
            for b in range(5):
                A[np.ix_(iL(a), iL(b))] = -OL[a][b]
                A[np.ix_(iS(a), iS(b))] = -OS[a][b]
            if a < 3:
                B[iL(a), iL(a)] = self.tL["rho"]; B[iS(a), iS(a)] = self.tS["rho"]
        # layer surface: xL[-1] = -h (index nL-1); interface: xL[0] = 0 (index 0); substrate top: xS[0]
        for a in range(5):
            r = iL(a)[nL - 1]; A[r, :] = 0; B[r, :] = 0
            for b in range(5):
                A[r, iL(b)] = FL[a][b][nL - 1]
            r = iL(a)[0]; A[r, :] = 0; B[r, :] = 0                  # continuity of field a
            A[r, iL(a)[0]] = 1; A[r, iS(a)[0]] = -1
            r = iS(a)[0]; A[r, :] = 0; B[r, :] = 0                  # continuity of flux a
            for b in range(5):
                A[r, iL(b)] = FL[a][b][0]; A[r, iS(b)] = -FS[a][b][0]
        # balancing: unknowns of field f scaled by 1/sqrt(its x2-x2 coefficient), then every row
        # normalized (row scaling of A and B together leaves the eigenvalues unchanged).  Without
        # this the electric/magnetic rows (~eps k^2) are lost in rounding next to the elastic rows.
        coef = [self.tL["C"][f, 1, f, 1] for f in range(3)] + [self.tL["eps"][1, 1], self.tL["mu"][1, 1]]
        s = np.concatenate([np.full(nt, 1 / np.sqrt(abs(cf))) for cf in coef])
        A = A * s[None, :]; B = B * s[None, :]
        r = 1 / np.abs(A).max(axis=1)
        A = A * r[:, None]; B = B * r[:, None]
        lam, V = sla.eig(A, B)
        ok = np.isfinite(lam)
        return lam[ok], (V * s[:, None])[:, ok]

    def modes(self, k, cmax, s0L=0.0):
        """Trapped modes with real phase speed below cmax: list of (c, SH fraction, layer fraction)."""
        lam, V = self.solve(k, s0L)
        out = []
        nL, nS = self.nL, self.nS; nt = nL + nS
        for j in np.argsort(lam.real):
            l = lam[j]
            if l.real <= 0 or abs(l.imag) > 1e-8 * abs(l):
                continue
            c = np.sqrt(l.real) / k
            if c >= cmax:
                continue
            v = V[:, j]
            EL = [self.tL["rho"] * np.sum(self.wL * abs(v[f * nt:f * nt + nL])**2) for f in range(3)]
            ES = [self.tS["rho"] * np.sum(self.wS * abs(v[f * nt + nL:(f + 1) * nt])**2) for f in range(3)]
            tot = sum(EL) + sum(ES)
            out.append((c, (EL[2] + ES[2]) / tot, sum(EL) / tot))
        return out
