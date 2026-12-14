"""Static thermo-electro-magneto-elastic equilibrium of the layer / half-space with the parabolic dip, uniform dT.

State = uniform free thermal expansion of the thick substrate (applied to both media) + correction w' solving
  div(Q grad w' + J0) = 0,   J0_a = flux of the uniform state (zero traction, D2, B2 in the substrate).
Free surface: natural (total traction, D2, B2 = 0).  Interface: continuity.  Lateral ends: w' = flat-layer solution.
Bottom (depth Ls): w' = 0.  Generalized plane strain (d/dx3 = 0).  Small strain, temperature-independent constants."""
import os, sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
ADIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ADIR, "..", "wp5"))
from common5 import *
from thermal import media, CL

C0 = 7500.0*CL**2
SPHI, SPSI = C0/10.0, C0/500.0

def uniform_states(setname, dT):
    """(substrate strain e_S, E_S, H_S) and flat-layer state.  Unknown normal components from sigma, D2, B2."""
    tL, tS = media(setname, thermal=True)
    def resp(t, x):
        e = np.array([[x[0], x[5], x[4]], [x[5], x[1], x[3]], [x[4], x[3], x[2]]]); gphi = x[6]; gpsi = x[7]
        sig = np.einsum("ijkl,kl->ij", t["C"], e) + t["e"][1]*gphi + t["h"][1]*gpsi - t["beta"]*dT
        D = np.einsum("kij,ij->k", t["e"], e) - t["eps"][:, 1]*gphi + t["p"]*dT
        B = np.einsum("kij,ij->k", t["h"], e) - t["mu"][:, 1]*gpsi + t["m"]*dT
        return sig, D, B
    sc = np.r_[np.full(6, 1e-3), 1e5, 1e2]                      # variable scales for conditioning
    def solve_lin(t, free, fixed):
        def res(y):
            x = fixed.copy(); x[free] = y*sc[free]; sig, D, B = resp(t, x)
            r = np.r_[sig[0,0], sig[1,1], sig[2,2], sig[1,2], sig[0,2], sig[0,1], D[1]*1e10, B[1]*1e8]
            return r[free]
        r0 = res(np.zeros(len(free))); J = np.column_stack([res(u)-r0 for u in np.eye(len(free))])
        x = fixed.copy(); x[free] = np.linalg.solve(J, -r0)*sc[free]; return x
    xS = solve_lin(tS, list(range(8)), np.zeros(8))
    fixed = np.zeros(8); fixed[[0, 2, 4]] = xS[[0, 2, 4]]
    xL = solve_lin(tL, [1, 3, 5, 6, 7], fixed)
    return (tL, tS), xS, xL, resp(tL, xL)

def flux0(t, xS, dT):
    """flux J_a (a = 1, 2) of the substrate's uniform state evaluated with the constants of medium t, scaled by c0."""
    e = np.array([[xS[0], xS[5], xS[4]], [xS[5], xS[1], xS[3]], [xS[4], xS[3], xS[2]]]); g = (xS[6], xS[7])
    sig = np.einsum("ijkl,kl->ij", t["C"], e) + t["e"][1]*g[0] + t["h"][1]*g[1] - t["beta"]*dT
    D = np.einsum("kij,ij->k", t["e"], e) - t["eps"][:, 1]*g[0] + t["p"]*dT
    B = np.einsum("kij,ij->k", t["h"], e) - t["mu"][:, 1]*g[1] + t["m"]*dT
    return np.array([np.r_[sig[a, :], D[a]*SPHI, B[a]*SPSI] for a in (0, 1)])/C0

def seg_edges(a, b, h, ends, h0, ratio=2.5):
    """edges on [a, b], size <= h, geometric grading towards the points in ends."""
    pts = [a, b] + [x for x in ends if a < x < b]; pts = sorted(set(pts)); out = [a]
    for u, v in zip(pts[:-1], pts[1:]):
        L, R = [u], [v]
        for side, x0, sgn in ((L, u, 1), (R, v, -1)):
            if any(abs(x0-x) < 1e-12 for x in ends):
                s = h0
                while s < h and s < 0.45*(v-u): side.append(x0 + sgn*s); s *= ratio
        lo, hi = max(L), min(R); n = max(1, int(np.ceil((hi-lo)/h - 1e-9)))
        out += sorted(L)[1:] + list(np.linspace(lo, hi, n+1)[1:]) + sorted(R)[1:]
    return np.unique(np.round(out, 12))

class Static:
    def __init__(self, H0, s, dT=100.0, setname="A", p=5, hx=None, h0=0.02, Ls=10.0, margin=10.0):
        if hx is None: hx = 0.5 if s < 25 else 1.5        # coarser x1 elements for long dips (check in out/hx_check.txt)
        (tL, tS), xS, xL, (sigf, Df, Bf) = uniform_states(setname, dT)
        self.H0, self.s, self.p, self.Ls, self.dT = H0, s, p, Ls, dT
        self.sig_flat = sigf; self.s0 = sigf[0, 0]; self.xS, self.xL = xS, xL
        Q = [F.qmat(t, CL)[0] for t in (tL, tS)]; self.Q = Q
        J0 = [flux0(t, xS, dT) for t in (tL, tS)]; self.J0 = J0
        aL = np.linalg.solve(Q[0][1, 1], -J0[0][1]); self.aL = aL       # flat solution: w' = aL * x2 in the layer
        xg, w, D = F.gll(p); self.xg = xg; n1 = p+1; nf = 5
        a = s/2; W = a + margin
        xe = seg_edges(-W, W, hx, [-a, a], h0)
        # vertical reference mesh: layer [-1, 0], substrate [0, Ls]
        eL = seg_edges(-1, 0, 0.5, [0.0], h0)
        eS = [0.0]; step = h0
        while eS[-1] + step < Ls: eS.append(eS[-1]+step); step = min(step*2.0, 2.0)
        eS = np.r_[eS, Ls]; ye = np.r_[eL, eS[1:]]
        self.xe, self.ye = xe, ye; self.mat = np.array([0]*(len(eL)-1) + [1]*(len(eS)-1))
        nodes = lambda ed: np.concatenate([ed[:1]] + [ed[i] + (xg[1:]+1)/2*(ed[i+1]-ed[i]) for i in range(len(ed)-1)])
        X1, Y = nodes(xe), nodes(ye); NX, NY = len(X1), len(Y); self.NX, self.NY = NX, NY
        d = self.depth(X1)
        X2 = np.where(Y[None, :] <= 0, -1 + (Y[None, :]+1)*(1+d[:, None]), d[:, None] + Y[None, :]*((Ls - d[:, None])/Ls))
        Dxi = np.kron(D, np.eye(n1)); Deta = np.kron(np.eye(n1), D); Wq = np.kron(w, w)
        self.Dxi, self.Deta = Dxi, Deta
        a_ = np.repeat(np.arange(n1), n1); b_ = np.tile(np.arange(n1), n1)
        N = NX*NY*nf; rows, cols, vals = [], [], []; rhs = np.zeros(N)
        for ex in range(len(xe)-1):
            J1 = (xe[ex+1]-xe[ex])/2
            for ey in range(len(ye)-1):
                m = self.mat[ey]
                G1, G2, det = self._grad(X2[ex*p:ex*p+n1, ey*p:ey*p+n1].ravel(), J1); wd = Wq*det; G = (G1, G2)
                Ke = np.zeros((n1*n1, nf, n1*n1, nf))
                for i in range(2):
                    for j in range(2):
                        Ke += (G[i].T @ (wd[:, None]*G[j]))[:, None, :, None]*Q[m][i, j][None, :, None, :]
                node = (ex*p + a_)*NY + (ey*p + b_); dof = (node[:, None]*nf + np.arange(nf)).ravel()
                rows.append(np.repeat(dof, len(dof))); cols.append(np.tile(dof, len(dof))); vals.append(Ke.ravel())
                np.add.at(rhs, dof, -(np.outer(G1.T @ wd, J0[m][0]) + np.outer(G2.T @ wd, J0[m][1])).ravel())
        A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
        U = np.zeros((NX, NY, nf)); fix = np.zeros((NX, NY, nf), bool)
        fix[:, NY-1, :] = True; fix[0] = True; fix[NX-1] = True
        for I in (0, NX-1):
            U[I] = np.where((Y <= 0)[:, None], Y[:, None]*aL[None, :], 0.0)
        fix = fix.ravel(); u = U.ravel(); free = ~fix
        u[free] = spla.splu(A[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.001, options=dict(SymmetricMode=True)).solve((rhs - A @ (u*fix))[free])
        U = u.reshape(NX, NY, nf); self.U = U
        # element-wise total flux at the element nodes (first three components = stress / c0)
        S = np.zeros((len(xe)-1, len(ye)-1, n1, n1, 2, nf))
        for ex in range(len(xe)-1):
            J1 = (xe[ex+1]-xe[ex])/2
            for ey in range(len(ye)-1):
                m = self.mat[ey]
                G1, G2, _ = self._grad(X2[ex*p:ex*p+n1, ey*p:ey*p+n1].ravel(), J1)
                Ue = U[ex*p:ex*p+n1, ey*p:ey*p+n1].reshape(n1*n1, nf)
                Jf = J0[m][None] + np.einsum("apq,nq->nap", Q[m][:, 0], G1 @ Ue) + np.einsum("apq,nq->nap", Q[m][:, 1], G2 @ Ue)
                S[ex, ey] = Jf.reshape(n1, n1, 2, nf)
        self.S = S

    def _grad(self, x2, J1):
        xxi = self.Dxi @ x2; xeta = self.Deta @ x2
        return self.Dxi/J1 - (xxi/(J1*xeta))[:, None]*self.Deta, self.Deta/xeta[:, None], J1*xeta

    def depth(self, x1):
        return np.where(np.abs(x1) <= self.s/2 + 1e-14, self.H0*(1 - 4*x1**2/self.s**2), 0.0)

    def _lag(self, t):
        x = self.xg; L = np.ones((len(t), len(x)))
        for i in range(len(x)):
            for j in range(len(x)):
                if i != j: L[:, i] *= (t - x[j])/(x[i]-x[j])
        return L

    def stress(self, x1, x2, layer):
        """sigma_ab / c0 (a, b in 1,2) at points (x1, x2) of the given medium; returns s11, s12, s22."""
        x1 = np.ravel(x1); x2 = np.ravel(x2); d = self.depth(x1)
        y = (x2+1)/(1+d) - 1 if layer else (x2-d)*self.Ls/(self.Ls-d)
        ex = np.clip(np.searchsorted(self.xe, x1, side="right")-1, 0, len(self.xe)-2)
        lo, hi = (0, int((self.mat == 0).sum())-1) if layer else (int((self.mat == 0).sum()), len(self.ye)-2)
        ey = np.clip(np.searchsorted(self.ye, y, side="right")-1, lo, hi)
        t1 = 2*(x1-self.xe[ex])/(self.xe[ex+1]-self.xe[ex]) - 1
        t2 = 2*(y-self.ye[ey])/(self.ye[ey+1]-self.ye[ey]) - 1
        L1, L2 = self._lag(t1), self._lag(t2)
        v = np.einsum("qi,qj,qijap->qap", L1, L2, self.S[ex, ey])
        out = (v[:, 0, 0], v[:, 0, 1], v[:, 1, 1])
        far = np.abs(x1) >= self.xe[-1] - 1e-9
        if far.any(): raise ValueError("point outside static domain")
        return out
