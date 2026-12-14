"""WP4-C: local-mode (coupled-mode) model, derived, not fitted.

In the mapped coordinates (x1, xi) used by the 2D solver (interface fixed at xi = 0) the semi-discrete system is
    y' = [H(d) + d'(x1) H1(d) + O(d'^2)] y ,   y = (W, F),  F = K11 W' + K12 W,
with H(d) the flat-guide operator of layer thickness 1 + d.  d' enters through d/dx1|x2 = d/dx1|xi - d' g d/dx2,
g = dx2/dd at fixed xi (g = 1 + xi in the layer, 1 - xi/Ls in the substrate, 0 in the PML):
    dK12 = -d' int N^T Q11 g dN ,   dK22 = -d' int g dN^T (Q12 + Q21) dN .
Expanding y = sum a_n Phi_n(d) over forward local modes and projecting with the reciprocity form
J(u,v) = W_u^T F_v - F_u^T W_v (mirror partner of mode n as the left vector) gives
    da_n/dx1 = i k_n a_n + d' sum_m C_nm(d) a_m ,   C_nm = J(Phi~_n, H1 Phi_m - dPhi_m/dd) / J(Phi~_n, Phi_n).
With (S W_n)^T F_n = i (S = mirror sign of u1), |a_n|^2 is the power fraction of a trapped mode.
In t = 2 x1 / s:  da/dt = i (s/2) K(d) a + (dd/dt) C(d) a,  d = H0 (1 - t^2): s enters only the phase.
Approximations: only the chosen forward modes (no backward waves, no continuum), terms O(d'^2) dropped."""
import numpy as np
from scipy.linalg import expm
from scipy.interpolate import CubicSpline
from core import *

class Local:
    def __init__(self, pb, H0, nd=41, delta=1e-5):
        self.pb, self.H0 = pb, H0
        cfg = pb.cfg; md = pb.md; self.S = pb.S
        start = list(pb.fp)
        prev = [self._norm(md.W[:, j], md.F[:, j]) for j in start]
        # phase of the reduced-model modes relative to the 2D-solver modes at d = 0
        self.c0 = np.array([np.vdot(md.W[:, j], p[0]) / np.vdot(md.W[:, j], md.W[:, j]) for j, p in zip(start, prev)])
        # Chebyshev-type grid in d, dense at both ends
        self.d = H0 * 0.5 * (1 - np.cos(np.pi * np.arange(nd) / (nd - 1)))
        K, C, self.minmac = [], [], 1.0
        self.gap_modes = None
        for i, d in enumerate(self.d):
            k, Ph, mats = self._modes(d, prev)
            _, Pp, _ = self._modes(d + delta, Ph)
            _, Pm, _ = self._modes(d - delta, Ph)
            dPh = [((a[0] - b[0]) / (2 * delta), (a[1] - b[1]) / (2 * delta)) for a, b in zip(Pp, Pm)]
            C.append(self._couple(d, k, Ph, dPh, mats)); K.append(k); prev = Ph
        self.K, self.C = np.array(K), np.array(C)
        self.kf, self.Cf = CubicSpline(self.d, self.K), CubicSpline(self.d, self.C)
        self.modes = [pb.lab[j] for j in pb.fp]

    def _norm(self, W, Fv):
        SW = self.S * W; c = np.sqrt(1j / (SW @ Fv))
        return (W * c, Fv * c)

    def _modes(self, d, prev):
        """trapped modes at depth d, matched to prev by displacement MAC, normalised, sign continuous."""
        pb = self.pb; mats = F.safe_matrices(RS.mesh_of(pb.cfg, dint=d), QM)
        md = F.Modes(mats, pb.Om); cand = RS.trapped(md)
        out, ks, used = [], [], []
        for W0, F0 in prev:
            macs = [RS.macw(W0, md.W[:, j]) if j not in used else -1 for j in cand]
            j = cand[int(np.argmax(macs))]; used.append(j); self.minmac = min(self.minmac, max(macs))
            W, Fv = self._norm(md.W[:, j], md.F[:, j])
            if np.vdot(W0, W).real < 0: W, Fv = -W, -Fv
            out.append((W, Fv)); ks.append(md.k[j].real)
        return np.array(ks), out, mats

    def _dK(self, d):
        """dK12, dK22 per unit d' (free nodes)."""
        mesh = RS.mesh_of(self.pb.cfg, dint=d); p = mesh.p; w, D = mesh.w, mesh.D; nn = mesh.nn
        G12 = np.zeros((nn * NF, nn * NF), complex); G22 = G12.copy()
        for e in range(mesh.ne):
            Q, _ = QM[mesh.mat[e]]; J = (mesh.edges[e + 1] - mesh.edges[e]) / 2
            idx = np.arange(e * p, e * p + p + 1); x2 = mesh.x[idx]
            if e < mesh.nL: g = (x2 + 1) / (1 + d)
            elif e < mesh.nL + mesh.nS: g = (mesh.Ls - x2) / (mesh.Ls - d)
            else: continue                                   # PML: nodes do not move
            dof = (idx[:, None] * NF + np.arange(NF)).ravel()
            k12 = -np.einsum("i,ij,ab->iajb", w * J * g, D / J, Q[0, 0])
            k22 = -np.einsum("q,qi,qj,ab->iajb", w * J * g, D / J, D / J, Q[0, 1] + Q[1, 0])
            s = (p + 1) * NF
            G12[np.ix_(dof, dof)] += k12.reshape(s, s); G22[np.ix_(dof, dof)] += k22.reshape(s, s)
        n = (nn - 1) * NF
        return G12[:n, :n], G22[:n, :n]

    def _couple(self, d, k, Ph, dPh, mats):
        K11, K12 = mats[0], mats[1]
        G12, G22 = self._dK(d); n = len(Ph); C = np.zeros((n, n), complex)
        for m in range(n):
            W = Ph[m][0]; Wx = 1j * k[m] * W
            hW = -np.linalg.solve(K11, G12 @ W)
            hF = G12.T @ Wx + K12.T @ hW + G22 @ W
            vW, vF = hW - dPh[m][0], hF - dPh[m][1]
            for a in range(n):
                Wt, Ft = self.S * Ph[a][0], -self.S * Ph[a][1]
                C[a, m] = (Wt @ vF - Ft @ vW) / (Wt @ Ph[a][1] - Ft @ Ph[a][0])
        return C

    def solve(self, sl, keep=None, nstep=None, history=False):
        """t[m, n] in the same convention as core.solve, using only the modes listed in keep (labels)."""
        idx = [self.modes.index(x) for x in (keep or self.modes)]
        s = sl / self.pb.kt_ref
        kmax = np.ptp(self.K[:, idx]) if len(idx) > 1 else 0
        N = nstep or int(max(600, 8 * s * (kmax + 0.3)))
        t = np.linspace(-1, 1, N + 1); tm = 0.5 * (t[1:] + t[:-1]); h = 2 / N
        d = self.H0 * (1 - tm**2); dd = -2 * self.H0 * tm * h
        K = self.kf(d)[:, idx]; C = self.Cf(d)[:, idx][:, :, idx]
        k_ref = self.K[0, idx]
        A = C * dd[:, None, None]
        r = np.arange(len(idx))
        A[:, r, r] += 1j * (s / 2) * h * K
        U = expm(A)
        Y = np.eye(len(idx), dtype=complex); hist = []
        for i in range(N):
            Y = U[i] @ Y
            if history: hist.append(Y.copy())
        phase = np.angle(self.c0[idx])
        t_ = np.array([[Y[n, m] * np.exp(1j * (phase[n] - phase[m])) * np.exp(-1j * (k_ref[m] + k_ref[n]) * s / 2)
                        for n in range(len(idx))] for m in range(len(idx))])
        out = dict(t=t_, T=np.abs(t_)**2, modes=[self.modes[i] for i in idx])
        if history: out["t_nodes"], out["hist"] = t[1:], np.array(hist)
        return out
