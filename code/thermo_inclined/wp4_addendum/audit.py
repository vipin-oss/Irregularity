"""Audit of wp4/reduced.py.  -> out/audit.txt
Exact semi-discrete system in mapped coordinates:  y' = [H(d) + d' H1(d) + d'^2 H2(d)] y,
  H2 y = (0, (G22b - G12^T K11^-1 G12) W),   G22b = int g^2 dN^T Q11 dN.
Variants of the local-mode model (same trapped basis):
  A  forward modes, H1             (= wp4/reduced.py)
  B  forward modes, H1 + H2
  C  forward + backward modes, H1 + H2
What remains between C and the 2D solution is the coupling outside the trapped span (continuum / radiation)
plus discretisation differences.  Measured errors, not proven bounds."""
from common_add import *
from scipy.linalg import expm
from scipy.interpolate import CubicSpline

class Full(Local):
    def __init__(self, pb, H0, nd=41, delta=1e-5):
        super().__init__(pb, H0, nd, delta)
        M = len(self.modes); S = pb.S
        prev = [self._norm(pb.md.W[:, j], pb.md.F[:, j]) for j in pb.fp]
        C1 = np.zeros((nd, 2*M, 2*M), complex); C2 = C1.copy(); self.gauge = 0.0; self.norm_def = 0.0
        for i, d in enumerate(self.d):
            k, Ph, mats = self._modes(d, prev)
            _, Pp, _ = self._modes(d + delta, Ph); _, Pm, _ = self._modes(d - delta, Ph)
            dPh = [((a[0]-b[0])/(2*delta), (a[1]-b[1])/(2*delta)) for a, b in zip(Pp, Pm)]
            K11, K12 = mats[0], mats[1]; G12, G22 = self._dK(d); G22b = self._dK2(d)
            # basis: forward modes then their mirror images (backward)
            X  = [(W, F_) for W, F_ in Ph] + [(S*W, -S*F_) for W, F_ in Ph]
            dX = dPh + [(S*a, -S*b) for a, b in dPh]
            lam = np.r_[1j*k, -1j*k]
            left = X[M:] + X[:M]                       # left vector for amplitude n: its mirror partner
            J = lambda u, v: u[0] @ v[1] - u[1] @ v[0]
            for n in range(2*M):
                self.norm_def = max(self.norm_def, abs(J(left[n], X[n]) - (2j if n < M else -2j)))
            V1, V2 = [], []
            for m in range(2*M):
                W = X[m][0]; hW = -np.linalg.solve(K11, G12 @ W)
                V1.append((hW - dX[m][0], G12.T @ (lam[m]*W) + K12.T @ hW + G22 @ W - dX[m][1]))
                V2.append((0*W, G22b @ W + G12.T @ hW))
            for n in range(2*M):
                den = J(left[n], X[n])
                for m in range(2*M):
                    C1[i, n, m] = J(left[n], V1[m]) / den; C2[i, n, m] = J(left[n], V2[m]) / den
            self.gauge = max(self.gauge, np.abs(np.diag(C1[i])).max())
            prev = Ph
        self.c1f, self.c2f = CubicSpline(self.d, C1), CubicSpline(self.d, C2)
        self.C1, self.C2 = C1, C2
    def _dK2(self, d):
        mesh = RS.mesh_of(self.pb.cfg, dint=d); p = mesh.p; w, D = mesh.w, mesh.D; nn = mesh.nn
        G = np.zeros((nn*NF, nn*NF), complex)
        for e in range(mesh.ne):
            Q, _ = QM[mesh.mat[e]]; J = (mesh.edges[e+1]-mesh.edges[e])/2
            idx = np.arange(e*p, e*p+p+1); x2 = mesh.x[idx]
            if e < mesh.nL: g = (x2+1)/(1+d)
            elif e < mesh.nL+mesh.nS: g = (mesh.Ls-x2)/(mesh.Ls-d)
            else: continue
            dof = (idx[:, None]*NF+np.arange(NF)).ravel()
            k = np.einsum("q,qi,qj,ab->iajb", w*J*g**2, D/J, D/J, Q[0, 0]); s = (p+1)*NF
            G[np.ix_(dof, dof)] += k.reshape(s, s)
        n = (nn-1)*NF
        return G[:n, :n]
    def run(self, sl, variant, N=None):
        """returns complex forward transmitted amplitudes (M x M, [incident, out], phases at x1=0) and reflected powers."""
        M = len(self.modes); s = sl/self.pb.kt_ref
        idx = np.arange(2*M) if variant == "C" else np.arange(M)
        N = N or int(max(2000, 25*s))
        x = np.linspace(-s/2, s/2, N+1); xm = 0.5*(x[1:]+x[:-1]); h = s/N
        d = self.H0*(1-4*xm**2/s**2); d1 = -8*self.H0*xm/s**2
        k = self.kf(d); A = self.c1f(d)*d1[:, None, None]
        if variant != "A": A = A + self.c2f(d)*(d1**2)[:, None, None]
        r = np.arange(2*M); A[:, r, r] += 1j*np.c_[k, -k]
        U = expm(A[:, idx][:, :, idx]*h)
        Y = np.eye(len(idx), dtype=complex)
        for i in range(N): Y = U[i] @ Y
        if variant == "C":
            Uaa, Uab, Uba, Ubb = Y[:M, :M], Y[:M, M:], Y[M:, :M], Y[M:, M:]
            refl = -np.linalg.solve(Ubb, Uba); trans = Uaa + Uab @ refl
        else:
            trans, refl = Y, np.zeros((M, M))
        ph = np.angle(self.c0); k0 = self.K[0]
        t = np.array([[trans[n, m]*np.exp(1j*(ph[n]-ph[m]))*np.exp(-1j*(k0[m]+k0[n])*s/2) for n in range(M)] for m in range(M)])
        return t, (np.abs(refl)**2).T

def main():
    P = Log("audit.txt", "audit of the coupled local-mode model; 2D reference = scan mesh p 5")
    cases = [("x12", 0.3, (3, 6.75, 13.5, 20, 57.75)), ("x34", 0.3, (3, 6.75, 14, 23, 45)),
             ("x34", 0.1, (3, 17, 50)), ("liu075", 0.3, (3, 12, 35))]
    for case, H0, widths in cases:
        pb = Problem(case, SCAN); L = Full(pb, H0); M = len(L.modes)
        i, j = L.modes.index(INC[case]), L.modes.index(PARTNER[case])
        off = lambda C: np.abs(C - np.einsum("nii->ni", C)[:, :, None]*np.eye(C.shape[1])).max()
        P(f"{case} H0 {H0}: modes {L.modes}; J-normalisation defect {L.norm_def:.1e}; max |diagonal of C1| (gauge) {L.gauge:.1e}; "
          f"max |C| forward-forward {off(L.C1[:, :M, :M]):.3f}, forward-backward {np.abs(L.C1[:, :M, M:]).max():.3f}; "
          f"max |C2| {np.abs(L.C2).max():.2f}; C1 forward block vs reduced.py {np.abs(L.C1[:, :M, :M]-L.C).max():.1e}")
        for sl in widths:
            o = solve(pb, H0, sl); assert o["modes"] == L.modes
            dmax = 4*H0/(sl/pb.kt_ref)
            line = f"  s/l {sl}: max|d'| {dmax:.3f}; 2D partner {o['T'][i, j]:.4f} radiated {o['rad'][i]:.4f} reflected {o['R'][i].sum():.1e}"
            for v in "ABC":
                t, R = L.run(sl, v)
                line += f" | {v}: amp err {np.abs(t[i]-o['t'][i]).max():.4f}, partner {abs(t[i, j])**2:.4f}"
                if v == "C": line += f", reflected {R[i].sum():.1e}, |1-T-R| {abs(1-(np.abs(t[i])**2).sum()-R[i].sum()):.1e}"
            P(line)
        t1, _ = L.run(widths[1], "C"); t2, _ = L.run(widths[1], "C", N=2*int(max(2000, 25*widths[1]/pb.kt_ref)))
        L2 = Full(pb, H0, nd=81); t3, _ = L2.run(widths[1], "C")
        P(f"  numerics of the model at s/l {widths[1]}: step halving {np.abs(t1-t2).max():.1e}; depth grid 41 -> 81 {np.abs(t1-t3).max():.1e}")

if __name__ == "__main__":
    main()
