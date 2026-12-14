"""WP4 fast dip solver.

Same physics, vertical mesh, material data (PZT4_CLEVITE) and modal radiation condition as WP3 (fe2d.py, imported
unchanged).  Only the organisation of the linear algebra differs:
  * every x1 element column is assembled and condensed onto its two boundary node columns,
  * columns are chained by Schur elimination (fe2d.cascade),
  * only the half x1 < 0 is computed; the other half follows from the mirror symmetry x1 -> -x1 (u1 changes sign).
Lengths in units of h.  s = (s/lambda) / kt_inc, where s is the FULL dip width and lambda = h / kt_inc is the
wavelength of the incident mode (same convention as WP3)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "wp3"))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from common3 import header                    # noqa: F401  (also sets the wp1 path)
import fe2d as F
import run_scatter as RS                      # FREQ, QM, label, wkb_phase, trapped (WP3 definitions)

NF = F.NF
OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)
FREQ, QM = RS.FREQ, RS.QM
SCAN = dict(p=5, nL=2, nS=4, nP=3, Ls=3.0, Lp=2.0, beta=3.0, epu=2.0, margin=1.0)   # scan mesh
FINE = dict(RS.BASE)                                                                  # WP3 production mesh (p = 6)

def parabola(x1, H0, s):
    return np.where(np.abs(x1) <= s / 2 + 1e-14, H0 * (1 - 4 * x1**2 / s**2), 0.0)

def smoothed(delta):
    """C1 sensitivity profile: the two slope jumps at |x1| = s/2 are replaced by a quadratic blend of half-width
    delta (value and slope continuous).  The parabola is unchanged for |x1| <= s/2 - delta."""
    def prof(x1, H0, s):
        x = np.abs(x1); a = s / 2
        d = parabola(x1, H0, s)
        x0 = a - delta; f0 = H0 * (1 - x0**2 / a**2); g0 = -2 * H0 * x0 / a**2
        # quadratic with value f0, slope g0 at x0 and zero slope and value at x1 = x0 + w
        w = -2 * f0 / g0
        return np.where((x > x0) & (x < x0 + w), f0 + g0 * (x - x0) - g0 / (2 * w) * (x - x0)**2,
                        np.where(x >= x0 + w, 0.0, d))
    prof.support = lambda H0, s: s / 2 - delta + -2 * (H0 * (1 - (s/2 - delta)**2 / (s/2)**2)) / (-2 * H0 * (s/2 - delta) / (s/2)**2)
    return prof

class Problem:
    """Frequency + vertical mesh: flat-guide modes and element-column machinery."""
    def __init__(self, case=None, cfg=None, Om=None, kt_ref=None, b_inc=None):
        if case is not None:
            b_inc, kt_ref, c = FREQ[case]; Om = 2 * np.pi * kt_ref * c
        self.case, self.Om, self.kt_ref, self.b_inc = case, Om, kt_ref, b_inc
        self.cfg = dict(SCAN if cfg is None else cfg)
        self.mesh = RS.mesh_of(self.cfg)
        md = F.Modes(F.safe_matrices(self.mesh, QM), Om); self.md = md
        self.fp = RS.trapped(md); self.pr = md.pair(); self.bp = [self.pr[i] for i in self.fp]
        self.lab = {i: f"b{RS.label(md.k[i].real/(2*np.pi), Om/md.k[i].real)}" for i in self.fp}
        # deterministic eigenvector phase: largest displacement component at the interface node real positive
        iface = self.cfg["nL"] * self.cfg["p"]
        for i in self.fp:
            for j, mirror in ((i, 1), (self.pr[i], -1)):
                v = md.W[iface * NF:iface * NF + 3, j]; m = np.argmax(np.abs(v))
                ph = np.exp(-1j * np.angle(v[m])); md.W[:, j] *= ph; md.F[:, j] *= ph
        f = md.fwd
        self.Wf, self.Wb, self.Ff, self.Fb = md.W[:, f], md.W[:, ~f], md.F[:, f], md.F[:, ~f]
        self.Wbi, self.Wfi = np.linalg.inv(self.Wb), np.linalg.inv(self.Wf)
        self.DL, self.DR = self.Fb @ self.Wbi, self.Ff @ self.Wfi
        self.fi = list(np.where(f)[0]); self.bi = list(np.where(~f)[0])
        self._flat = {}
        self._prep()

    def _prep(self):
        mesh = self.mesh; p = mesh.p; n1 = p + 1; D = mesh.D; w = mesh.w
        self.Dxi = np.kron(D, np.eye(n1)); self.Deta = np.kron(np.eye(n1), D); self.Wq = np.kron(w, w)
        NY = mesh.nn; self.NY = NY
        N = n1 * NY * NF
        a_ = np.repeat(np.arange(n1), n1); b_ = np.tile(np.arange(n1), n1)
        rows, cols = [], []
        for ey in range(mesh.ne):
            node = a_ * NY + (ey * p + b_); dof = (node[:, None] * NF + np.arange(NF)).ravel()
            s_ = len(dof); rows.append(np.repeat(dof, s_)); cols.append(np.tile(dof, s_))
        self.rows, self.cols = np.concatenate(rows), np.concatenate(cols)
        col = np.arange((NY - 1) * NF)                          # free dofs of one node column (bottom clamped)
        self.L = col; self.R = p * NY * NF + col
        self.I = (np.arange(1, p)[:, None] * NY * NF + col).ravel()
        self.nb = len(col); self.N = N
        self.S = np.tile([-1.0, 1, 1, 1, 1], NY - 1)            # mirror x1 -> -x1

    def column_matrix(self, xa, xb, depth):
        """sparse matrix of one x1 element [xa, xb] (all vertical elements); depth(x1) = interface position."""
        mesh = self.mesh; p = mesh.p; n1 = p + 1; Om2 = self.Om**2
        J1 = (xb - xa) / 2; X1 = xa + (mesh.xg + 1) * J1; d = depth(X1)
        x0 = mesh.x; lay = x0 <= 0; sub = (x0 > 0) & (x0 <= mesh.Ls + 1e-14)
        X2 = np.tile(x0, (n1, 1))
        X2[:, lay] = -1 + (x0[lay] + 1)[None, :] * (1 + d[:, None])
        X2[:, sub] = d[:, None] + x0[sub][None, :] * ((mesh.Ls - d) / mesh.Ls)[:, None]
        vals = []
        for ey in range(mesh.ne):
            x2 = X2[:, ey * p:ey * p + n1].ravel()
            xxi = self.Dxi @ x2; xeta = self.Deta @ x2
            g = mesh.gamma(x2) if mesh.pml[ey] else 1.0
            G1 = self.Dxi / J1 - (xxi / (J1 * xeta))[:, None] * self.Deta
            G2 = self.Deta / (xeta * g)[:, None]
            wd = self.Wq * J1 * xeta * g
            Q, M = QM[mesh.mat[ey]]
            G = (G1, G2); n = n1 * n1
            Ke = np.zeros((n, NF, n, NF), complex)
            for a in range(2):
                for b in range(2):
                    Kab = G[a].T @ (wd[:, None] * G[b])
                    Ke += Kab[:, None, :, None] * Q[a, b][None, :, None, :]
            i = np.arange(n)
            for f_ in range(3):
                Ke[i, f_, i, f_] -= Om2 * wd * M[f_]
            vals.append(Ke.reshape(-1))
        return sp.csr_matrix((np.concatenate(vals), (self.rows, self.cols)), shape=(self.N, self.N))

    def column_schur(self, xa, xb, depth):
        A = self.column_matrix(xa, xb, depth)
        bnd = np.concatenate([self.L, self.R])
        AI = A[self.I]; Aii = AI[:, self.I].tocsc(); Aib = AI[:, bnd].toarray()
        AB = A[bnd]; Abi = AB[:, self.I]; Abb = AB[:, bnd].toarray()
        X = spla.splu(Aii, permc_spec="COLAMD").solve(Aib)
        return Abb - Abi @ X

    def chain(self, edges, depth, flat_test):
        Z = None
        for xa, xb in zip(edges[:-1], edges[1:]):
            if flat_test(xa, xb):
                key = round(xb - xa, 12)
                if key not in self._flat:
                    self._flat[key] = self.column_schur(0.0, key, lambda x: 0 * x)
                Zc = self._flat[key]
            else:
                Zc = self.column_schur(xa, xb, depth)
            Z = Zc if Z is None else F.cascade([Z, Zc])
        return Z

    def mirror(self, Z):
        nb = self.nb; S = np.concatenate([self.S, self.S])
        Zm = S[:, None] * Z * S[None, :]
        P = np.r_[nb:2 * nb, 0:nb]
        return Zm[np.ix_(P, P)]

def half_edges(s, cfg, half_support=None, grade=None):
    """element edges of the left half.  grade = (levels, ratio): geometric refinement towards x1 = -s/2."""
    a = s / 2 if half_support is None else half_support
    def seg(x, y):
        n = max(1, int(np.ceil((y - x) * cfg["epu"] - 1e-9))); return np.linspace(x, y, n + 1)
    e = np.concatenate([seg(-a - cfg["margin"], -a)[:-1], seg(-a, 0.0)])
    if grade:
        levels, ratio = grade; k = int(np.argmin(np.abs(e + s / 2)))
        add = []
        for j in (k - 1, k + 1):
            add += [e[k] + (e[j] - e[k]) * ratio**m for m in range(1, levels + 1)]
        e = np.unique(np.concatenate([e, add]))
    return e

def solve(pb, H0, sl, profile=parabola, grade=None, edges=None):
    """Scattering of every trapped mode incident from the left.  Returns dict of matrices over the trapped modes:
    t[m, n], r[m, n] = flux-normalised amplitudes (incident m, outgoing n), phases referred to the plane x1 = 0
    with the flat-guide wavenumbers, so that they do not depend on the margin."""
    s = sl / pb.kt_ref
    half = profile.support(H0, s) if hasattr(profile, "support") else s / 2
    if edges is None:
        edges = half_edges(s, pb.cfg, half_support=half, grade=grade)
    depth = lambda x: profile(x, H0, s)
    Zh = pb.chain(edges, depth, lambda xa, xb: H0 == 0 or xb <= -half + 1e-12)
    Z = F.cascade([Zh, pb.mirror(Zh)])
    nb = pb.nb; md = pb.md; fp = pb.fp
    Zt = Z.copy(); Zt[:nb, :nb] += pb.DL; Zt[nb:, nb:] -= pb.DR
    jj = [pb.fi.index(m) for m in fp]
    rhs = np.zeros((2 * nb, len(fp)), complex)
    rhs[:nb] = -(pb.Ff - pb.DL @ pb.Wf)[:, jj]
    sol = np.linalg.solve(Zt, rhs)
    aR = pb.Wfi @ sol[nb:]
    aL = pb.Wbi @ (sol[:nb] - pb.Wf[:, jj])
    half_len = -edges[0]
    k = md.k[fp]; P = np.abs(md.P[fp]); Pb = np.abs(md.P[pb.bp])
    t = np.array([[aR[pb.fi.index(n), c] * np.sqrt(P[j] / P[c]) * np.exp(-1j * (k[j] + k[c]) * half_len)
                   for j, n in enumerate(fp)] for c in range(len(fp))])
    r = np.array([[aL[pb.bi.index(n), c] * np.sqrt(Pb[j] / P[c]) for j, n in enumerate(pb.bp)] for c in range(len(fp))])
    T, R = np.abs(t)**2, np.abs(r)**2
    rad = 1 - T.sum(1) - R.sum(1)
    rec = np.abs(T - T.T).max()
    return dict(t=t, r=r, T=T, R=R, rad=rad, recip=rec, s=s, modes=[pb.lab[i] for i in fp], k=k)
