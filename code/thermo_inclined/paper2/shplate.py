"""Paper 2, validation step: elastic scalar SH waves in a traction-free isotropic plate with one-sided linear
(trapezoidal) wall thinning.  Benchmark: Kubrusly et al., NDT&E Int. 101 (2019) 94-103, doi:10.1016/j.ndteint.2018.10.007.

What this module is.  It is the free-plate option of the WP3/WP4 scattering solver.  It reuses, unchanged,
fe2d.gll (GLL nodes, weights, derivative matrix), fe2d.Modes (all 2N SAFE modes, power-sign direction rule) and
fe2d.scatter (modal Dirichlet-to-Neumann ports, unit incident modes).  What is new is only what the coupled solver
cannot express: a single displacement field u_3 (the SH component, couplings e, h and the potentials phi, psi
switched off, gamma = 0), a free bottom surface (no clamp, no substrate, no PML) and a top surface that moves
(one-sided thinning, including the vertical step l = 0).  The existing files wp3/fe2d.py and wp4/core.py are not
modified, so with the option off the existing code path is exactly the one that produced the paper-1 results.
check_free_plate.py shows that, for a clamped bottom, the 1-D port matrices of this module give the same SH
wavenumbers as fe2d.safe_matrices applied to an isotropic strip (the existing code path).

Strong form (lengths in units of the plate thickness h, Omega = omega h / c_T, time factor exp(-i omega t)):
  d_1^2 u + d_2^2 u + Omega^2 u = 0 in the plate,  du/dn = 0 on both surfaces (traction free: sigma_n3 = 0).
Geometry: bottom surface x2 = 1 (flat), top surface x2 = t(x1) with t = 0 outside the defect and t = depth inside;
the defect starts at x1 = a, ramps linearly to t = depth over the taper length ell, stays flat, and ramps back over
ell to end at x1 = a + Ltot (Ltot includes both tapers, as in Kubrusly 2019, Fig. 2).
Ports: flat full-thickness plate at x1 = a - mL (left) and a + Ltot + mR (right)."""
import os, sys
import numpy as np, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "wp3"))
import fe2d as F

def graded(a, b, h, left=0, right=0, levels=0, q=0.3):
    """element edges on [a, b], target size h, with `levels` geometric refinement layers (ratio q) at the ends
    flagged left/right (corner refinement)."""
    if b - a < 1e-14: return np.array([a])
    n = max(1, int(np.ceil((b - a) / h - 1e-9))); e = list(np.linspace(a, b, n + 1))
    w = e[1] - e[0]
    if left and levels:
        ins = [a + w * q**m for m in range(levels, 0, -1)]; e = [e[0]] + ins + e[1:]
    if right and levels:
        w = e[-1] - e[-2]; ins = [b - w * q**m for m in range(1, levels + 1)]; e = e[:-1] + ins + [e[-1]]
    return np.array(sorted(set(np.round(e, 13))))

class Plate:
    """Spectral-element mesh of the thinned plate as a list of straight-sided quads with GLL nodes of order p.
    depth: thinning depth / h;  ell: taper length / h (0 = vertical step);  Ltot: defect length / h (with tapers).
    hx: target element width; ny: element rows over the full thickness; corner: (levels, q) geometric refinement
    towards the four kinks of the profile (in x1) and towards the top surface (in x2)."""
    def __init__(self, depth, ell, Ltot, p=8, hx=0.4, ny=3, mL=1.5, mR=1.5, corner=(3, 0.3), bottom="free", kind="trapezoid"):
        """kind='edge': a single thinning edge (thick plate -> taper -> semi-infinite thinned plate); Ltot unused."""
        assert 0 <= depth < 1 and ell >= 0 and (kind == "edge" or 2 * ell <= Ltot + 1e-12)
        self.depth, self.ell, self.Ltot, self.p, self.bottom, self.kind = depth, ell, Ltot, p, bottom, kind
        lev, q = corner; a = mL
        b = mL + Ltot if kind == "trapezoid" else np.inf
        self.a, self.b, self.xL, self.xR = a, b, 0.0, (b + mR if kind == "trapezoid" else a + ell + mR)
        self.xg, self.w, self.D = F.gll(p)
        if kind == "trapezoid":
            kinks = [a, a + ell, b - ell, b]
            segs = [(0.0, a), (a, a + ell), (a + ell, b - ell), (b - ell, b), (b, b + mR)]
        else:
            kinks = [a, a + ell]
            segs = [(0.0, a), (a, a + ell), (a + ell, a + ell + mR)]
        xe = [np.array([0.0])]
        for (s0, s1) in segs:
            if s1 - s0 > 1e-12:
                e = graded(s0, s1, hx, left=any(abs(s0 - k) < 1e-12 for k in kinks), right=any(abs(s1 - k) < 1e-12 for k in kinks), levels=lev, q=q)
                xe.append(e[1:])
        self.xe = np.concatenate(xe)
        quads = []
        if ell > 0 or depth == 0:
            # column mapping: rows at fixed fractions s of the local thickness 1 - t(x1), graded towards the top
            s = graded(0.0, 1.0, 1.0 / ny, left=1, levels=lev if depth > 0 else 0, q=q)
            t = self.top
            for i in range(len(self.xe) - 1):
                x0, x1 = self.xe[i], self.xe[i + 1]
                for j in range(len(s) - 1):
                    y = lambda x, sj: t(x) + sj * (1 - t(x))
                    quads.append(((x0, y(x0, s[j])), (x1, y(x1, s[j])), (x1, y(x1, s[j + 1])), (x0, y(x0, s[j + 1]))))
        else:
            # vertical step: two strata split at x2 = depth; the upper stratum exists only outside [a, b]
            nA = max(1, int(round(ny * depth))); nB = max(1, ny - nA)
            sA = graded(0.0, depth, depth / nA, left=1, right=1, levels=lev, q=q)
            sB = graded(depth, 1.0, (1 - depth) / nB, left=1, levels=lev, q=q)
            for i in range(len(self.xe) - 1):
                x0, x1 = self.xe[i], self.xe[i + 1]; inside = (x0 >= a - 1e-12) and (x1 <= b + 1e-12)
                rows = list(zip(sB[:-1], sB[1:])) if inside else list(zip(sA[:-1], sA[1:])) + list(zip(sB[:-1], sB[1:]))
                for (y0, y1) in rows: quads.append(((x0, y0), (x1, y0), (x1, y1), (x0, y1)))
        self.quads = quads; self._nodes()
    def top(self, x):
        a, b, l, d = self.a, self.b, self.ell, self.depth
        if l <= 0: return d if a - 1e-12 <= x <= b + 1e-12 else 0.0
        if x <= a or x >= b: return 0.0
        if x < a + l: return d * (x - a) / l
        if x > b - l: return d * (b - x) / l
        return d
    def _nodes(self):
        p, xg = self.p, self.xg; n1 = p + 1; key = {}; X = []; conn = []
        for (P0, P1, P2, P3) in self.quads:
            xi, eta = np.meshgrid(xg, xg, indexing="ij")          # node (a,b) -> a*n1 + b (xi along x1)
            N = [(1 - xi) * (1 - eta) / 4, (1 + xi) * (1 - eta) / 4, (1 + xi) * (1 + eta) / 4, (1 - xi) * (1 + eta) / 4]
            xx = sum(Ni * Pk[0] for Ni, Pk in zip(N, (P0, P1, P2, P3))).ravel()
            yy = sum(Ni * Pk[1] for Ni, Pk in zip(N, (P0, P1, P2, P3))).ravel()
            ids = []
            for u, v in zip(xx, yy):
                kk = (round(u, 9), round(v, 9))
                if kk not in key: key[kk] = len(X); X.append((u, v))
                ids.append(key[kk])
            conn.append((np.array(ids), xx, yy))
        self.X = np.array(X); self.conn = conn; self.nn = len(X)
        self.left = np.array(sorted(np.where(abs(self.X[:, 0] - self.xL) < 1e-9)[0], key=lambda i: self.X[i, 1]))
        self.right = np.array(sorted(np.where(abs(self.X[:, 0] - self.xR) < 1e-9)[0], key=lambda i: self.X[i, 1]))
        if self.kind == "trapezoid": assert len(self.left) == len(self.right)
        self.yport = self.X[self.left, 1]; self.yportR = self.X[self.right, 1]
    def assemble(self, Om):
        """K - Omega^2 M on all nodes (free surfaces: natural condition).  For bottom='clamped' the nodes on x2 = 1
        are removed (used only for the cross-check with fe2d)."""
        p = self.p; n1 = p + 1; D, w = self.D, self.w
        Dxi = np.kron(D, np.eye(n1)); Deta = np.kron(np.eye(n1), D); Wq = np.kron(w, w)
        rows, cols, vals = [], [], []
        for ids, xx, yy in self.conn:
            xxi, xet, yxi, yet = Dxi @ xx, Deta @ xx, Dxi @ yy, Deta @ yy
            det = xxi * yet - xet * yxi
            # physical gradients of all shape functions at all nodes
            G1 = (yet[:, None] * Dxi - yxi[:, None] * Deta) / det[:, None]
            G2 = (-xet[:, None] * Dxi + xxi[:, None] * Deta) / det[:, None]
            wd = Wq * det
            Ke = (G1.T * wd) @ G1 + (G2.T * wd) @ G2 - Om**2 * np.diag(wd)
            rows.append(np.repeat(ids, len(ids))); cols.append(np.tile(ids, len(ids))); vals.append(Ke.ravel())
        A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.nn, self.nn)).tocsr()
        if self.bottom == "clamped":
            keep = np.where(abs(self.X[:, 1] - 1) > 1e-9)[0]; new = -np.ones(self.nn, int); new[keep] = np.arange(len(keep))
            A = A[keep][:, keep]; L, R = new[self.left], new[self.right]; self.left_k, self.right_k = L[L >= 0], R[R >= 0]
        else:
            self.left_k, self.right_k = self.left, self.right
        return A
    def port_matrices(self, side="L"):
        """SAFE matrices of the flat port cross-section on exactly the port nodes of the 2-D mesh (same GLL edges)."""
        y = self.yport if side == "L" else self.yportR; p = self.p; n = len(y); D, w = self.D, self.w
        K11 = np.zeros((n, n)); K22 = np.zeros((n, n)); Mm = np.zeros((n, n))
        for e in range(0, n - 1, p):
            idx = np.arange(e, e + p + 1); J = (y[idx[-1]] - y[idx[0]]) / 2
            K11[np.ix_(idx, idx)] += np.diag(w * J); Mm[np.ix_(idx, idx)] += np.diag(w * J)
            K22[np.ix_(idx, idx)] += np.einsum("q,qi,qj->ij", w / J, D, D)
        keep = np.arange(n - 1) if self.bottom == "clamped" else np.arange(n)
        out = F.SafeMats(A[np.ix_(keep, keep)].astype(complex) for A in (K11, np.zeros((n, n)), K22, Mm)); out.pmlmask = None
        return out

class _Dip:
    """adapter so that fe2d.scatter can be used unchanged (it needs assemble(), left, right)."""
    def __init__(self, plate): self.plate = plate
    def assemble(self, Om):
        A = self.plate.assemble(Om); self.left, self.right = self.plate.left_k, self.plate.right_k; return A

def sh_label(md, i, tol=0.02, thick=1.0):
    """SH order n of a propagating plate mode from its wavenumber: k^2 = Omega^2 - (n pi / thick)^2 (free-free plate)."""
    kc = np.sqrt(max(md.Om**2 - md.k[i].real**2, 0.0)) * thick / np.pi; n = int(round(kc))
    return n if abs(kc - n) < tol * max(1, n) + 0.02 else None

def solve(plate, Om, inc=("L",)):
    """Scatter every propagating mode incident from the left (and right).  Returns modes, the order labels and,
    for each incidence, flux-normalised amplitudes r[n], t[n] (|.|^2 = power fraction) and the surface amplitude
    ratios Rs[n], Ts[n] = |u_3 of mode n at x2 = 0| / |u_3 of the incident mode at x2 = 0| (Kubrusly 2019 type,
    single frequency, no probe filter, no gating)."""
    md = F.Modes(plate.port_matrices(), Om)
    fp = [i for i in np.where(md.prop & md.fwd)[0]]; pr = md.pair(); bp = {i: pr[i] for i in fp}
    lab = {i: sh_label(md, i) for i in fp}
    out, info = F.scatter(_Dip(plate), md, Om, inc_left=fp if "L" in inc else (), inc_right=[bp[i] for i in fp] if "R" in inc else ())
    top = 0   # port node 0 is x2 = 0 (top surface)
    res = []
    for o in out:
        m = o["inc"]; Pm = abs(md.P[m]); u0 = md.W[top, m]
        if o["side"] == "L":
            fwd = {lab[i]: i for i in fp}; bwd = {lab[i]: bp[i] for i in fp}; refl_set, trans_set = bwd, fwd
        else:
            fwd = {lab[i]: bp[i] for i in fp}; bwd = {lab[i]: i for i in fp}; refl_set, trans_set = bwd, fwd
        r = {n: o["refl"][j] * np.sqrt(abs(md.P[j]) / Pm) for n, j in refl_set.items()}
        t = {n: o["trans"][j] * np.sqrt(abs(md.P[j]) / Pm) for n, j in trans_set.items()}
        Rs = {n: o["refl"][j] * md.W[top, j] / u0 for n, j in refl_set.items()}
        Ts = {n: o["trans"][j] * md.W[top, j] / u0 for n, j in trans_set.items()}
        labl = dict(lab); labl.update({bp[i]: lab[i] for i in fp})
        res.append(dict(side=o["side"], inc=labl[m], r=r, t=t, Rs=Rs, Ts=Ts))
    kn = {lab[i]: md.k[i].real for i in fp}
    return dict(modes=md, labels=lab, k=kn, res=res, ndof=info["ndof"])


def scatter2(A, L, R, mdL, mdR, inc_left=(), inc_right=()):
    """fe2d.scatter generalised to different port cross-sections (modes mdL on the left, mdR on the right).
    Same sign conventions and formulas as fe2d.scatter; with mdL = mdR it gives the same numbers."""
    import scipy.sparse.linalg as spla
    fL, fR = mdL.fwd, mdR.fwd
    WfL, WbL, FfL, FbL = mdL.W[:, fL], mdL.W[:, ~fL], mdL.F[:, fL], mdL.F[:, ~fL]
    WfR, WbR, FfR, FbR = mdR.W[:, fR], mdR.W[:, ~fR], mdR.F[:, fR], mdR.F[:, ~fR]
    WbLi, WfRi = np.linalg.inv(WbL), np.linalg.inv(WfR)
    DL = FbL @ WbLi; DR = FfR @ WfRi
    nl, nr = len(L), len(R)
    rr = np.concatenate([np.repeat(L, nl), np.repeat(R, nr)]); cc = np.concatenate([np.tile(L, nl), np.tile(R, nr)])
    Atot = (A + sp.coo_matrix((np.concatenate([DL.ravel(), -DR.ravel()]), (rr, cc)), shape=A.shape)).tocsc()
    lu = spla.splu(Atot)
    fiL, biR = np.where(fL)[0], np.where(~fR)[0]; biL, fiR = np.where(~fL)[0], np.where(fR)[0]
    GL = FfL - DL @ WfL; GR = FbR - DR @ WbR
    rhs = np.zeros((A.shape[0], len(inc_left) + len(inc_right)), complex)
    for c, m in enumerate(inc_left): rhs[L, c] = -GL[:, np.where(fiL == m)[0][0]]
    for c, m in enumerate(inc_right): rhs[R, len(inc_left) + c] = GR[:, np.where(biR == m)[0][0]]
    sol = lu.solve(rhs); out = []
    WfLi, WbRi = np.linalg.inv(WfL), np.linalg.inv(WbR)
    for c in range(rhs.shape[1]):
        WL, WR = sol[L, c], sol[R, c]
        if c < len(inc_left):
            j = np.where(fiL == inc_left[c])[0][0]
            out.append(dict(side="L", inc=inc_left[c], refl=dict(zip(biL, WbLi @ (WL - WfL[:, j]))), trans=dict(zip(fiR, WfRi @ WR))))
        else:
            j = np.where(biR == inc_right[c - len(inc_left)])[0][0]
            out.append(dict(side="R", inc=inc_right[c - len(inc_left)], refl=dict(zip(fiR, WfRi @ (WR - WbR[:, j]))), trans=dict(zip(biL, WbLi @ WL))))
    return out

def solve_edge(plate, Om):
    """Single thinning edge (plate.kind == 'edge').  Incidence of every propagating mode from the thick side (L) and
    from the thinned side (R).  Returns flux-normalised r, t and surface ratios Rs, Ts as in solve()."""
    A = plate.assemble(Om); L, R = plate.left_k, plate.right_k
    mdL = F.Modes(plate.port_matrices("L"), Om); mdR = F.Modes(plate.port_matrices("R"), Om)
    thR = plate.yportR[-1] - plate.yportR[0]
    fL = [i for i in np.where(mdL.prop & mdL.fwd)[0]]; fR = [i for i in np.where(mdR.prop & mdR.fwd)[0]]
    pL, pR = mdL.pair(), mdR.pair()
    labL = {i: sh_label(mdL, i) for i in fL}; labR = {i: sh_label(mdR, i, thick=thR) for i in fR}
    out = scatter2(A, L, R, mdL, mdR, inc_left=fL, inc_right=[pR[i] for i in fR])
    res = []
    for o in out:
        if o["side"] == "L":
            md_i, m = mdL, o["inc"]; lab_i = labL[m]
            refl = {labL[i]: pL[i] for i in fL}; mdr = mdL; trans = {labR[i]: i for i in fR}; mdt = mdR
        else:
            md_i, m = mdR, o["inc"]; lab_i = {pR[i]: labR[i] for i in fR}[m]
            refl = {labR[i]: i for i in fR}; mdr = mdR; trans = {labL[i]: pL[i] for i in fL}; mdt = mdL
        Pm = abs(md_i.P[m]); u0 = md_i.W[0, m]
        r = {n: o["refl"][j] * np.sqrt(abs(mdr.P[j]) / Pm) for n, j in refl.items()}
        t = {n: o["trans"][j] * np.sqrt(abs(mdt.P[j]) / Pm) for n, j in trans.items()}
        Rs = {n: o["refl"][j] * mdr.W[0, j] / u0 for n, j in refl.items()}
        Ts = {n: o["trans"][j] * mdt.W[0, j] / u0 for n, j in trans.items()}
        res.append(dict(side=o["side"], inc=lab_i, r=r, t=t, Rs=Rs, Ts=Ts))
    kL = {labL[i]: mdL.k[i].real for i in fL}; kR = {labR[i]: mdR.k[i].real for i in fR}
    return dict(res=res, kL=kL, kR=kR, ndof=A.shape[0])
