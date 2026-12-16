"""Paper 2 follow-up, task A, step 2: where does the power outside the trapped modes go?  (N = 2, paper-1 structure)

Direct power accounting in the spirit of paper/programs/rad_chain.py (paper 1), applied to two identical dips.
Deficit = 1 - sum T - sum R over the trapped modes (the quantity "rad" of docs/22).  It is split into
  * power absorbed by the PML elements inside dip 1, inside the flat gap and inside dip 2, and
  * non-guided power flux through the two end planes (left: reflected flux not carried by trapped modes;
    right: transmitted flux not carried by trapped modes).
The two-dip field is the full-trace modal cascade (model M3 of docs/22, checked there against a direct global solve).

How each part is computed:
  * Junction amplitudes: one-dip full modal S-matrix Sd (A.dip_S of the mirrored dip block, as in docs/22) and the
    exact flat propagation; the forward amplitude at the right face of dip 1 solves (I - S_RR Pb S_LL Pf) a1 = S_RL e.
  * Flux through a plane: 0.5 Omega Im(W^H F) with W = Wf a + Wb b, F = Ff a + Fb b (all modes), as in rad_chain.py.
  * PML absorption in a dip: the dip is rebuilt as an unmirrored chain of element columns (prefix Schur matrices kept);
    the nodal fields on the interior column faces follow from the end-face fields by back-substitution, the interior
    nodes of each column from its own interior solve, and the absorbed power is -0.5 Omega Im(w^H A_pml w) with A_pml
    the column matrix assembled with all non-PML material set to zero (as rad_chain.py).  This is independent of the
    flux evaluation; flux in - flux out - absorbed ("closure") checks the bookkeeping.
  * PML absorption in the flat gap: the same bilinear form integrated analytically in x1 over the modal field
    w(x1) = sum_j c_j W_j exp(i k_j x1) with the PML-only SAFE matrices; checked against the flux difference.
Material set A, scan mesh of paper 1 unless a cfg is given (substrate study).  wp4/core.py is imported, not edited."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, copy, numpy as np, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A
C = A.C; F = A.F; RS = C.RS; QM = C.QM
A.SL_HALF = 5.0
OUTF = os.path.join(HERE, "out", "followup"); os.makedirs(OUTF, exist_ok=True)
_ZERO_IDX = None

def zero_index():
    """material index of an all-zero material (appended once to the shared QM list; only used by PML-only meshes)."""
    global _ZERO_IDX
    if _ZERO_IDX is None:
        Q, M = QM[0]; QM.append((0 * Q, 0 * M)); _ZERO_IDX = len(QM) - 1
    return _ZERO_IDX

def cfg_Ls(Ls):
    """scan mesh with substrate depth Ls, PML depth 2 Ls / 3 and the element sizes of the scan mesh (Ls 3: nS 4, nP 3)."""
    return dict(C.SCAN, Ls=float(Ls), nS=int(round(4 * Ls / 3)), Lp=2.0 * Ls / 3, nP=int(round(Ls)))

class Case:
    def __init__(self, name, cfg=None, accounting=True):
        saved = dict(C.SCAN)
        if cfg is not None: C.SCAN.clear(); C.SCAN.update(cfg)
        try:
            self.pb, self.sl, self.inc, self.par = A.case(name)
        finally:
            C.SCAN.clear(); C.SCAN.update(saved)
        pb = self.pb; md = pb.md; self.name = name
        self.s = self.sl / pb.kt_ref; self.lam0 = 1 / pb.kt_ref; self.Om = pb.Om; self.nb = pb.nb
        self.N = len(pb.fi); self.kf, self.kb = A.kf_kb(pb)
        self.lab = [pb.lab[i] for i in pb.fp]
        self.ftr, self.btr = A.trapped_idx(pb)                       # trapped positions in fi / bi
        self.Zmir = A.dip_Z(pb, self.s)
        self.Sd = A.dip_S(pb, self.Zmir)
        self.jinc = self.ftr[self.inc]; self.Pinc = md.P[pb.fi[self.jinc]]
        self.Pf = md.P[np.array(pb.fi)]; self.Pb = md.P[np.array(pb.bi)]
        if accounting: self._chain(); self._pml_safe()

    # ------------------------------------------------------------------ dip chain for the back-substitution
    def _chain(self):
        pb = self.pb; s = self.s
        self.edges = A.dip_edges(pb, s, 0.0); self.depth = A.depth_fun([s / 2], s)
        self.cols = list(zip(self.edges[:-1], self.edges[1:]))
        self.Zc, self.pref = [], []; Z = None
        for xa, xb in self.cols:
            Zk = pb.column_schur(xa, xb, self.depth); self.Zc.append(Zk)
            Z = Zk if Z is None else F.cascade([Z, Zk]); self.pref.append(Z)
        self.Zfull = Z
        self.mirror_diff = float(np.abs(self.Zfull - self.Zmir).max() / np.abs(self.Zmir).max())
        zi = zero_index()
        m2 = RS.mesh_of(pb.cfg); m2.mat = np.where(m2.pml, pb.mesh.mat, zi)
        self.pb2 = copy.copy(pb); self.pb2.mesh = m2

    def _pml_safe(self):
        zi = zero_index(); m2 = RS.mesh_of(self.pb.cfg); m2.mat = np.where(m2.pml, self.pb.mesh.mat, zi)
        self.Kp = F.safe_matrices(m2, QM)[:4]

    # ------------------------------------------------------------------ cascade with interior amplitudes
    def amplitudes(self, g):
        """raw modal amplitudes for unit raw incidence in the incident trapped mode from the left.
        Returns e (incident), r (backward at left port), a1, b1 (forward / backward at the right face of dip 1),
        a2, c2 (forward / backward at the left face of dip 2), t (forward at the right port)."""
        N = self.N; S = self.Sd; LL, LR, RL, RR = S[:N, :N], S[:N, N:], S[N:, :N], S[N:, N:]
        Pf = np.exp(1j * self.kf * g); Pb = np.exp(-1j * self.kb * g)
        e = np.zeros(N, complex); e[self.jinc] = 1.0
        a1 = np.linalg.solve(np.eye(N) - RR @ (Pb[:, None] * LL) * Pf[None, :], RL @ e)
        a2 = Pf * a1; c2 = LL @ a2; b1 = Pb * c2
        r = LL @ e + LR @ b1; t = RL @ a2
        return dict(e=e, r=r, a1=a1, b1=b1, a2=a2, c2=c2, t=t)

    def flux(self, a, b):
        pb = self.pb; W = pb.Wf @ a + pb.Wb @ b; Fv = pb.Ff @ a + pb.Fb @ b
        return 0.5 * self.Om * np.imag(np.vdot(W, Fv)), W

    def trapped_powers(self, amp, keep=None):
        """T and R per trapped mode (flux-normalised) from raw amplitudes; keep = list of labels (default: all)."""
        T = np.abs(amp["t"][self.ftr])**2 * self.Pf[self.ftr] / self.Pinc
        R = np.abs(amp["r"][self.btr])**2 * np.abs(self.Pb[self.btr]) / self.Pinc
        if keep is not None:
            idx = [self.lab.index(b) for b in keep if b in self.lab]; return T[idx], R[idx]
        return T, R

    # ------------------------------------------------------------------ PML absorption
    def gap_absorption(self, a1, c2, g):
        """-0.5 Omega Im( integral over the gap of a_pml(w, w) ), analytic in x1.  Forward modes referred to the
        left gap plane (amplitude a1), backward modes to the right gap plane (amplitude c2)."""
        if g <= 0: return 0.0
        K11, K12, K22, Mm = self.Kp; K0 = K22 - self.Om**2 * Mm
        pb = self.pb
        # field w(x) = sum_j d_j W_j exp(i q_j (x - x0_j)): forward modes referred to x0 = 0 (amplitude a1), backward
        # modes to x0 = g (amplitude c2, taken from amplitudes()), so that no exponential grows inside [0, g]
        d = np.concatenate([a1, c2]); q = np.concatenate([self.kf, self.kb])
        x0 = np.concatenate([np.zeros(self.N), np.full(self.N, g)])
        keep = np.abs(d) > 1e-300; d, q, x0 = d[keep], q[keep], x0[keep]
        Wm = np.hstack([pb.Wf, pb.Wb])[:, keep] * d[None, :]
        Dm = Wm * (1j * q)[None, :]                         # x1-derivative coefficients
        G = (Dm.conj().T @ (K11 @ Dm) + Dm.conj().T @ (K12 @ Wm) + Wm.conj().T @ (K12.T @ Dm) + Wm.conj().T @ (K0 @ Wm))
        qc = q.conj()
        Dq = q[None, :] - qc[:, None]                       # row j (conjugated term), column l
        E0 = 1j * qc[:, None] * x0[:, None] - 1j * q[None, :] * x0[None, :]
        Eg = E0 + 1j * Dq * g
        small = np.abs(Dq) * g < 1e-8
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            I = np.where(small, g * np.exp(E0), (np.exp(Eg) - np.exp(E0)) / np.where(small, 1, 1j * Dq))
        return -0.5 * self.Om * np.imag(np.sum(G * I))

    def dip_absorption(self, uL, uR):
        """PML absorption in one dip for several end-face field pairs (columns of uL, uR: nb x nset)."""
        nb = self.nb; nc = len(self.cols); pb = self.pb
        faces = [None] * (nc + 1); faces[0] = uL; faces[nc] = uR
        for c in range(nc - 1, 0, -1):
            Z1 = self.pref[c - 1]; Z2 = self.Zc[c]
            faces[c] = -np.linalg.solve(Z1[nb:, nb:] + Z2[:nb, :nb], Z1[nb:, :nb] @ uL + Z2[:nb, nb:] @ faces[c + 1])
        bnd = np.concatenate([pb.L, pb.R]); Pabs = np.zeros(uL.shape[1])
        for c, (xa, xb) in enumerate(self.cols):
            Af = pb.column_matrix(xa, xb, self.depth); AI = Af[pb.I]
            wb = np.vstack([faces[c], faces[c + 1]])
            wi = -spla.splu(AI[:, pb.I].tocsc(), permc_spec="COLAMD").solve(AI[:, bnd] @ wb)
            w = np.zeros((pb.N, uL.shape[1]), complex); w[pb.L] = faces[c]; w[pb.R] = faces[c + 1]; w[pb.I] = wi
            Ap = self.pb2.column_matrix(xa, xb, self.depth)
            Pabs += -0.5 * self.Om * np.imag(np.sum(w.conj() * (Ap @ w), axis=0))
        return Pabs

    # ------------------------------------------------------------------ full balance at a list of gaps
    def balance(self, gaps, keep, slow_k):
        """gaps in units of h.  keep = trapped labels that count as 'kept' (b0..b2 for the lower pair).
        slow_k = reference wavenumber of the slow mode (the forward mode nearest to it is reported)."""
        js = int(np.argmin(np.abs(self.kf - slow_k)))
        res, UL, UR = [], [], []
        for g in gaps:
            a = self.amplitudes(g)
            phiL, WL = self.flux(a["e"], a["r"]); phi1, W1 = self.flux(a["a1"], a["b1"])
            phi2, W2 = self.flux(a["a2"], a["c2"]); phiR, WR = self.flux(a["t"], np.zeros(self.N))
            T, R = self.trapped_powers(a); Tk, Rk = self.trapped_powers(a, keep)
            gabs = self.gap_absorption(a["a1"], a["c2"], g)
            # diagonal (own) flux of every non-trapped forward mode at the right port, largest first
            nt = [j for j in range(self.N) if j not in self.ftr]
            own = np.abs(a["t"][nt])**2 * self.Pf[nt] / self.Pinc
            res.append(dict(g=g, phiL=phiL / self.Pinc, phi1=phi1 / self.Pinc, phi2=phi2 / self.Pinc, phiR=phiR / self.Pinc,
                            T=T, R=R, Tk=Tk, Rk=Rk, gap_abs=gabs / self.Pinc, a=a, slow=js,
                            slow_own=float(np.abs(a["t"][js])**2 * self.Pf[js] / self.Pinc),
                            own_top=sorted(zip(own, [self.kf[j] for j in nt]), key=lambda z: -z[0])[:4]))
            UL += [WL, W2]; UR += [W1, WR]
        Pd = self.dip_absorption(np.array(UL).T, np.array(UR).T) / self.Pinc
        for i, q in enumerate(res):
            q["dip1_abs"], q["dip2_abs"] = Pd[2 * i], Pd[2 * i + 1]
            q["deficit"] = 1 - q["T"].sum() - q["R"].sum()
            q["out_keep"] = 1 - q["Tk"].sum() - q["Rk"].sum()
            q["nong_R"] = q["phiR"] - q["T"].sum(); q["nong_L"] = 1 - q["phiL"] - q["R"].sum()
            q["pml"] = q["dip1_abs"] + q["gap_abs"] + q["dip2_abs"]
            q["direct"] = q["pml"] + q["nong_R"] + q["nong_L"]
            q["closure"] = q["direct"] - q["deficit"]
            q["c_dip1"] = q["phiL"] - q["phi1"] - q["dip1_abs"]; q["c_gap"] = q["phi1"] - q["phi2"] - q["gap_abs"]
            q["c_dip2"] = q["phi2"] - q["phiR"] - q["dip2_abs"]
        return res

    def downstream(self, amp, xs):
        """non-guided flux at distances xs (h) behind the right port (flat guide continued, PML of the model)."""
        out = []
        for x in xs:
            t = amp["t"] * np.exp(1j * self.kf * x)
            phi, _ = self.flux(t, np.zeros(self.N)); Ttr = (np.abs(t[self.ftr])**2 * self.Pf[self.ftr]).sum()
            out.append((phi - Ttr) / self.Pinc)
        return out
