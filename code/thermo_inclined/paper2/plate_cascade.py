"""Paper 2, array pilot, step 1: cascade consistency in the free plate (scalar SH, no piezo coupling).

Compares, for a one-sided trapezoidal thinning (taper angle alpha, taper length ell = depth cot(alpha), flat thin
section of length g between the two kinks):
  (a) direct  : one spectral-element solve of the whole trapezoid (shplate.Plate, kind='trapezoid');
  (b) full    : cascade edge * flat(g) * mirrored edge with ALL 2N modes of the thin cross-section at the two
                junctions (propagating and evanescent), composed by the Redheffer star product (smat.star);
  (c) trapped : the same cascade with only the propagating modes of the thin section at the junctions
                (complex amplitudes kept, evanescent coupling dropped).
Reference planes.  Outer ports: flat thick plate at x1 = a - mL (left) and b + mR (right), as in the direct solve.
Junction planes: the two kinks x1 = a + ell and x1 = b - ell where the taper meets the flat thin section; the edge
block of (b, c) is meshed exactly as the corresponding part of the trapezoid (same element edges, same GLL order, same
corner refinement), so (a) and (b) differ only by the x1-discretisation of the flat thin section (SEM in (a), exact
modal propagation exp(i k g) in (b)).
Port phases.  Each cross-section has its own real modal basis (Basis): profile W_n of unit 2-norm, sign fixed by
W_n(top surface x2 = 0) > 0 (or, if that value is ~0, the largest entry > 0); the backward mode n has the same profile.
Amplitudes are referred to the plane of the port; flux-normalised amplitudes t, r (|t|^2 = power fraction) are
reported for the propagating modes.
Run: python3 plate_cascade.py [nproc]  ->  out/plate_cascade.csv, out/plate_cascade.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, time, numpy as np, scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shplate as S
import smat
OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)
H, CT = 8.0, 3111.0                      # mm, m/s (Kubrusly 2019 plate, only used to name the frequencies)
def Om_of(f): return 2 * np.pi * f * H * 1e-3 / CT
MESH = dict(p=8, hx=0.4, ny=3, corner=(3, 0.3))
ML = MR = 1.5

class Basis:
    """All 2N modes of a flat free-plate cross-section (scalar SH): K0 W = lambda^2 K11 W, lambda = i k, real symmetric.
    Columns 0..N-1 forward (propagating: k > 0, ordered by decreasing k = SH order; then evanescent, Im k > 0,
    by increasing Im k), columns N..2N-1 backward with the same profiles (k_b = -k_f).  Interface of fe2d.Modes
    (W, F, fwd, k, P, prop) so that shplate.scatter2 can be used unchanged."""
    def __init__(self, mats, Om):
        K11, K12, K22, Mm = [np.real(A) for A in mats]
        assert np.abs(K12).max() == 0
        mu, V = sla.eigh(K22 - Om**2 * Mm, K11)          # mu = lambda^2 = -k^2
        k = np.where(mu < 0, np.sqrt(np.abs(mu)) + 0j, 1j * np.sqrt(np.abs(mu)))
        order = np.lexsort((np.where(mu < 0, -k.real, k.imag), mu >= 0)); k, V = k[order], V[:, order]
        for j in range(V.shape[1]):
            v = V[:, j]; ref = v[0] if abs(v[0]) > 1e-8 * abs(v).max() else v[np.argmax(abs(v))]
            V[:, j] = v / np.linalg.norm(v) * np.sign(ref)
        n = len(k); self.N = n; self.nprop = int((mu < 0).sum())
        self.kf = k; self.k = np.concatenate([k, -k])
        self.W = np.hstack([V, V]).astype(complex)
        lam = 1j * self.k
        self.F = (lam[None, :] * (K11 @ self.W))
        self.P = 0.5 * Om * np.imag(np.sum(self.W.conj() * self.F, axis=0))
        self.fwd = np.arange(2 * n) < n
        self.prop = np.concatenate([np.arange(n) < self.nprop] * 2)
        self.Om = Om

def full_S(A, L, R, bL, bR):
    """full 2-port scattering matrix (raw modal amplitudes, all modes) of a mesh with ports L, R."""
    nL, nR = bL.N, bR.N
    out = S.scatter2(A, L, R, bL, bR, inc_left=list(range(nL)), inc_right=list(range(nR, 2 * nR)))
    Sm = np.zeros((nL + nR, nL + nR), complex)
    for c, o in enumerate(out):
        for j, v in o["refl" if o["side"] == "L" else "trans"].items():   # outgoing at L: backward modes of bL
            Sm[j - nL, c] = v
        for j, v in o["trans" if o["side"] == "L" else "refl"].items():   # outgoing at R: forward modes of bR
            Sm[nL + j, c] = v
    return Sm

def flux_norm(Sm, bL, bR):
    """|S|^2 -> power fractions for propagating modes: multiply by sqrt(|P_out| / |P_in|)."""
    PL = np.abs(bL.P[:bL.N]); PR = np.abs(bR.P[:bR.N]); P = np.concatenate([PL, PR])
    out = Sm.copy(); keep = np.concatenate([bL.prop[:bL.N], bR.prop[:bR.N]])
    out[np.ix_(keep, keep)] *= np.sqrt(P[keep][:, None] / P[keep][None, :])
    return out, keep

def edge_block(depth, ell, Om):
    pl = S.Plate(depth, ell, 0, kind="edge", mL=ML, mR=0.0, **MESH)
    A = pl.assemble(Om); bT = Basis(pl.port_matrices("L"), Om); bt = Basis(pl.port_matrices("R"), Om)
    return full_S(A, pl.left_k, pl.right_k, bT, bt), bT, bt, pl

def trapezoid_direct(depth, ell, g, Om):
    pl = S.Plate(depth, ell, 2 * ell + g, kind="trapezoid", mL=ML, mR=MR, **MESH)
    A = pl.assemble(Om); bT = Basis(pl.port_matrices("L"), Om); bR = Basis(pl.port_matrices("R"), Om)
    assert np.allclose(bT.W, bR.W)
    return full_S(A, pl.left_k, pl.right_k, bT, bR), bT, A.shape[0]

def cascade(Se, bT, bt, g, trapped=False):
    nT = bT.N
    if trapped:
        keep = np.arange(bt.nprop); Sa, na = smat.restrict(Se, nT, np.arange(nT), keep)
        kf = bt.kf[keep]
    else:
        Sa, na = Se, nT; kf = bt.kf
    Sb, nb = smat.mirror(Sa, na)
    Sg = smat.flat(kf, -kf, g)
    S1, n1 = smat.star(Sa, na, Sg, len(kf))
    S2, n2 = smat.star(S1, n1, Sb, len(kf))
    return S2

def job(args):
    depth, alpha, fk, gs = args; Om = Om_of(fk * 1e3); ell = depth / np.tan(np.radians(alpha)); t0 = time.time()
    Se, bT, bt, pl = edge_block(depth, ell, Om)
    rows = []
    for g in gs:
        Sd, bTd, ndof = trapezoid_direct(depth, ell, g, Om)
        assert np.allclose(bTd.W, bT.W) and np.allclose(bTd.kf, bT.kf)
        Sf = cascade(Se, bT, bt, g); St = cascade(Se, bT, bt, g, trapped=True)
        res = {}
        for tag, Sm in (("direct", Sd), ("full", Sf), ("trapped", St)):
            Fm, keep = flux_norm(Sm, bT, bT); res[tag] = Fm
        nT = bT.N; npT = bT.nprop
        # left incidence of each propagating thick mode m: t[m][n] = Fm[nT + n, m], r[m][n] = Fm[n, m]
        for m in range(npT):
            row = dict(depth=depth, alpha=alpha, f_kHz=fk, Omega=Om, ell=ell, g=g, g_over_lam0=g * Om / (2 * np.pi),
                       inc=m, n_thick=npT, n_thin=bt.nprop, kappa_thin=bt.kf[bt.nprop].imag if bt.N > bt.nprop else np.nan, ndof=ndof)
            for tag in ("direct", "full", "trapped"):
                Fm = res[tag]
                t = Fm[nT:nT + npT, m]; r = Fm[:npT, m]
                row[f"{tag}_t"] = t; row[f"{tag}_r"] = r
                row[f"{tag}_balance"] = np.sum(abs(t)**2) + np.sum(abs(r)**2) - 1
            for tag in ("full", "trapped"):
                row[f"{tag}_dt"] = np.abs(row[f"{tag}_t"] - row["direct_t"]).max()
                row[f"{tag}_dr"] = np.abs(row[f"{tag}_r"] - row["direct_r"]).max()
                row[f"{tag}_dP"] = max(np.abs(abs(row[f"{tag}_t"])**2 - abs(row["direct_t"])**2).max(),
                                       np.abs(abs(row[f"{tag}_r"])**2 - abs(row["direct_r"])**2).max())
            for k_ in ("t", "r"):
                row[f"trapped_vs_full_d{k_}"] = np.abs(row[f"trapped_{k_}"] - row[f"full_{k_}"]).max()
            rows.append(row)
    # fine scan of g for the threshold of the trapped-mode cascade (against the full-trace cascade, no direct solve)
    fine = []
    for g in GFINE:
        Ff, _ = flux_norm(cascade(Se, bT, bt, g), bT, bT); Ft, _ = flux_norm(cascade(Se, bT, bt, g, trapped=True), bT, bT)
        nT, npT = bT.N, bT.nprop; sel = np.concatenate([np.arange(npT), nT + np.arange(npT)])
        fine.append((g, np.abs(Ff[np.ix_(sel, np.arange(npT))] - Ft[np.ix_(sel, np.arange(npT))]).max()))
    thr = {}
    for tol in TOLS:
        bad = [g for g, e in fine if e >= tol]
        thr[tol] = (max(bad) + GSTEP) if bad else 0.0
    rows[0]["_fine"] = fine; rows[0]["_thr"] = thr
    rows[0]["_kappa"] = [bt.kf[j].imag for j in range(bt.nprop, min(bt.N, bt.nprop + 3))]
    return rows, time.time() - t0

GSTEP = 0.005
GFINE = np.round(np.arange(0, 4.0 + 1e-9, GSTEP), 6)
TOLS = (1e-2, 1e-3, 1e-4, 1e-5)
GS = [0.0, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0]
if __name__ == "__main__":
    from multiprocessing import Pool
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    jobs = [(d, 45.0, f, GS) for d in (0.25, 0.75) for f in (270, 367, 450)]
    t0 = time.time(); allrows = []
    with Pool(nproc) as pool:
        for rows, sec in pool.imap(job, jobs):
            allrows += rows; print(f"depth {rows[0]['depth']} f {rows[0]['f_kHz']} kHz: {sec:.0f} s", flush=True)
    import pickle
    pickle.dump(allrows, open(os.path.join(OUT, "plate_cascade.pkl"), "wb"))
    print(f"{len(allrows)} rows, {time.time() - t0:.0f} s")
