"""Paper 2, array pilot, step 2: two identical parabolic interface dips (N = 2) in the paper-1 structure.

Structure, data and discretisation are those of paper 1 (material set A = PZT4_CLEVITE layer on CoFe2O4, gamma = 45 deg,
heat off, H0/h = 0.3, parabolic dip d(x1) = H0 (1 - 4 x1^2 / s^2)); the dip block is built by wp4/core.py
(Problem.column_matrix, column_schur, chain, mirror; mesh SCAN), imported and NOT modified.

Geometry.  Dip 1 occupies [-s/2, s/2] of its own coordinate, dip 2 starts a flat edge-to-edge gap g after dip 1 ends;
centre spacing L = s + g.  Reference planes: outer port planes at the outer dip edges (left edge of dip 1, right edge
of dip 2; no flat margin), junction planes at the inner dip edges.  The dip kinks are therefore exactly on the planes.
Modal basis and phases: the flat-guide modes of wp4 Problem (all 2N SAFE modes of the flat cross-section, PML included,
profile phase fixed by wp4: largest interface displacement component of each trapped mode real and positive).  Complex
amplitudes t_mn are flux-normalised (|t_mn|^2 = power fraction) and referred to the outer port planes.

Three calculations of the N = 2 array:
  (i)   direct : one sparse system of all element columns of [dip 1, gap, dip 2] assembled directly (both halves of
                 each dip assembled, no mirror), modal DtN ports at the two outer faces, sparse LU.
  (ii)  schur  : dip block condensed on its two faces (wp4 chain + mirror), flat block of length g condensed the same
                 way, joined by fe2d.cascade (nodal Schur composition), modal ports at the two outer faces.
                 (i) and (ii) are the same discrete system; their difference is rounding plus the mirror symmetry.
  (ii') modal  : full modal scattering matrix of one dip (all 2N flat-guide modes, PML modes included) composed with
                 the exact flat propagation exp(i k g) by the Redheffer star product (smat.star).  Differs from (ii)
                 only by the x1-discretisation of the flat gap.  Used for the gap sweeps.
  (iii) trapped: (ii') with only the trapped modes kept at the junction (forward and backward, complex amplitudes)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wp4"))
import core as C                       # paper-1 dip block (unchanged)
import fe2d as F                       # imported by core from wp3 (unchanged)
import smat
OUT = os.path.join(HERE, "out", "array"); os.makedirs(OUT, exist_ok=True)
H0 = 0.3

def case(name):
    """operating points.  inc / partner are positions in pb.fp (trapped forward modes sorted by Re k)."""
    if name == "low":        # M1 -> M2 local optimum of set A (WP5 freq_opt: r = 0.9096, s/lambda0 = 9.915)
        ref = C.Problem("x12", C.SCAN); pb = C.Problem(cfg=C.SCAN, Om=0.9096 * ref.Om, kt_ref=ref.kt_ref, b_inc=1)
        sl = 9.915
    elif name == "low_half":  # same frequency, a narrower dip with about half conversion (added case, see report)
        ref = C.Problem("x12", C.SCAN); pb = C.Problem(cfg=C.SCAN, Om=0.9096 * ref.Om, kt_ref=ref.kt_ref, b_inc=1)
        sl = SL_HALF
    elif name == "up":       # M3 -> M4 at Omega0 of the upper pair, s/lambda0 = 6.75 (paper 1, Fig. 13: 0.82)
        pb = C.Problem("x34", C.SCAN); sl = 6.75
    else: raise KeyError(name)
    lab = [pb.lab[i] for i in pb.fp]
    inc = lab.index("b1" if name.startswith("low") else "b3"); par = lab.index("b2" if name.startswith("low") else "b4")
    return pb, sl, inc, par
SL_HALF = None   # set by find_half() / read from out/array/half_width.txt

def depth_fun(centres, s):
    return lambda x: sum(C.parabola(x - c, H0, s) for c in centres)

def dip_edges(pb, s, x0=0.0):
    """element edges of one dip on [x0, x0 + s]: the left half exactly as wp4 half_edges (seg(-s/2, 0)), mirrored."""
    a = s / 2; n = max(1, int(np.ceil(a * pb.cfg["epu"] - 1e-9))); half = np.linspace(-a, 0.0, n + 1)
    e = np.concatenate([half, -half[::-1][1:]])
    return e + x0 + a

def gap_edges(pb, g, x0):
    n = max(1, int(np.ceil(g * pb.cfg["epu"] - 1e-9))); return np.linspace(x0, x0 + g, n + 1)

# ---------------------------------------------------------------- blocks
def dip_Z(pb, s):
    """nodal Schur matrix of one dip on [-s/2, s/2] (faces = dip edges), built as in wp4 solve: half chain + mirror."""
    a = s / 2; n = max(1, int(np.ceil(a * pb.cfg["epu"] - 1e-9))); edges = np.linspace(-a, 0.0, n + 1)
    Zh = pb.chain(edges, lambda x: C.parabola(x, H0, s), lambda xa, xb: False)
    return F.cascade([Zh, pb.mirror(Zh)])

def flat_Z(pb, g):
    e = gap_edges(pb, g, 0.0); return pb.chain(e, lambda x: 0 * x, lambda xa, xb: True)

def port_solve(pb, Z, inc_left=True, inc_right=False):
    """modal ports on both faces of a nodal block Z.  Returns full modal S (rows: [backward at L; forward at R],
    columns: [forward incident at L; backward incident at R]) with raw (unit-profile) amplitudes."""
    nb = pb.nb; N = len(pb.fi)
    Zt = Z.copy(); Zt[:nb, :nb] += pb.DL; Zt[nb:, nb:] -= pb.DR
    rhs = np.zeros((2 * nb, 2 * N), complex)
    rhs[:nb, :N] = -(pb.Ff - pb.DL @ pb.Wf)
    rhs[nb:, N:] = (pb.Fb - pb.DR @ pb.Wb)
    cols = (list(range(N)) if inc_left else []) + (list(range(N, 2 * N)) if inc_right else [])
    sol = np.linalg.solve(Zt, rhs[:, cols])
    S = np.full((2 * N, 2 * N), np.nan + 0j)
    for c_, c in enumerate(cols):
        uL, uR = sol[:nb, c_], sol[nb:, c_]
        if c < N:
            S[:N, c] = pb.Wbi @ (uL - pb.Wf[:, c]); S[N:, c] = pb.Wfi @ uR
        else:
            j = c - N; S[:N, c] = pb.Wbi @ uL; S[N:, c] = pb.Wfi @ (uR - pb.Wb[:, j])
    return S

def trapped_idx(pb):
    """positions of the trapped forward modes in pb.fi and of their backward partners in pb.bi, in pb.fp order."""
    return [pb.fi.index(m) for m in pb.fp], [pb.bi.index(b) for b in pb.bp]

def flux(pb, S):
    """flux-normalised trapped block for left incidence: t[m, n], r[m, n] (incident m, outgoing n; pb.fp order)."""
    fi, bi = trapped_idx(pb); N = len(pb.fi)
    Pf = np.abs(pb.md.P[pb.fp]); Pb = np.abs(pb.md.P[pb.bp])
    t = np.array([[S[N + fi[n], fi[m]] * np.sqrt(Pf[n] / Pf[m]) for n in range(len(fi))] for m in range(len(fi))])
    r = np.array([[S[bi[n], fi[m]] * np.sqrt(Pb[n] / Pf[m]) for n in range(len(fi))] for m in range(len(fi))])
    return t, r

def summary(t, r):
    T, R = np.abs(t)**2, np.abs(r)**2; return dict(t=t, r=r, T=T, R=R, rad=1 - T.sum(1) - R.sum(1))

# ---------------------------------------------------------------- the three calculations
def solve_direct(pb, s, g):
    """(i): global sparse system of [dip 1 | gap | dip 2], both dips assembled column by column (no mirror)."""
    e1 = dip_edges(pb, s, 0.0); eg = gap_edges(pb, g, s) if g > 0 else np.array([s]); e2 = dip_edges(pb, s, s + g)
    edges = np.sort(np.concatenate([e1, eg, e2]))
    edges = edges[np.concatenate([[True], np.diff(edges) > 1e-9])]   # merge coincident faces (round-off would leave
                                                                    # sliver elements of width ~1e-15)
    depth = depth_fun([s / 2, s + g + s / 2], s)
    p = pb.mesh.p; NY = pb.NY; NF = C.NF; nb = pb.nb; ne = len(edges) - 1; nlines = ne * p + 1
    loc = np.arange(pb.N); a_loc = loc // (NY * NF); rest = loc % (NY * NF); node = rest // NF
    free = node < NY - 1
    rows, cols, vals = [], [], []
    for e in range(ne):
        xa, xb = edges[e], edges[e + 1]
        flat = depth(np.linspace(xa, xb, 7)).max() == 0
        A = pb.column_matrix(xa, xb, (lambda x: 0 * x) if flat else depth).tocoo()
        ok = free[A.row] & free[A.col]
        gi = lambda i: (e * p + a_loc[i]) * nb + rest[i]
        rows.append(gi(A.row[ok])); cols.append(gi(A.col[ok])); vals.append(A.data[ok])
    Ntot = nlines * nb
    L = np.arange(nb); R = (nlines - 1) * nb + np.arange(nb)
    rr = np.concatenate([np.repeat(L, nb), np.repeat(R, nb)]); cc = np.concatenate([np.tile(L, nb), np.tile(R, nb)])
    vv = np.concatenate([pb.DL.ravel(), -pb.DR.ravel()])
    A = sp.coo_matrix((np.concatenate(vals + [vv]), (np.concatenate(rows + [rr]), np.concatenate(cols + [cc]))), shape=(Ntot, Ntot)).tocsc()
    N = len(pb.fi); fi, _ = trapped_idx(pb)
    rhs = np.zeros((Ntot, len(fi)), complex); rhs[L] = -(pb.Ff - pb.DL @ pb.Wf)[:, fi]
    t0 = time.time(); lu = spla.splu(A, permc_spec="COLAMD"); sol = lu.solve(rhs); tlu = time.time() - t0
    res = np.linalg.norm(rhs - A @ sol) / np.linalg.norm(rhs)
    S = np.full((2 * N, 2 * N), np.nan + 0j)
    for c_, c in enumerate(fi):
        S[:N, c] = pb.Wbi @ (sol[L, c_] - pb.Wf[:, c]); S[N:, c] = pb.Wfi @ sol[R, c_]
    return S, dict(ndof=Ntot, nnz_L=lu.L.nnz + lu.U.nnz, t_lu=tlu, ncols=ne, rel_residual=res, min_width=float(np.diff(edges).min()))

def solve_schur(pb, Zd, s, g):
    """(ii): nodal Schur cascade dip * flat(g) * dip."""
    Z = F.cascade([Zd, flat_Z(pb, g), Zd]) if g > 0 else F.cascade([Zd, Zd])
    return port_solve(pb, Z)

def dip_S(pb, Zd):
    """full modal S of one dip, both incidences (raw amplitudes, planes at the dip edges)."""
    return port_solve(pb, Zd, inc_left=True, inc_right=True)

def kf_kb(pb):
    return pb.md.k[np.array(pb.fi)], pb.md.k[np.array(pb.bi)]

def cascade_modal(pb, Sd, g, trapped=False, N_dips=2):
    """(ii') and (iii): Redheffer composition dip * flat(g) * dip [* flat(g) * dip ...]."""
    N = len(pb.fi); kf, kb = kf_kb(pb)
    if trapped:
        fi, bi = trapped_idx(pb)
        # keep all modes at the outer planes, only trapped modes at the junction planes
        SdL = _restrict_right(Sd, N, fi, bi)          # dip with full left plane, trapped right plane
        SdR = _restrict_left(Sd, N, fi, bi)           # dip with trapped left plane, full right plane
        SdM = _restrict_right(_restrict_left(Sd, N, fi, bi), len(fi), fi, bi)
        Sg = smat.flat(kf[fi], kb[bi], g); n = len(fi)
        S_, nL = smat.star(SdL, N, Sg, n)
        for _ in range(N_dips - 2):
            S_, nL = smat.star(S_, nL, SdM, n); S_, nL = smat.star(S_, nL, Sg, n)
        S_, nL = smat.star(S_, nL, SdR, n)
        return S_
    Sg = smat.flat(kf, kb, g)
    S_, nL = smat.star(Sd, N, Sg, N)
    for _ in range(N_dips - 2):
        S_, nL = smat.star(S_, nL, Sd, N); S_, nL = smat.star(S_, nL, Sg, N)
    S_, nL = smat.star(S_, nL, Sd, N)
    return S_

def _restrict_right(S, nL, fi, bi):
    """keep all modes on the left plane, only (fi forward, bi backward) on the right plane.
    Rows of the right plane are forward outgoing (fi); columns are backward incoming (bi)."""
    nR = S.shape[0] - nL
    rows = np.concatenate([np.arange(nL), nL + np.asarray(fi)]); cols = np.concatenate([np.arange(nL), nL + np.asarray(bi)])
    return S[np.ix_(rows, cols)]

def _restrict_left(S, nL, fi, bi):
    """keep only (bi backward outgoing rows, fi forward incoming columns) on the left plane, all on the right."""
    nR = S.shape[0] - nL
    rows = np.concatenate([np.asarray(bi), nL + np.arange(nR)]); cols = np.concatenate([np.asarray(fi), nL + np.arange(nR)])
    return S[np.ix_(rows, cols)]

def flux_trapped_planes(pb, S, outer_full=True):
    """flux-normalised t, r from a cascade S whose outer planes carry all modes (outer_full) in pb.fi / pb.bi order."""
    return flux(pb, S)
