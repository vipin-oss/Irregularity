"""Paper 2, independent check (docs/24), task C: docs/22 open question 1.

Step 1 of docs/22 (plate_cascade.py, free plate, scalar SH, taper angle 45 deg) found, at g = 0, a difference of about
9e-7 between the full-trace cascade (edge * flat(0) * mirrored edge) and the direct trapezoid solve for depth 25 % of h,
but 4e-13 for depth 75 %.  Both calculations solve the same equations, so a physical effect cannot by itself make them
differ: the difference can only come from the two discrete systems not being the same (mesh), from round-off, or from
a tolerance.

Hypothesis (written first in out/independent/prediction_C.txt).  shplate.graded() places the corner-refinement nodes at
the right end of a segment with the width of the last element AFTER the left-end refinement was inserted.  For a taper
shorter than hx (25 %: ell = 0.25 h < hx = 0.4 h, one element) the two ends of the taper are therefore refined
differently, and the right taper of the direct trapezoid mesh is not the mirror image of the left taper.  The cascade
uses the mirror image (smat.mirror).  So at 25 % the direct mesh and the cascade mesh differ near the kinks; at 75 %
(two elements per taper) they are mirror images.

Test.  The direct trapezoid is rebuilt with every segment right of the centre generated as the exact mirror image of
the corresponding left segment (shplate.graded called through a wrapper during the construction of that Plate only;
shplate.py itself is not changed).  If the hypothesis is right, the full cascade agrees with this mirror-symmetric
direct solve at g = 0 to round-off for 25 % as well.

Run: python3 step1_g0.py  -> out/independent/C_step1_g0.txt, .json"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shplate as S
import plate_cascade as PC
OUT = os.path.join(HERE, "out", "independent"); os.makedirs(OUT, exist_ok=True)
_graded = S.graded


def symmetric_plate(depth, ell, g):
    """direct trapezoid Plate whose x1 element edges right of the centre are the mirror image of those left of it."""
    Ltot = 2 * ell + g; centre = PC.ML + Ltot / 2
    def graded_mirror(a, b, h, left=0, right=0, levels=0, q=0.3):
        if a >= centre - 1e-12:
            e = _graded(2 * centre - b, 2 * centre - a, h, left=right, right=left, levels=levels, q=q)
            return np.array(sorted(set(np.round(2 * centre - e, 13))))
        return _graded(a, b, h, left=left, right=right, levels=levels, q=q)
    S.graded = graded_mirror
    try:
        pl = S.Plate(depth, ell, Ltot, kind="trapezoid", mL=PC.ML, mR=PC.MR, **PC.MESH)
    finally:
        S.graded = _graded
    return pl


def direct_from(pl, Om):
    A = pl.assemble(Om); bT = PC.Basis(pl.port_matrices("L"), Om); bR = PC.Basis(pl.port_matrices("R"), Om)
    assert np.allclose(bT.W, bR.W)
    return PC.full_S(A, pl.left_k, pl.right_k, bT, bR), bT


def asym(pl):
    c = PC.ML + pl.Ltot / 2; xe = pl.xe
    l = np.sort(c - xe[xe <= c + 1e-12]); r = np.sort(xe[xe >= c - 1e-12] - c)
    return float(np.abs(l - r).max()) if len(l) == len(r) else float("inf"), l, r


def diffs(Sa, Sb, bT):
    Fa, _ = PC.flux_norm(Sa, bT, bT); Fb, _ = PC.flux_norm(Sb, bT, bT); nT, npT = bT.N, bT.nprop
    sel = np.concatenate([np.arange(npT), nT + np.arange(npT)])
    a = Fa[np.ix_(sel, np.arange(npT))]; b = Fb[np.ix_(sel, np.arange(npT))]
    return float(np.abs(a - b).max()), float(np.abs(abs(a)**2 - abs(b)**2).max())


def main():
    L = []; js = {}
    def P(s=""):
        L.append(s); print(s, flush=True)
        open(os.path.join(OUT, "C_step1_g0.txt"), "w").write("\n".join(L) + "\n")
    P("Task C: docs/22 open question 1.  Free plate, scalar SH, taper 45 deg, mesh of plate_cascade.py (p 8, hx 0.4, ny 3, corner (3, 0.3)).")
    P("Max absolute difference of the flux-normalised complex t and r over the propagating thick-plate modes, and of the powers.")
    P("Prediction written first: out/independent/prediction_C.txt.\n")
    for depth in (0.25, 0.75):
        ell = depth / np.tan(np.radians(45.0))
        for fk in (270, 367, 450):
            Om = PC.Om_of(fk * 1e3); t0 = time.time()
            Se, bT, bt, pl_e = PC.edge_block(depth, ell, Om)
            for g in (0.0, 0.1, 1.0):
                Sf = PC.cascade(Se, bT, bt, g)
                Sd, bTd, _ = PC.trapezoid_direct(depth, ell, g, Om)
                pls = symmetric_plate(depth, ell, g); Ss, bTs = direct_from(pls, Om)
                assert np.allclose(bTs.W, bT.W) and np.allclose(bTd.W, bT.W)
                pl_o = S.Plate(depth, ell, 2 * ell + g, kind="trapezoid", mL=PC.ML, mR=PC.MR, **PC.MESH)
                ao, lo, ro = asym(pl_o); as_, _, _ = asym(pls)
                d_orig = diffs(Sf, Sd, bT); d_sym = diffs(Sf, Ss, bT); d_dd = diffs(Sd, Ss, bT)
                key = f"d{depth}_f{fk}_g{g}"
                js[key] = dict(depth=depth, f_kHz=fk, Omega=Om, g=g, full_vs_direct=d_orig, full_vs_direct_sym=d_sym,
                               direct_vs_direct_sym=d_dd, mesh_asym_orig=ao, mesh_asym_sym=as_,
                               n_edges_orig=int(len(pl_o.xe)), n_edges_sym=int(len(pls.xe)), inner_left=lo[:4].tolist(), inner_right=ro[:4].tolist())
                P(f"depth {depth:.2f} h, {fk} kHz (Omega {Om:.4f}), g {g:4.2f} h: full - direct |dt,dr| {d_orig[0]:.1e} (dP {d_orig[1]:.1e}); "
                  f"full - direct(mirror-symmetric mesh) {d_sym[0]:.1e} (dP {d_sym[1]:.1e}); direct - direct(sym) {d_dd[0]:.1e}; "
                  f"mesh asymmetry about the centre: original {ao:.1e}, rebuilt {as_:.1e}")
                if g == 0.0 and fk == 270:
                    P(f"   element edges nearest the centre, distance to the centre: left {np.round(lo[:4], 6).tolist()}, right {np.round(ro[:4], 6).tolist()}")
            P(f"   ({time.time() - t0:.0f} s)")
    json.dump(js, open(os.path.join(OUT, "C_step1_g0.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
