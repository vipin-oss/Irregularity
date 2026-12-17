"""Temperature pilot (docs/27_temperature_pilot.md on branch temp-sweep-pilot): shared set-up.

Layer: PZT-4, set B of paper 1 (Tang and Cao, Appl. Phys. Lett. 106, 052902 (2015), doi 10.1063/1.4907412, Table I
as corrected by the erratum, Appl. Phys. Lett. 106, 199901 (2015), doi 10.1063/1.4921128), now at every temperature
of the full corrected table (tang_cao_tableI_full_corrected.csv in this folder, 11 rows, 20-120 C, copied unchanged
from the owner's Drive file).  Assumed units, the same as wp5_closure/tang_cao_tableI.csv used by paper 1: c in
1e10 N/m2, e in C/m2, eps33 and eps11 as eps^S / eps0.  The 20 C and 120 C rows are checked below to be identical to
the paper-1 table.

The layer is built by the paper-1 function wp5_closure/common6.tang_cao (imported and called unchanged; only the table
it reads is swapped for the duration of the call).  So c66 = (c11 - c12)/2 at each T, density 7609.2 kg/m3,
mu11 = mu33 as in set A.  Not temperature dependent here (no data): substrate CoFe2O4 (all constants), layer density
and permeability, the reference speed c_L and density rho0 of set A used for the scaling, and lambda0 (set A, x12).
Heat is off in the scattering solver; temperature enters only through the layer constants of the table.
materials.py and common6.py are not changed."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "wp5_closure"))
sys.dont_write_bytecode = True
import numpy as np, pandas as pd
import common6 as K                         # paper-1 set-B construction (tang_cao, qm, layer), unchanged
C = sys.modules["core"]                     # wp4/core (Problem, solve, SCAN, FINE), unchanged

OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)
TABLE = os.path.join(HERE, "tang_cao_tableI_full_corrected.csv")
TABF = pd.read_csv(TABLE).set_index("T")
TEMPS = [int(t) for t in TABF.index]
COLS = ["c11", "c12", "c13", "c33", "c44", "e15", "e31", "e33", "eps33", "eps11"]
for _T in (20, 120):                         # the full table agrees with the table paper 1 reads
    assert all(TABF.loc[_T, c] == K.TAB.loc[_T, c] for c in COLS), f"row {_T} differs from wp5_closure table"

# Operating point of paper 1, set B, M1 -> M2 (Table 'opt', row 2): r = Omega/Omega0 and s/lambda0 as stored
DS2 = pd.read_csv(os.path.join(HERE, "..", "wp5_closure", "out", "ds2_x12.csv"))
_row = DS2[(DS2.set == "TC20") & (DS2.level == "C")].iloc[0]
R_B, S_B, P_B = float(_row.r), float(_row.s_over_lambda0), float(_row.value)
H0 = 0.3


def tang_cao_T(T):
    """layer dictionary at T (C), built by common6.tang_cao from the full corrected table."""
    old = K.TAB
    K.TAB = TABF
    try:
        return K.tang_cao(T)
    finally:
        K.TAB = old


_a, _b = tang_cao_T(20), K.tang_cao(20)
assert all((_a[k] == _b[k]) if not isinstance(_a[k], np.ndarray) else np.array_equal(_a[k], _b[k]) for k in _b)


def reference():
    """set A, x12: Omega0 and kt_ref (lambda0 = h / kt_ref)."""
    ref = C.Problem("x12", C.SCAN)
    return ref.Om, ref.kt_ref


def problem(T, Om, kt, cfg=None):
    """flat-guide modes and SEM machinery with the set-B layer at T.  The layer operator QM[0] is replaced for the
    whole process (as in paper2/predict_setB.py), so that later solves with this Problem use the same layer."""
    K.QM[0] = K.qm(tang_cao_T(T))
    pb = C.Problem(cfg=C.SCAN if cfg is None else cfg, Om=Om, kt_ref=kt, b_inc=1)
    pb.T = T
    return pb


def solve_T(pb, sl):
    """one-dip SEM solve (wp4/core.solve, parabola, H0/h = 0.3) with the layer of pb.T put back first."""
    K.QM[0] = K.qm(tang_cao_T(pb.T))
    return C.solve(pb, H0, sl)


def branch(pb):
    """trapped forward modes, index counted from the largest wavenumber (b0 = largest k), as in
    wp5_closure/dataset2.py: returns dict label -> mode index in pb.md."""
    n = len(pb.fp)
    return {f"b{n - 1 - q}": i for q, i in enumerate(pb.fp)}


def nearest_untrapped(pb):
    """forward mode closest to counting as trapped (smallest |Im k|/|Re k| among the forward modes that are not
    trapped, Re k > 0): (k, |Im k|/|Re k|, PML fraction).  Used only to show how close a further mode is."""
    md = pb.md
    cand = [i for i in np.where(md.fwd)[0] if i not in pb.fp and md.k[i].real > 0]
    i = min(cand, key=lambda j: abs(md.k[j].imag) / abs(md.k[j].real))
    return md.k[i], abs(md.k[i].imag) / abs(md.k[i].real), float(md.pmlfrac[i])
