"""Paper 2, robustness (docs/26, task B): does the two-dip rule hold for data set B of paper 1?
Prediction from ONE-DIP data only, written and committed before any two-dip run of set B.

Data set B (paper 1, Section "data", Table "mat"): PZT-4 layer constants measured at 20 C by Tang and Cao (Table I as
corrected by the erratum), on the same CoFe2O4 substrate, gamma = 45 deg, heat off.  The constants are taken exactly as
paper 1 builds them: wp5_closure/common6.tang_cao(20) with qm() (the paper-1 code, unchanged; table file
wp5_closure/tang_cao_tableI.csv).  Paper 1 uses the reference speed c_L and density of set A for both sets and expresses
widths of set B in the lambda0 of set A (1.078167 h for the lower pair), so the same is done here.

Operating frequency.  The M1 -> M2 (b1 -> b2) pair at the frequency of the set-B local optimum of paper 1, Table "opt"
(r = Omega / Omega0 = 1.0847, partner power 0.909 at s/lambda0 = 9.71); the exact r is read from
wp5_closure/out/ds2_x12.csv (TC20, level C).  Omega0 = 5.449107 (x12, set A).

Branch labels.  The paper-1 labels pb.lab come from the set-A dispersion map, so for set B they are replaced (in memory,
in this process only) by the index counted from the largest wavenumber (b0 = largest k), as in wp5_closure/dataset2.py,
where the MAC continuation from set A to set B showed that this index is the adiabatic identity of b1 and b2.

Width.  One-dip width scan s/lambda0 = 2-12 (step 0.25), first crossing of T_b1->b2 = 0.5 above s/lambda0 = 2, refined
by brentq and rounded to 3 decimals: the method of predict_B.case_extra (r = 0.95, docs/23).
Prediction.  predict_B.predict (M0 two-path closed form, M2f forward multimode, M2f+s), range 0-50 lambda0.
Run: python3 predict_setB.py -> out/robustness/prediction_setB.txt, prediction_setB.json, B_width_scan_setB.csv"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, datetime, numpy as np, pandas as pd
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import predict_B as B              # docs/23 one-dip machinery (OneDip, predict), unchanged
A = B.A; C = A.C
sys.path.insert(0, os.path.join(HERE, "..", "wp5_closure"))
import common6 as K                # paper-1 set-B constants (tang_cao, qm), unchanged
OUT = os.path.join(HERE, "out", "robustness"); os.makedirs(OUT, exist_ok=True)
DS2 = pd.read_csv(os.path.join(HERE, "..", "wp5_closure", "out", "ds2_x12.csv"))
R_B = float(DS2[(DS2.set == "TC20") & (DS2.level == "C")].iloc[0].r)
QB = K.qm(K.tang_cao(20))


def setB_problem():
    """reference (set A, x12) for Omega0 and lambda0; then the set-B layer operator for the rest of this process."""
    ref = C.Problem("x12", C.SCAN)
    assert C.QM is K.QM, "core.QM and common6.QM must be the same list"
    C.QM[0] = QB                                     # set B layer; substrate QM[1] unchanged
    pb = C.Problem(cfg=C.SCAN, Om=R_B * ref.Om, kt_ref=ref.kt_ref, b_inc=1)
    n = len(pb.fp)
    pb.lab_setA_map = dict(pb.lab)
    pb.lab = {i: f"b{n - 1 - q}" for q, i in enumerate(pb.fp)}     # index from the largest wavenumber
    return ref, pb


def material_lines(P):
    m = K.tang_cao(20); G = 1e9
    P("Set B layer constants as built by common6.tang_cao(20) (compare paper 1, Table 'mat', set B column):")
    P(f"  c11 {m['c11']/G:.2f}, c12 {m['c12']/G:.2f}, c13 {m['c13']/G:.2f}, c33 {m['c33']/G:.2f}, c44 {m['c44']/G:.2f}, c66 {m['c66']/G:.2f} GPa;"
      f" e31 {m['e31']}, e33 {m['e33']}, e15 {m['e15']} C/m2; eps11 {m['eps11']*1e9:.3f}, eps33 {m['eps33']*1e9:.3f} nF/m;"
      f" mu11 {m['mu11']*1e6:.1f}, mu33 {m['mu33']*1e6:.1f} uN/A2; rho {m['rho']}")


if __name__ == "__main__":
    L = []; js = {}
    def P(s=""): L.append(s); print(s, flush=True)
    stamp = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
    P(f"Task B prediction (docs/26), set B, from one-dip data only; written {stamp}, before any two-dip run of set B.")
    P("Branch paper2-robustness.  Partner power P = |t_b1->b2|^2 after two identical dips, g = edge-to-edge gap in lambda0.")
    material_lines(P)
    ref, pb = setB_problem()
    lab = [pb.lab[i] for i in pb.fp]
    P(f"Omega0 (x12, set A) {ref.Om:.6f}, lambda0 {1 / ref.kt_ref:.6f} h; r = {R_B:.6f} (set-B M1->M2 optimum of paper 1, Table 'opt');"
      f" Omega = {pb.Om:.6f}")
    P(f"trapped forward modes (index from the largest k): " + ", ".join(f"{pb.lab[i]} k h {pb.md.k[i].real:.6f}" for i in pb.fp))
    P(f"(paper-1 labels from the set-A map, not used: {[pb.lab_setA_map[i] for i in pb.fp]})")
    if "b1" not in lab or "b2" not in lab:
        P("b1 or b2 is not trapped at this frequency: task B stops here."); open(os.path.join(OUT, "prediction_setB.txt"), "w").write("\n".join(L) + "\n"); sys.exit()
    rows = []; prev = None; root = None
    for sl in np.round(np.arange(2.0, 12.0 + 1e-9, 0.25), 4):
        d = B.OneDip(pb, sl, "b1", "b2"); T = abs(d.t1[d.m, d.n])**2
        rad = 1 - (abs(d.t1[d.m])**2).sum() - (abs(d.r1[d.m])**2).sum(); rows.append((sl, T, rad))
        if prev is not None and root is None and (prev[1] - 0.5) * (T - 0.5) < 0:
            root = brentq(lambda x: abs((lambda dd: dd.t1[dd.m, dd.n])(B.OneDip(pb, x, "b1", "b2")))**2 - 0.5, prev[0], sl, xtol=1e-6)
        prev = (sl, T)
    with open(os.path.join(OUT, "B_width_scan_setB.csv"), "w") as fh:
        fh.write(f"# one-dip width scan, set B, M1 -> M2 (b1 -> b2), Omega {pb.Om:.6f} (r = {R_B:.6f}), H0/h 0.3, scan mesh\ns_over_lambda0,T_b1_b2,rad\n")
        for r in rows: fh.write(f"{r[0]:.4f},{r[1]:.9e},{r[2]:.9e}\n")
    P(f"width scan s/lambda0 2-12 (step 0.25): T_b1->b2 from {min(r[1] for r in rows):.4f} to {max(r[1] for r in rows):.4f}")
    if root is None:
        P("no crossing of T = 0.5 in s/lambda0 2-12: no usable half-conversion width; task B stops here.")
        open(os.path.join(OUT, "prediction_setB.txt"), "w").write("\n".join(L) + "\n"); sys.exit()
    sl = round(root, 3)
    P(f"first crossing of 0.5 at s/lambda0 = {root:.6f} (chosen width, rounded to {sl})")
    B.predict(P, js, "setB", B.OneDip(pb, sl, "b1", "b2"), (0.0, 50.0))
    js["setB"].update(r=R_B, written_utc=stamp, width_root=root, trapped=lab)
    P("""
What counts as failure (fixed before the sweep; the criteria of docs/23 section 7, as asked):
 M0 two-path against the SEM full-trace cascade M3 (sweep 0-50 lambda0, step 0.02 lambda0, extrema refined):
   C1 position of every predicted minimum within 0.5 lambda0 of an M3 minimum;
   C2 position of every predicted maximum within 1.5 lambda0 of an M3 maximum;
   C3 every matched M3 maximum value within 0.06 of the predicted M0 maximum value;
   C4 every M3 minimum in 0-50 lambda0 below 1e-2.
 The rule counts as holding for set B at this frequency if C1-C4 all pass.  Each criterion is reported pass or fail.
 Expected (not a pass mark): as for set A, the minima within 0.2 lambda0, the maxima within 0.6 lambda0, maximum values
 within 0.03, minima below 1e-3.  If a fourth trapped mode (b3) takes part, M0 may be off near g = 0; M2f covers it.
 M2f (forward multimode, all trapped modes) is judged against the same four criteria and reported beside M0.""")
    open(os.path.join(OUT, "prediction_setB.txt"), "w").write("\n".join(L) + "\n")
    json.dump(js, open(os.path.join(OUT, "prediction_setB.json"), "w"), indent=1)
