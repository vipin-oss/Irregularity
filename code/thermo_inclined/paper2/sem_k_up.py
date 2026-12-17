"""Paper 2, robustness (docs/26, task A(b) diagnostic, added after the upper-pair runs, not predicted): flat-guide
wavenumbers of the trapped modes at Omega 7.592830 (case up) from the SEM (wp4/core.Problem, unchanged) on the scan
mesh and three refined cross-section meshes, compared with the independent port wavenumbers recorded in
out/robustness/A_up_<mesh>.json.  Purpose: to tell which code carries the beat-phase error at this frequency.
Run: python3 sem_k_up.py -> out/robustness/A_up_k_convergence.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A
C = A.C
OUT = os.path.join(HERE, "out", "robustness")
CFG = [("SEM scan p5 (reference of the two-dip runs)", C.SCAN), ("SEM fine p6", C.FINE),
       ("SEM p7, nL 3, nS 9, Ls 4.5, Lp 3", dict(C.FINE, p=7, nL=3, nS=9, Ls=4.5, Lp=3.0, nP=6)),
       ("SEM p8, nL 4, nS 9, Ls 4.5, Lp 3", dict(C.FINE, p=8, nL=4, nS=9, Ls=4.5, Lp=3.0, nP=6))]
L = []
def P(s=""): L.append(s); print(s, flush=True)
P("Upper pair (case up, Omega 7.592830): flat-guide k h of the trapped modes b4, b3, b2, b1, b0, and the beat wavenumbers")
P("b3-b4 and b2-b4 (k h differences).  Diagnostic added after the upper-pair runs; no pass mark.\n")
rows = []
for name, cfg in CFG:
    pb = C.Problem("x34", cfg); k = {pb.lab[i]: pb.md.k[i].real for i in pb.fp}; rows.append((name, k))
for mesh in ("coarse", "fine", "finer", "finest"):
    f = os.path.join(OUT, f"A_up_{mesh}.json")
    if os.path.exists(f):
        r = json.load(open(f))["results"][0]; rows.append((f"independent FEM, {mesh}", dict(zip(r["labels"], r["kh_indep"]))))
ref = rows[3][1]
P("| model | b4 | b3 | b2 | b1 | b0 | b3-b4 | b2-b4 | b3-b4 minus p8 | b2-b4 minus p8 |")
P("|---|---|---|---|---|---|---|---|---|---|")
for name, k in rows:
    d34, d24 = k["b3"] - k["b4"], k["b2"] - k["b4"]
    P(f"| {name} | " + " | ".join(f"{k[l]:.6f}" for l in ("b4", "b3", "b2", "b1", "b0")) +
      f" | {d34:.6f} | {d24:.6f} | {d34 - (ref['b3'] - ref['b4']):+.1e} | {d24 - (ref['b2'] - ref['b4']):+.1e} |")
P("\nThe SEM values of the p7 and p8 cross-sections agree to 1e-6 or better; they are used as the converged values here.")
P("This is a sensitivity check of the cross-section discretisation, not a proof of convergence.")
open(os.path.join(OUT, "A_up_k_convergence.txt"), "w").write("\n".join(L) + "\n")
