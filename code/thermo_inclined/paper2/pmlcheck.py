"""Step 3c: is the gap dependence of the radiated fraction a property of the structure or of the truncated substrate?

The full-trace cascade (M3) carries the field that dip 1 sends into the non-trapped flat-guide modes (evanescent and
PML-discretised substrate continuum) to dip 2.  These modes depend on the substrate depth Ls and the PML (Lp, beta),
so the M3 - M2 difference is checked here by repeating the low_half sweep with the substrate and PML made deeper.
The scan mesh of paper 1 (core.SCAN) is replaced in memory only; wp4/core.py is not edited.
Run: python3 pmlcheck.py -> out/array/pmlcheck.txt, out/array/pmlcheck.csv"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A, sweep2 as S
BASE = dict(A.C.SCAN)
CFGS = {"scan (Ls 3, Lp 2)": dict(BASE),
        "deep (Ls 6, Lp 4)": dict(BASE, Ls=6.0, nS=8, Lp=4.0, nP=6),
        "deep, beta 6": dict(BASE, Ls=6.0, nS=8, Lp=4.0, nP=6, beta=6.0)}
GL = np.round(np.arange(0, 20.0 + 1e-9, 0.05), 4)
L = []; cols = {}
def P(s): L.append(s); print(s, flush=True)
P("Step 3c: substrate / PML sensitivity of the two-dip results, case low_half (s/lambda0 = 5.0), g in lambda0.")
for key, cfg in CFGS.items():
    A.C.SCAN.clear(); A.C.SCAN.update(cfg)
    M = S.Models("low_half"); m, n = M.inc, M.par; lam0 = M.lam0
    one = abs(M.t1[m])**2; rad1 = 1 - one.sum() - (abs(M.r1[m])**2).sum()
    P(f"\n{key}: {len(M.pb.fi)} flat-guide modes; one dip T {np.round(one, 6).tolist()}, rad {rad1:.6f}")
    rows = [M.all(x * lam0) for x in GL]
    Pn3 = np.array([abs(o['M3'][0][n])**2 for o in rows]); Pn2 = np.array([abs(o['M2'][0][n])**2 for o in rows])
    rad3 = np.array([o['M3'][2] for o in rows]); rad2 = np.array([o['M2'][2] for o in rows])
    lab = [M.pb.lab[i] for i in M.pb.fp]; keep = [lab.index(b) for b in ("b0", "b1", "b2")]
    oth3 = np.array([1 - (abs(o['M3'][0][keep])**2).sum() - o['M3'][1] for o in rows])   # power not in b0, b1, b2 (forward or reflected)
    cols[key] = (Pn3, Pn2, rad3, rad2, oth3)
    P(f"  trapped modes {lab}; 'other' = 1 - T(b0, b1, b2) - R, i.e. power not in the three modes of the shallow model")
    for gx in (0.0, 1.0, 6.4, 14.3, 20.0):
        i = int(np.argmin(abs(GL - gx)))
        P(f"  g {GL[i]:6.2f}: P_n M3 {Pn3[i]:.6f}  M2 {Pn2[i]:.6f} | rad M3 {rad3[i]:.6f}  M2 {rad2[i]:.6f} | other M3 {oth3[i]:.6f}")
    P(f"  over 0-20 lambda0: rad M3 {rad3.min():.6f}-{rad3.max():.6f}; rad M2 {rad2.min():.6f}-{rad2.max():.6f}; "
      f"max |P_n M3 - P_n M2| {abs(Pn3 - Pn2).max():.2e}; other M3 {oth3.min():.6f}-{oth3.max():.6f}")
A.C.SCAN.clear(); A.C.SCAN.update(BASE)
k0 = list(cols)[0]
for k in list(cols)[1:]:
    d = [abs(a - b).max() for a, b in zip(cols[k], cols[k0])]
    P(f"\nmax difference '{k}' - '{k0}' over 0-20 lambda0: P_n M3 {d[0]:.2e}, P_n M2 {d[1]:.2e}, rad M3 {d[2]:.2e}, rad M2 {d[3]:.2e}, other M3 {d[4]:.2e}")
with open(os.path.join(A.OUT, "pmlcheck.csv"), "w") as fh:
    fh.write("g_over_lambda0," + ",".join(f"{q}_{k.split(' ')[0]}{'_b6' if 'beta' in k else ''}" for k in cols for q in ("Pn_M3", "Pn_M2", "rad_M3", "rad_M2", "other_M3")) + "\n")
    for i, x in enumerate(GL):
        fh.write(f"{x:.4f}," + ",".join(f"{c[i]:.9e}" for k in cols for c in cols[k]) + "\n")
open(os.path.join(A.OUT, "pmlcheck.txt"), "w").write("\n".join(L) + "\n")
