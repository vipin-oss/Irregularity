"""Step 3d: which non-trapped junction modes carry the difference between the trapped cascade (M2) and the full trace (M3)?

Junction modes are added to the trapped set in order of increasing decay Im(k) (slowest first); the partner amplitude
and the radiated fraction are compared with M3 at several gaps.  Diagnostic only; the composition is the same Redheffer
product as sweep2.sub_cascade.
Run: python3 junction_modes.py -> out/array/junction_modes.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A, sweep2 as S
L = []
def P(s): L.append(s); print(s, flush=True)
P("Step 3d: junction modes needed beyond the trapped set (M2 -> M3).  Gaps in lambda0; errors absolute against M3.")
for name, gaps in (("low_half", (0.1, 1.0, 6.3766, 14.3274, 30.0)), ("up", (0.1, 0.8649, 5.0877, 20.0, 60.0))):
    M = S.Models(name); pb = M.pb; m, n = M.inc, M.par; lam0 = M.lam0
    N = len(pb.fi); kf, kb = A.kf_kb(pb)
    fi, bi = list(M.fi), list(M.bi)
    rest = [j for j in range(N) if j not in fi]
    order = sorted(rest, key=lambda j: kf[j].imag)
    P(f"\n{name}: {N} junction modes, {len(fi)} trapped; slowest-decaying non-trapped forward modes (k h, decay length 1/Im k in lambda0):")
    P("  " + "; ".join(f"{kf[j].real:+.3f}{kf[j].imag:+.4f}i ({1 / kf[j].imag / lam0:.2f})" for j in order[:8]))
    # backward partner of each forward mode: same wavenumber with opposite sign
    def partner_b(j):
        return int(np.argmin(abs(kb + kf[j])))
    P("  K = number of added non-trapped modes;  |t_mn(K) - t_mn(M3)| / |rad(K) - rad(M3)| at g =" + ", ".join(f"{g:g}" for g in gaps))
    ref = {g: M.all(g * lam0) for g in gaps}
    for K in (0, 1, 2, 4, 8, 16, 32, 64, N - len(fi)):
        jf = fi + order[:K]; jb = bi + [partner_b(j) for j in order[:K]]
        line = []
        for g in gaps:
            Sx = S.sub_cascade(pb, M.Sd, g * lam0, jf, jb); t, r = A.flux(pb, Sx); q = A.summary(t, r)
            line.append(f"{abs(t[m, n] - ref[g]['M3'][0][n]):.1e}/{abs(q['rad'][m] - ref[g]['M3'][2]):.1e}")
        P(f"  K {K:4d}: " + "  ".join(line))
open(os.path.join(A.OUT, "junction_modes.txt"), "w").write("\n".join(L) + "\n")
