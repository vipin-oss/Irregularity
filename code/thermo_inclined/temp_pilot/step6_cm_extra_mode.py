"""Temperature pilot, Step 6, Task 2(c) (docs/31_paper2_upper_checks.md): coupled-mode prediction of the upper-pair
partner power with the extra local branch b5 added to the retained set.

step6_localmodes.py finds that at the three upper best points (b3 -> b4, Omega0 of x34) a sixth branch, b5, is
trapped inside the dip for d/H above about 0.10 (scaling rule) or 0.106-0.112 (thickened-layer mesh), but not at the
ports.  Step 5 (step5_coupled_mode.py, P_all) retains only the five port branches b0-b4.

Model (paper-1 coupled local-mode model, wp4/reduced.Local, imported and NOT edited; step5 not edited):
  a_n' = i k_n(d) a_n + d'(x1) sum_m C_nm(d) a_m,   C_nm = J(Phi~_n, H1 Phi_m - dPhi_m/dd) / J(Phi~_n, Phi_n).
k_n(d) and C_nm(d) are computed with Local's own methods (_modes, _couple, _norm), on the thickened-layer mesh at the
port frequency, exactly as Local does for the five port modes.  New here (in this script only):
  * one grid in d is used for all modes: the 41 Chebyshev points of Local on [0, H0] plus 31 Chebyshev points on
    [d_s, H0], d_s = d_c + DS_OFF, where d_c is the depth at which the solver's trapped-mode test on the
    thickened-layer mesh first finds six trapped modes (bisection to 1e-6, from step6_localmodes logic);
  * the five port modes are tracked from d = 0 as in Local; for d >= d_s the sixth trapped mode (the one left after
    the five are matched by MAC) is b5, tracked by MAC from d_s to H0 with continuous sign;
  * integration over the dip (same steps and exponential midpoint rule as Local.solve): where d >= d_s the 6 x 6
    system is used; b5 enters with zero amplitude where the dip depth passes d_s, and whatever amplitude it has where
    the depth falls below d_s again on the far side is removed (counted as power outside the trapped port modes,
    since b5 does not exist at the ports).  Outside |d| >= d_s the 5 x 5 system is used.
Reported: P_5 (five port modes on this grid; check against step5 P_all), P_6 (with b5), |a_b5|^2 at the exit point,
P_6 - SEM next to P_5 - SEM.  Sensitivity: P_6 with d_s = d_c + 0.01 (later entry of b5).  The SEM values are read
from out/step4_best.csv, not solved again.

This is a model-level test of whether b5 changes the coupled-mode prediction; it is not a new full solve and it is
not an independent check.

Outputs (new files): out/step6_cm_extra_mode.csv, out/step6_cm_extra_mode_report.txt.
Run: python3 step6_cm_extra_mode.py   (3 worker processes)"""
import time
from multiprocessing import Pool
from common_t import *                   # single-thread BLAS before numpy/scipy are imported
from scipy.linalg import expm
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.join(HERE, "..", "wp4"))
from reduced import Local                # paper-1 coupled local-mode model, unchanged

F_CSV, F_REP = os.path.join(OUT, "step6_cm_extra_mode.csv"), os.path.join(OUT, "step6_cm_extra_mode_report.txt")
BEST = pd.read_csv(os.path.join(OUT, "step4_best.csv"))
S5 = pd.read_csv(os.path.join(OUT, "step5_coupled_mode.csv"))
DS_OFF, DS_OFF2 = 1e-3, 1e-2
NPROC = 3


def ntrap_dint(pb, d):
    md = C.F.Modes(C.F.safe_matrices(C.RS.mesh_of(pb.cfg, dint=d), C.QM), pb.Om)
    return len(C.RS.trapped(md))


def cutoff_dint(pb, n=5, lo=0.0, hi=0.3, tol=1e-6):
    assert ntrap_dint(pb, lo) <= n < ntrap_dint(pb, hi)
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if ntrap_dint(pb, m) > n: hi = m
        else: lo = m
    return hi


def cheb(a, b, n):
    return a + (b - a) * 0.5 * (1 - np.cos(np.pi * np.arange(n) / (n - 1)))


def modes6(L, d, prev5, prev6):
    """the five port modes matched to prev5 (Local._modes logic) and, if prev6 is not None or d is the entry depth,
    the sixth trapped mode.  Returns k (5 or 6), list of (W, F), mats, min MAC."""
    pb = L.pb; mats = C.F.safe_matrices(C.RS.mesh_of(pb.cfg, dint=d), C.QM)
    md = C.F.Modes(mats, pb.Om); cand = C.RS.trapped(md)
    out, ks, used, mm = [], [], [], 1.0
    prev = list(prev5) + ([prev6] if prev6 is not None else [])
    for W0, F0 in prev:
        macs = [C.RS.macw(W0, md.W[:, j]) if j not in used else -1 for j in cand]
        j = cand[int(np.argmax(macs))]; used.append(j); mm = min(mm, max(macs))
        W, Fv = L._norm(md.W[:, j], md.F[:, j])
        if np.vdot(W0, W).real < 0: W, Fv = -W, -Fv
        out.append((W, Fv)); ks.append(md.k[j].real)
    return ks, out, mats, mm, md, cand, used


def build(L, d_s, nd5=41, nd6=31, delta=1e-5):
    """k_n(d), C_nm(d) of the five port modes on [0, H0] and of six modes (b5 last) on [d_s, H0]."""
    pb = L.pb
    p0 = [L._norm(pb.md.W[:, j], pb.md.F[:, j]) for j in pb.fp]
    grid = np.unique(np.round(np.concatenate([cheb(0, H0, nd5), cheb(d_s, H0, nd6)]), 12))
    prev5, prev6 = p0, None
    K5, C5, K6, C6, d6, minmac = [], [], [], [], [], 1.0
    for d in grid:
        six = d >= d_s - 1e-12
        ks, Ph, mats, mm, md, cand, used = modes6(L, d, prev5, prev6)
        minmac = min(minmac, mm)
        if six and prev6 is None:                        # entry depth: b5 = the trapped mode left over
            rest = [j for j in cand if j not in used]
            assert len(rest) == 1, f"expected one extra trapped mode at d {d}, found {len(rest)}"
            j = rest[0]; W, Fv = L._norm(md.W[:, j], md.F[:, j])
            Ph.append((W, Fv)); ks.append(md.k[j].real)
        # derivatives with respect to d (central difference, same delta as Local)
        Pp = modes6(L, d + delta, Ph[:5], Ph[5] if six else None)[1]
        Pm = modes6(L, d - delta, Ph[:5], Ph[5] if six else None)[1]
        dPh = [((a[0] - b[0]) / (2 * delta), (a[1] - b[1]) / (2 * delta)) for a, b in zip(Pp, Pm)]
        Cm = L._couple(d, np.array(ks), Ph, dPh, mats)
        K5.append(ks[:5]); C5.append(Cm[:5, :5])
        if six:
            K6.append(ks); C6.append(Cm); d6.append(d); prev6 = Ph[5]
        prev5 = Ph[:5]
    K5, C5, K6, C6 = map(np.array, (K5, C5, K6, C6))
    return dict(g5=grid, K5=K5, C5=C5, g6=np.array(d6), K6=K6, C6=C6, minmac=minmac,
                k5f=CubicSpline(grid, K5), C5f=CubicSpline(grid, C5),
                k6f=CubicSpline(d6, K6), C6f=CubicSpline(d6, C6))


def integrate(B, sl, kt, i, j, d_s, six=True):
    """|a_j|^2 at the exit for unit input in mode i, and |a_b5|^2 just before b5 is removed."""
    s = sl / kt
    kmax = np.ptp(B["K6"] if six else B["K5"])
    N = int(max(600, 8 * s * (kmax + 0.3)))
    t = np.linspace(-1, 1, N + 1); tm = 0.5 * (t[1:] + t[:-1]); h = 2 / N
    y = np.zeros(6, complex); y[i] = 1.0; p5_exit = 0.0; inside_prev = False
    for q in range(N):
        d = H0 * (1 - tm[q]**2); dd = -2 * H0 * tm[q] * h
        inside = six and d >= d_s
        if inside:
            A = B["C6f"](d) * dd; A[np.diag_indices(6)] += 1j * (s / 2) * h * B["k6f"](d)
            y = expm(A) @ y
        else:
            if inside_prev:                               # b5 leaves the retained set here
                p5_exit = abs(y[5])**2; y[5] = 0.0
            A = B["C5f"](d) * dd; A[np.diag_indices(5)] += 1j * (s / 2) * h * B["k5f"](d)
            y[:5] = expm(A) @ y[:5]
        inside_prev = inside
    return float(abs(y[j])**2), float(p5_exit), float(np.sum(np.abs(y[:5])**2)), N


def point(args):
    T, r, sl, sem = args
    t0 = time.time()
    ref = C.Problem("x34", C.SCAN)
    pb = problem(T, r * ref.Om, ref.kt_ref)
    K.QM[0] = K.qm(tang_cao_T(T))
    lab = branch(pb); inv = {m: b for b, m in lab.items()}
    L = Local(pb, H0)                                      # unchanged: five port modes
    L.modes = [inv[m] for m in pb.fp]
    i, j = L.modes.index("b3"), L.modes.index("b4")     # indices in Local's order (pb.fp), not branch numbers
    p_all_local = float(L.solve(sl)["T"][i, j])            # as step5 P_all
    d_c = cutoff_dint(pb)
    res = dict(pair="up", T_C=T, r=r, s_over_lambda0=sl, P_sem=sem, P_all_step5=float(
        S5[(S5.pair == "up") & (S5.T_C == T)].P_all.iloc[0]), P_all_rerun=p_all_local, d_c_dint=d_c)
    for tag, off in (("", DS_OFF), ("_late", DS_OFF2)):
        d_s = d_c + off
        B = build(L, d_s)
        p5, _, g5, N = integrate(B, sl, pb.kt_ref, i, j, d_s, six=False)
        p6, pb5, g6, _ = integrate(B, sl, pb.kt_ref, i, j, d_s, six=True)
        dg = np.linspace(d_s, H0, 301)
        res.update({f"d_s{tag}": d_s, f"P_5{tag}": p5, f"P_6{tag}": p6, f"P_b5_exit{tag}": pb5,
                    f"trapped_sum_6{tag}": g6, f"Cmax_b4b5{tag}": float(np.abs(B["C6f"](dg)[:, 5, j]).max()),
                    f"Cmax_b3b5{tag}": float(np.abs(B["C6f"](dg)[:, 5, i]).max()),
                    f"minmac{tag}": B["minmac"], f"nstep{tag}": N})
        if tag == "":
            res["k_b5_centre_h"] = float(B["k6f"](H0)[5]); res["k_b4_centre_h"] = float(B["k6f"](H0)[j])
    res["dP_5"] = res["P_5"] - sem; res["dP_6"] = res["P_6"] - sem; res["dP_6_late"] = res["P_6_late"] - sem
    res["seconds"] = round(time.time() - t0, 1)
    return res


def main():
    up = BEST[BEST.pair == "up"]
    tasks = [(int(x.T_C), float(x.r_best), float(x.s_over_lambda0), float(x.partner)) for _, x in up.iterrows()]
    t0 = time.time()
    with Pool(NPROC) as pool:
        rows = pool.map(point, tasks)
    df = pd.DataFrame(rows); df.to_csv(F_CSV, index=False, float_format="%.10g")
    L = ["Step 6, Task 2(c): coupled-mode partner power b3 -> b4 with the local branch b5 added (wp4/reduced.Local "
         "unchanged; six-mode set built in this script with Local's methods).",
         f"b5 enters at d_s = d_c + {DS_OFF:g} (d_c: six trapped modes on the thickened-layer mesh), removed where the "
         f"depth falls below d_s again; sensitivity with d_s = d_c + {DS_OFF2:g}. Run time {time.time() - t0:.0f} s "
         f"({NPROC} processes).", "",
         " T    r     s/l0  d_c      P_all(step5) P_all(rerun) P_5(grid)  P_6       P_6(late)  |a_b5|^2 exit  P_SEM     "
         "P_all-SEM  P_6-SEM   max|C_54|h max|C_53|h"]
    for x in rows:
        L.append(f" {x['T_C']:<4} {x['r']:.3f} {x['s_over_lambda0']:5.1f} {x['d_c_dint']:.5f}  {x['P_all_step5']:.6f}    "
                 f"{x['P_all_rerun']:.6f}    {x['P_5']:.6f}   {x['P_6']:.6f}  {x['P_6_late']:.6f}  {x['P_b5_exit']:.2e}      "
                 f"{x['P_sem']:.6f}  {x['P_all_step5'] - x['P_sem']:+.5f}   {x['dP_6']:+.5f}  {x['Cmax_b4b5']:.4f}     "
                 f"{x['Cmax_b3b5']:.4f}")
    open(F_REP, "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
