"""Temperature pilot, Step 6, Task 2(a,b) (docs/31_paper2_upper_checks.md): number of trapped local modes inside the
upper-pair dip.

Upper pair (paper-1 M3 -> M4 = branches b3 -> b4, Omega0 and lambda0 of set-A case x34), best points of
out/step4_best.csv at 20, 70, 120 C.  At depth d the layer thickness is h (1 + d/h) and the substrate is fixed, so the
flat-guide dispersion obeys the local-wavenumber rule of the paper-2 draft (sec3_method),
    k_n(d; Omega) = k_n(0; Omega (1 + d/H)) / (1 + d/H),     H = h,
i.e. the local guide at depth d is the flat guide at the scaled frequency r (1 + d/H).

For d/H = 0, 0.05, ..., 0.30 the flat SAFE problem (common_t.problem, wp4/core.Problem, scan mesh, set-B layer at T)
is solved at r (1 + d/H) and the solver's trapped-mode test (core: pb.fp) gives the count; k_n(d) h is written for
every trapped branch, labelled b0 = largest k (common_t.branch).  The depth at which the count changes is then found
by bisection in d (to 1e-6) with the same rule; it should equal r_cut/r - 1 with the stored b5 cut-off r_cut of
out/step4_cutoff_log.csv.

Cross-check (not asked, cheap): the same count from the thickened-layer mesh at the original frequency
(wp3/run_scatter.mesh_of(cfg, dint=d), which is what wp4/reduced.Local uses inside the dip).  The two differ only in
the truncated substrate depth (Ls fixed in h at the scaled frequency, Ls - d in the dint mesh) and so only in how
close to cut-off the trapped test switches.

Naming (Task 2(b)): b0, b1, ... are the trapped forward branches of the flat guide counted from the largest
wavenumber.  At the three upper best points the port (d = 0) guide has five trapped branches b0 ... b4 (paper-1 M0 ...
M4); these are the "five trapped modes" retained by step5_coupled_mode.py (P_all).  "b5" is the next branch: it is
not trapped at the port frequency and becomes trapped above the cut-off r_cut(b5) = 1.13444, 1.17335, 1.20683
(20, 70, 120 C) in step4_cutoff_log.csv.

Outputs (new files): out/step6_localmodes.csv, out/step6_localmodes_report.txt.   Run: python3 step6_localmodes.py"""
import time
from common_t import *

F_CSV, F_REP = os.path.join(OUT, "step6_localmodes.csv"), os.path.join(OUT, "step6_localmodes_report.txt")
BEST = pd.read_csv(os.path.join(OUT, "step4_best.csv"))
CUT = pd.read_csv(os.path.join(OUT, "step4_cutoff_log.csv"))
DGRID = np.round(np.arange(0, 0.3001, 0.05), 2)
NS = [0]


def ref34():
    pr = C.Problem("x34", C.SCAN)
    return pr.Om, pr.kt_ref


def scaled(T, r, d, Om0, kt):
    NS[0] += 1
    pb = problem(T, r * (1 + d) * Om0, kt)
    lab = branch(pb)
    return len(pb.fp), {b: float(pb.md.k[i].real) / (1 + d) for b, i in lab.items()}


def dint_count(T, r, d, Om0, kt):
    NS[0] += 1
    K.QM[0] = K.qm(tang_cao_T(T))
    pb = problem(T, r * Om0, kt)
    md = C.F.Modes(C.F.safe_matrices(C.RS.mesh_of(pb.cfg, dint=d), C.QM), pb.Om)
    return len(C.RS.trapped(md))


def bisect_d(f, n, lo=0.0, hi=0.3, tol=1e-6):
    """smallest d in [lo, hi] with f(d) > n, if f(lo) <= n < f(hi)."""
    if not (f(lo) <= n < f(hi)): return np.nan
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if f(m) > n: hi = m
        else: lo = m
    return 0.5 * (lo + hi)


def main():
    t0 = time.time(); Om0, kt = ref34(); rows, L = [], []
    L.append("Step 6, Task 2(a): trapped local modes inside the upper-pair dip (b3 -> b4, Omega0 of x34), H0/h = 0.3.")
    L.append("Count by the scaling rule (flat SAFE at r (1 + d/H)) and, as a cross-check, by the thickened-layer mesh "
             "(dint) at r.")
    L.append("")
    for _, x in BEST[BEST.pair == "up"].iterrows():
        T, r, sl = int(x.T_C), float(x.r_best), float(x.s_over_lambda0)
        rc = float(CUT[(CUT.pair == "up") & (CUT.T_C == T) & (CUT["mode"] == "b5")][["r_lo", "r_hi"]].mean(axis=1).iloc[0])
        for d in DGRID:
            n, k = scaled(T, r, d, Om0, kt); nd = dint_count(T, r, d, Om0, kt)
            row = dict(pair="up", T_C=T, r=r, s_over_lambda0=sl, d_over_H=d, r_local=r * (1 + d), n_trapped=n,
                       n_trapped_dint=nd)
            for q in range(8): row[f"k_b{q}_h"] = k.get(f"b{q}", np.nan)
            rows.append(row)
        cnt = lambda d: scaled(T, r, d, Om0, kt)[0]
        cntd = lambda d: dint_count(T, r, d, Om0, kt)
        n0, n3 = cnt(0.0), cnt(0.3)
        dc6 = bisect_d(cnt, 5); dc7 = bisect_d(cnt, 6)
        dd6 = bisect_d(cntd, 5); dd7 = bisect_d(cntd, 6)
        g = pd.DataFrame([z for z in rows if z["T_C"] == T])
        L.append(f"{T:3d} C  r {r:.3f}  s/l0 {sl:.1f}: count at d/H = " +
                 ", ".join(f"{d:.2f}:{n}" for d, n in zip(g.d_over_H, g.n_trapped)) +
                 f"  (dint mesh: " + ", ".join(f"{n}" for n in g.n_trapped_dint) + ")")
        L.append(f"        port count {n0}, centre count {n3} (centre r_local {r * 1.3:.4f}); b5 trapped for d/H > "
                 f"{dc6:.6f} by the rule (stored cut-off gives r_cut/r - 1 = {rc / r - 1:.6f}), > {dd6:.6f} by the dint "
                 f"mesh; a seventh branch (b6): {'none for d/H <= 0.30' if np.isnan(dc7) else f'from d/H {dc7:.6f}'} "
                 f"(dint: {'none' if np.isnan(dd7) else f'{dd7:.6f}'})")
        half = (1 - dc6 / 0.3)**0.5 if not np.isnan(dc6) else np.nan
        L.append(f"        b5 is a trapped local mode over |x1| < {half:.4f} s/2 (parabola d = H0 (1 - 4 x1^2/s^2)), "
                 f"i.e. over {half * sl:.3f} lambda0 of the {sl:.1f} lambda0 dip; k_b5 h at the centre "
                 f"{g.k_b5_h.iloc[-1]:.4f} (k_b4 h {g.k_b4_h.iloc[-1]:.4f})")
        rows_meta = dict(T=T, dc6=dc6, dd6=dd6, dc7=dc7)
        L.append("")
    df = pd.DataFrame(rows); df.to_csv(F_CSV, index=False, float_format="%.10g")
    L.append("Naming: b0, b1, ... = trapped forward branches counted from the largest k. The port guide has five trapped "
             "branches b0-b4 (paper-1 M0-M4); these are the five modes of step5 (P_all). b5 is the next branch, not "
             "trapped at the port frequency; it becomes trapped locally inside the dip where r (1 + d/H) exceeds its "
             "flat cut-off.")
    L.append(f"{NS[0]} flat SAFE solves, run time {time.time() - t0:.1f} s.")
    open(F_REP, "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
