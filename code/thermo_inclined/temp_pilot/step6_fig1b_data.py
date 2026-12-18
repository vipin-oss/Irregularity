"""Temperature pilot, Step 6, Task 1 (docs/31_paper2_upper_checks.md): data for a corrected paper-2 Fig. 1(b).

Fig. 1(b) of the paper-2 draft (paper2/programs/make_figs.py, not edited here) plots the lower-pair gap
(k_b1 - k_b2) h against r = Omega/Omega0 (Omega0 of set-A case x12) at 20, 70 and 120 C from out/step3_flat.csv, which
stops at r = 1.25.  The 120 C nearest approach is at r = 1.279399 (gap 0.384833, out/step4_flatq.csv), outside the
plotted range.

This script re-solves nothing that is stored:
  r = 1.00 ... 1.25 (step 0.01): copied from out/step3_flat.csv (source 'step3_flat');
  r = 1.26 ... 1.30 (step 0.01): not stored at any of the three temperatures, so these 15 points are computed with the
      same flat-guide SAFE set-up as step3_flat.csv (common_t.problem, wp4/core.Problem, scan mesh, set-B layer at T,
      Omega0 and lambda0 of set A x12; labels b0 = largest k by common_t.branch) (source 'step6_safe');
  the nearest-approach point (r_x, gap_min) of out/step4_flatq.csv is added as one extra row per T (source
      'step4_flatq_min'); it lies between grid points.
Control: r = 1.25 is solved once more at each T and compared with the stored step3_flat.csv row (not written to the
CSV; difference reported in out/step6_fig1b_report.txt).  For the new points the trapped count and the displacement
MAC of b1 and b2 against the previous r are recorded as in step3_flat.csv.

Outputs (new files): out/step6_fig1b_gap_curves.csv, out/step6_fig1b_report.txt.
Run: python3 step6_fig1b_data.py"""
import time
from common_t import *

F_CSV, F_REP = os.path.join(OUT, "step6_fig1b_gap_curves.csv"), os.path.join(OUT, "step6_fig1b_report.txt")
S3 = pd.read_csv(os.path.join(OUT, "step3_flat.csv"))
FQ = pd.read_csv(os.path.join(OUT, "step4_flatq.csv"))
NEW_R = [1.26, 1.27, 1.28, 1.29, 1.30]


def flat(T, r, Om0, kt):
    pb = problem(T, r * Om0, kt)
    lab = branch(pb); n = len(pb.fp)
    V = {b: pb.md.W[:, lab[b]] / np.linalg.norm(pb.md.W[:, lab[b]]) for b in ("b1", "b2")}
    return dict(n=n, k1=float(pb.md.k[lab["b1"]].real), k2=float(pb.md.k[lab["b2"]].real), V=V)


def main():
    t0 = time.time(); Om0, kt = reference(); rows, rep = [], []
    nsolve = 0
    for T in (20, 70, 120):
        st = S3[S3.T_C == T].sort_values("r")
        for _, x in st.iterrows():
            rows.append(dict(T_C=T, r=round(float(x.r), 4), gap_h=float(x.gap_h), k_b1_h=float(x.k_b1_h),
                             k_b2_h=float(x.k_b2_h), n_trapped=int(x.n_trapped), mac_b1=x.mac_b1, mac_b2=x.mac_b2,
                             source="step3_flat"))
        prev = flat(T, 1.25, Om0, kt); nsolve += 1
        s125 = st[np.isclose(st.r, 1.25)].iloc[0]
        rep.append(f"control {T} C r 1.25: gap {prev['k1'] - prev['k2']:.10f} here, {float(s125.gap_h):.10f} stored, "
                   f"difference {prev['k1'] - prev['k2'] - float(s125.gap_h):+.1e}; trapped {prev['n']}")
        for r in NEW_R:
            f = flat(T, r, Om0, kt); nsolve += 1
            m1, m2 = (float(abs(np.vdot(prev["V"][b], f["V"][b]))) for b in ("b1", "b2"))
            rows.append(dict(T_C=T, r=r, gap_h=f["k1"] - f["k2"], k_b1_h=f["k1"], k_b2_h=f["k2"], n_trapped=f["n"],
                             mac_b1=m1, mac_b2=m2, source="step6_safe"))
            prev = f
        q = FQ[(FQ.pair == "low") & (FQ.T_C == T)].iloc[0]
        rows.append(dict(T_C=T, r=float(q.r_x), gap_h=float(q.gap_min_h), k_b1_h=np.nan, k_b2_h=np.nan,
                         n_trapped=int(q.n_trapped), mac_b1=np.nan, mac_b2=np.nan, source="step4_flatq_min"))
    df = pd.DataFrame(rows).sort_values(["T_C", "r"])
    df.to_csv(F_CSV, index=False, float_format="%.10g")
    L = ["Step 6, Task 1: lower-pair gap (k_b1 - k_b2) h at 20, 70, 120 C on r = 1.00-1.30 (Omega0 of set A x12).",
         f"Stored rows from step3_flat.csv (r <= 1.25); {nsolve - 3} new flat SAFE solves at r = 1.26-1.30 and 3 "
         f"control solves at r = 1.25; run time {time.time() - t0:.1f} s.", ""] + rep + [""]
    for T in (20, 70, 120):
        g = df[(df.T_C == T) & (df.source != "step4_flatq_min")].reset_index(drop=True)
        q = int(g.gap_h.idxmin()); qm = df[(df.T_C == T) & (df.source == "step4_flatq_min")].iloc[0]
        new = g[g.source == "step6_safe"]
        interior = 0 < q < len(g) - 1
        L.append(f"{T:3d} C: grid minimum gap {g.gap_h[q]:.6f} at r {g.r[q]:.2f} ({'interior' if interior else 'END'} "
                 f"of 1.00-1.30); nearest approach (step4_flatq) {qm.gap_h:.6f} at r {qm.r:.6f}, inside 1.00-1.30: "
                 f"{1.0 <= qm.r <= 1.30}; inside the old plotted range 1.00-1.25: {qm.r <= 1.25}; new points trapped "
                 f"{sorted(set(new.n_trapped))}, min MAC b1 {new.mac_b1.min():.5f}, b2 {new.mac_b2.min():.5f}")
    open(F_REP, "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
