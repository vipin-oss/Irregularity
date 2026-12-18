"""Cheap flat-guide (SAFE) solves for the expanded paper-2 figures (docs/33_paper2_expand.md).

Only the eigenproblem of the uniform cross-section is solved (common_t.problem -> wp4/core.Problem, scan mesh, set-B
layer at T, Omega0 and lambda0 of set A; labels b0 = largest k by common_t.branch).  No scattering (SEM/FEM) solve.
No existing file is read for writing; the outputs are NEW files with new names:

  code/thermo_inclined/temp_pilot/out/step7_flat_dispersion.csv
      all trapped wavenumbers k_bq H on r = 1.00-1.30 (step 0.01):
        lower pair (Omega0 of x12) at 20 and 120 C  (2 x 31 = 62 solves)  -> Fig. 3(a)
        upper pair (Omega0 of x34) at 20, 70, 120 C (3 x 31 = 93 solves)  -> Fig. 8(a)
  code/thermo_inclined/temp_pilot/out/step7_mode_shapes.csv
      mode shapes of b1 (M1) and b2 (M2) at the paper-1 frequency r = 1.0847 (Omega0 of x12) at 20 and 120 C
      (2 solves) -> Fig. 4.  Normalisation: unit power P = (Omega/2) Im(W^H F) = 1, phase of the largest interface
      displacement component real and positive (wp4/core.Problem convention).  Columns: x/H (nodes of the scan mesh,
      layer -1..0, substrate 0..3, absorbing layer 3..5; the clamped bottom node is omitted), real and imaginary
      parts of u1, u2, u3 (in units of H) and of the scaled potentials phi_hat = e0 phi / (rho0 c_L^2),
      psi_hat = h0 psi / (rho0 c_L^2) with e0 = 10 C/m2, h0 = 500 N/(A m) (fe2d.qmat), also in units of H.
  code/thermo_inclined/temp_pilot/out/step7_safe_report.txt
      solve count, run time, control against stored step3_flat.csv / step6_fig1b_gap_curves.csv (b1, b2).

Run: python3 paper2/programs/safe_extra.py   (about 2 minutes on one core)"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
TP = os.path.abspath(os.path.join(HERE, "..", "..", "code", "thermo_inclined", "temp_pilot"))
sys.path.insert(0, TP)
from common_t import *                                   # noqa: E402,F401  (problem, branch, reference, R_B, OUT, C)

F_DISP = os.path.join(OUT, "step7_flat_dispersion.csv")
F_SHAPE = os.path.join(OUT, "step7_mode_shapes.csv")
F_REP = os.path.join(OUT, "step7_safe_report.txt")
RGRID = [round(1.0 + 0.01 * q, 2) for q in range(31)]
NSOLVE = 0


def ref(freq):
    pr = C.Problem(freq, C.SCAN)
    return pr.Om, pr.kt_ref


def flat(T, Om, kt):
    global NSOLVE
    pb = problem(T, Om, kt); NSOLVE += 1
    return pb


def main():
    for f in (F_DISP, F_SHAPE, F_REP):
        if os.path.exists(f):
            raise SystemExit(f"{f} exists; new results get new names, nothing is overwritten")
    t0 = time.time(); rows = []
    plan = [("low", "x12", (20, 120)), ("up", "x34", (20, 70, 120))]
    for pair, freq, temps in plan:
        Om0, kt = ref(freq)
        for T in temps:
            for r in RGRID:
                pb = flat(T, r * Om0, kt); lab = branch(pb)
                row = dict(pair=pair, T_C=T, r=r, n_trapped=len(pb.fp))
                for q in range(6):
                    b = f"b{q}"
                    row[f"k_{b}_h"] = float(pb.md.k[lab[b]].real) if b in lab else np.nan
                rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(F_DISP, index=False, float_format="%.10g")
    # mode shapes at r = R_B (paper-1 lower-pair frequency)
    Om0, kt = ref("x12"); srows = []
    for T in (20, 120):
        pb = flat(T, R_B * Om0, kt); lab = branch(pb)
        x = pb.mesh.x[:-1]
        for b in ("b1", "b2"):
            i = lab[b]; W = pb.md.W[:, i] / np.sqrt(pb.md.P[i])
            Wn = W.reshape(-1, C.NF)
            for j, xx in enumerate(x):
                srows.append(dict(T_C=T, mode=b, k_h=float(pb.md.k[i].real), x_h=xx,
                                  **{f"{n}_{c}": float(getattr(Wn[j, q], c)) for q, n in
                                     enumerate(("u1", "u2", "u3", "phi", "psi")) for c in ("real", "imag")}))
    pd.DataFrame(srows).to_csv(F_SHAPE, index=False, float_format="%.10g")
    # control against stored b1, b2 wavenumbers (lower pair)
    s6 = pd.read_csv(os.path.join(OUT, "step6_fig1b_gap_curves.csv"))
    s6 = s6[s6.source.isin(["step3_flat", "step6_safe"])]
    m = df[df.pair == "low"].merge(s6, on=["T_C", "r"], suffixes=("", "_st"))
    d1 = np.abs(m.k_b1_h - m.k_b1_h_st).max(); d2 = np.abs(m.k_b2_h - m.k_b2_h_st).max()
    L = ["Step 7 (paper2-expand): cheap flat SAFE solves for the paper-2 figures; no scattering solve.",
         f"flat SAFE solves: {NSOLVE} (lower pair 2 x 31, upper pair 3 x 31, mode shapes 2); run time {time.time() - t0:.1f} s.",
         f"control: largest |k_b1 H - stored| {d1:.1e}, |k_b2 H - stored| {d2:.1e} over {len(m)} stored (T, r) points "
         "(step3_flat.csv and step6_fig1b_gap_curves.csv).",
         "trapped-mode counts: " + "; ".join(f"{p} {T} C: {sorted(set(g.n_trapped))}" for (p, T), g in df.groupby(["pair", "T_C"]))]
    open(F_REP, "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
