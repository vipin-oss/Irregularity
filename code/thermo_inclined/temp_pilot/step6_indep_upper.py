"""Temperature pilot, Step 6, Task 3 (docs/31_paper2_upper_checks.md): independent FEM and direct energy balance for
the UPPER pair (b3 -> b4, paper-1 M3 -> M4, Omega0 and lambda0 of set-A case x34), one parabolic dip H0/h = 0.3.

Part 1, independent FEM.  wp4/indep.py (scikit-fem, P3 triangles, Floquet ports; shares no code with the SEM) is
imported and NOT edited; its layer entry is replaced in memory by the set-B layer at T exactly as in step3_indep.py
(set_layer, imported unchanged from that file).  Substrate and scaling of indep.py unchanged.  The only inputs taken
from the SEM side are Omega (r times Omega0 of x34), the width s in h (s/lambda0 / kt_ref of x34) and k/2pi of the five
trapped port modes b0-b4, which indep.pick uses to find the matching port modes.  Incident b3, partner b4.
Points: 20 C best and 120 C best of out/step4_best.csv, and the control 20 C paper-1 upper point of
wp5_closure/out/ds2_x34.csv (row x34, TC20, C; r 1.0294128559, s/lambda0 17.8751516, stored SEM 0.9538099478).
Meshes: coarse (hx 0.17 h, 4/7/4 rows) and fine (hx 0.12 h, 6/10/6 rows), those of paper2/indep_twodip.py used for
the lower pair (docs/24, docs/28).  Extra, not asked, run only because it is cheap: the paper-1 'finest' mesh
(hx 0.085 h, 7/10/5 rows; paper2/indep_robust.py EXTRA_MESHES), on which docs/26 found the upper pair closest.
Reported: SEM minus FEM (signed) per mesh, the FEM port powers, the relative port-wavenumber difference and the FEM
reciprocity defect.  Nothing is tuned.

Part 2, direct energy balance from the SEM discretisation (same scan mesh as core.solve): the dip is solved again as one
global system (WP3 fe2d.Dip2D + fe2d.scatter), incident b3 from the left, as step3_freq_retune.energy_direct does for
the lower pair (logic copied here with x34 and b3; that function itself is fixed to x12 and b1).  Incident flux is
compared with: partner b4 and same mode b3 transmitted, the other trapped modes transmitted, all trapped modes
reflected, power absorbed in the PML and the non-guided flux through the two end planes (the last two together are the
power outside the trapped modes).  Closure residual: (flux in - flux out - absorbed) / incident flux.
This is a bookkeeping check inside one discretisation, not an independent check.

Outputs (new files): out/step6_indep_upper.csv, out/step6_indep_upper.txt, out/step6_energy_upper.csv,
out/step6_energy_upper.txt.   Run: python3 step6_indep_upper.py   (3 worker processes)"""
import time, resource
from multiprocessing import Pool
from common_t import *
import fe2d as F
import step3_indep as S3I                  # set_layer (set-B layer at T into indep.py's MEDIA), unchanged
I = S3I.I                                  # wp4/indep.py, unchanged

MESHES = {"coarse": dict(hx=0.17, nl=4, ns=7, npml=4), "fine": dict(hx=0.12, nl=6, ns=10, npml=6),
          "finest": dict(hx=0.085, nl=7, ns=10, npml=5)}
BEST = pd.read_csv(os.path.join(OUT, "step4_best.csv"))
_ds = pd.read_csv(os.path.join(HERE, "..", "wp5_closure", "out", "ds2_x34.csv"))
_c = _ds[(_ds.set == "TC20") & (_ds.level == "C")].iloc[0]
CONTROL = (20, float(_c.r), float(_c.s_over_lambda0), float(_c.value))
NPROC = 3


def ref34():
    pr = C.Problem("x34", C.SCAN)
    return pr.Om, pr.kt_ref


def sem(T, r, sl):
    Om0, kt = ref34(); pb = problem(T, r * Om0, kt); lab = branch(pb)
    o = solve_T(pb, sl); i, j = pb.fp.index(lab["b3"]), pb.fp.index(lab["b4"])
    return pb, lab, dict(partner=o["T"][i, j], same=o["T"][i, i], refl=o["R"][i].sum(), outside=o["rad"][i],
                         recip=o["recip"])


def fem_task(a):
    name, T, r, sl, mesh = a
    t0 = time.time()
    pb, lab, sm = sem(T, r, sl)
    order = [lab[f"b{q}"] for q in range(len(pb.fp))]
    kt_sem = [pb.md.k[i].real / (2 * np.pi) for i in order]
    S3I.set_layer(T)
    M = I.Model(**MESHES[mesh])
    d = I.solve(M, pb.Om, H0, sl / pb.kt_ref, kt_sem)
    dk = float(np.max(np.abs(d["k"] / (2 * np.pi) - np.array(kt_sem)) / np.array(kt_sem)))
    return dict(point=name, T_C=T, r=r, s_over_lambda0=sl, mesh=mesh, n_trapped=len(pb.fp), sem=sm["partner"],
                fem=float(d["T"][3, 4]), sem_minus_fem=sm["partner"] - float(d["T"][3, 4]),
                sem_same=sm["same"], fem_same=float(d["T"][3, 3]), sem_refl=sm["refl"], fem_refl=float(d["R"][3].sum()),
                sem_outside=sm["outside"], fem_outside=float(d["rad"][3]),
                fem_other_trapped=float(d["T"][3, :3].sum()), port_k_rel_diff=dk,
                fem_recip=float(np.abs(d["T"] - d["T"].T).max()), ndof=d["ndof"], seconds=round(time.time() - t0, 1),
                maxrss_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)


def energy_task(a):
    name, T, r, sl = a
    t0 = time.time()
    Om0, kt = ref34(); pb = problem(T, r * Om0, kt)
    K.QM[0] = K.qm(tang_cao_T(T))
    md, mesh, Om = pb.md, pb.mesh, pb.Om; s = sl / pb.kt_ref
    lab = branch(pb); inc, out_ = lab["b3"], lab["b4"]
    dip = F.Dip2D(mesh, K.QM, H0, s, pb.cfg["margin"], pb.cfg["epu"])
    res, info = F.scatter(dip, md, Om, inc_left=[inc]); w = res[0]["w"]
    zero = (0 * K.QM[0][0], 0 * K.QM[0][1])
    m2 = C.RS.mesh_of(pb.cfg); m2.mat = np.where(mesh.pml, mesh.mat, 2)
    A_pml = F.Dip2D(m2, list(K.QM) + [zero], H0, s, pb.cfg["margin"], pb.cfg["epu"]).assemble(Om)
    P_abs = -0.5 * Om * np.imag(np.vdot(w, A_pml @ w))
    f = md.fwd; Wf, Wb, Ff, Fb = md.W[:, f], md.W[:, ~f], md.F[:, f], md.F[:, ~f]
    fi = list(np.where(f)[0]); bi = list(np.where(~f)[0]); j = fi.index(inc)
    ab = np.array([res[0]["refl"][n] for n in bi]); af = np.array([res[0]["trans"][n] for n in fi])
    WL = Wf[:, j] + Wb @ ab; FL = Ff[:, j] + Fb @ ab; WR = Wf @ af; FR = Ff @ af
    flux = lambda W_, F_: 0.5 * Om * np.imag(np.vdot(W_, F_))
    Pi = md.P[inc]
    in_left, out_right = flux(WL, FL), flux(WR, FR)
    Tn = {b: abs(res[0]["trans"][m])**2 * md.P[m] / Pi for b, m in lab.items()}
    gT = sum(Tn.values()) * Pi
    gR = sum(abs(res[0]["refl"][n])**2 * abs(md.P[n]) for n in pb.bp)
    nong = (out_right - gT) + (Pi - in_left - gR)
    _, _, sm = sem(T, r, sl)
    e = dict(point=name, T_C=T, r=r, s_over_lambda0=sl, sem_partner=sm["partner"], partner_b4=Tn["b4"],
             same_b3=Tn["b3"], other_trapped=sum(v for b, v in Tn.items() if b not in ("b3", "b4")),
             reflected_trapped=gR / Pi, pml_absorbed=P_abs / Pi, nonguided_end_flux=nong / Pi,
             outside_direct=(P_abs + nong) / Pi, outside_inferred=1 - (gT + gR) / Pi, sem_outside=sm["outside"])
    e["sum_all"] = e["partner_b4"] + e["same_b3"] + e["other_trapped"] + e["reflected_trapped"] + e["outside_direct"]
    e["closure_in_out_abs"] = (in_left - out_right - P_abs) / Pi
    e["one_minus_sum"] = 1 - e["sum_all"]
    e["seconds"] = round(time.time() - t0, 1)
    return e


def main():
    t0 = time.time()
    up = BEST[BEST.pair == "up"].set_index("T_C")
    pts = [("20 C best", 20, float(up.loc[20].r_best), float(up.loc[20].s_over_lambda0)),
           ("120 C best", 120, float(up.loc[120].r_best), float(up.loc[120].s_over_lambda0)),
           ("20 C paper-1 point (control)", *CONTROL[:3])]
    epts = [(f"{T} C best", T, float(x.r_best), float(x.s_over_lambda0)) for T, x in up.iterrows()]
    ftasks = [(n, T, r, s, m) for m in ("coarse", "fine", "finest") for (n, T, r, s) in pts]
    with Pool(NPROC) as pool:
        en = pool.map(energy_task, epts)
        t_en = time.time() - t0
        fe = pool.map(fem_task, ftasks)
    t_all = time.time() - t0
    E = pd.DataFrame(en); E.to_csv(os.path.join(OUT, "step6_energy_upper.csv"), index=False, float_format="%.10g")
    D = pd.DataFrame(fe); D.to_csv(os.path.join(OUT, "step6_indep_upper.csv"), index=False, float_format="%.10g")
    L = ["Direct energy balance, upper pair (b3 incident, fe2d.Dip2D + fe2d.scatter, scan mesh), fractions of the incident "
         f"flux; {len(en)} global solves, {t_en:.0f} s wall ({NPROC} processes).",
         " T    r     s/l0  partner b4   same b3    other trapped  reflected  PML absorbed  non-guided end  outside "
         "(direct)  outside (1-guided)  sum of all   closure in-out-abs  partner core.solve"]
    for x in en:
        L.append(f" {x['T_C']:<4} {x['r']:.3f} {x['s_over_lambda0']:5.1f} {x['partner_b4']:.8f} {x['same_b3']:.3e}  "
                 f"{x['other_trapped']:.3e}      {x['reflected_trapped']:.2e}   {x['pml_absorbed']:.6f}      "
                 f"{x['nonguided_end_flux']:+.6f}       {x['outside_direct']:.6f}        {x['outside_inferred']:.6f}        "
                 f"{x['sum_all']:.12f}  {x['closure_in_out_abs']:+.1e}            {x['sem_partner']:.8f}")
    open(os.path.join(OUT, "step6_energy_upper.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
    L = ["Independent scikit-fem FEM (wp4/indep.py unchanged; set-B layer at T via step3_indep.set_layer) vs SEM "
         "(wp4/core.solve, scan mesh), upper pair, one dip H0/h 0.3, incident b3, partner b4. SEM minus FEM.",
         f"{len(fe)} FEM solves ({len(fe) // 3} per mesh; 'finest' is extra), total wall time {t_all:.0f} s "
         f"({NPROC} processes), peak RSS per process up to {D.maxrss_GB.max():.2f} GB."]
    for x in fe:
        L.append(f" {x['point']:30s} r {x['r']:.4f} s/l0 {x['s_over_lambda0']:.4f} {x['mesh']:6s}: SEM {x['sem']:.6f}, "
                 f"FEM {x['fem']:.6f}, SEM-FEM {x['sem_minus_fem']:+.2e}; FEM same {x['fem_same']:.2e} (SEM "
                 f"{x['sem_same']:.2e}), other trapped {x['fem_other_trapped']:.2e}, refl {x['fem_refl']:.1e}, outside "
                 f"{x['fem_outside']:.6f} (SEM {x['sem_outside']:.6f}); port k rel. diff {x['port_k_rel_diff']:.1e}; "
                 f"recip {x['fem_recip']:.1e}; {x['ndof']} dof, {x['seconds']:.0f} s")
    open(os.path.join(OUT, "step6_indep_upper.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
