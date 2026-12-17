"""Temperature pilot, Step 3, item 7 (docs/28_temperature_freq_retune.md): independent scikit-fem FEM (wp4/indep.py)
at the 120 C best point of the frequency re-tuning scan and at the 20 C reference point (paper-1 r and width).

wp4/indep.py is imported and NOT edited.  It types in its own set-A layer (Clevite PZT-4); for this check its layer
entry is replaced in memory by the set-B layer at T, built here directly from the table file with indep.py's own
functions (voigt_c, piezo, rotate at 45 deg, stiffness) and the same conventions as wp5_closure/common6.tang_cao:
c in 1e10 N/m2, c66 = (c11 - c12)/2, e in C/m2, eps11 and eps33 times eps0, density 7609.2 kg/m3, permeability
5e-6 H/m (as set A).  Substrate (indep.py's CoFe2O4) and the scaling constants of indep.py are unchanged.  Nothing
of wp4/core.py, fe2d.py, materials.py or common6.py is used to build the independent model.
The only inputs taken from the SEM side are Omega (from r and Omega0 of set A), the width s in h and the k/2pi of the
four trapped modes, which indep.pick uses to find the matching port modes (the port k found by indep.py is printed,
as a check of the layer built here).
Meshes: the two meshes of paper2/indep_twodip.py (docs/24), coarse hx 0.17 h (4/7/4 rows) and fine hx 0.12 h
(6/10/6 rows); Ls 4 h of indep.Model.
Run: python3 step3_indep.py r_120 s_120  -> out/step3_indep.txt, out/step3_indep.csv"""
import sys, time, resource
from common_t import *
sys.path.insert(0, os.path.join(HERE, "..", "wp4"))
import indep as I

MESHES = {"coarse": dict(hx=0.17, nl=4, ns=7, npml=4), "fine": dict(hx=0.12, nl=6, ns=10, npml=6)}   # as indep_twodip.py


def indep_layer(T):
    r = TABF.loc[T]; G = 1e10
    m = dict(C=I.voigt_c(r.c11 * G, r.c12 * G, r.c13 * G, r.c33 * G, r.c44 * G, (r.c11 - r.c12) / 2 * G),
             e=I.piezo(r.e31, r.e33, r.e15), h=I.piezo(0, 0, 0),
             eps=np.diag([r.eps11 * I.EPS0, r.eps11 * I.EPS0, r.eps33 * I.EPS0]), mu=np.diag([5e-6] * 3), rho=7609.2)
    return I.rotate(m, I.GAMMA)


def set_layer(T):
    L = indep_layer(T)
    I.MEDIA[0] = L; I.KS[0] = I.stiffness(L); I.RHOS[0] = L["rho"] / I.C0 * I.CL**2


if __name__ == "__main__":
    r120, s120 = float(sys.argv[1]), float(sys.argv[2])
    Om0, kt = reference()
    lines, rows = [], []
    lines.append("Independent scikit-fem FEM (wp4/indep.py, unchanged; set-B layer at T built from the table file) vs "
                 "SEM (wp4/core.solve, scan mesh), one dip H0/h 0.3, incident b1, partner b2.")
    for T, r, sl, name in ((20, R_B, S_B, "20 C reference (paper-1 point)"), (120, r120, s120, "120 C best point")):
        pb = problem(T, r * Om0, kt); lab = branch(pb)
        order = [lab[f"b{q}"] for q in range(len(pb.fp))]
        kt_sem = [pb.md.k[i].real / (2 * np.pi) for i in order]
        o = solve_T(pb, sl); i, j = pb.fp.index(lab["b1"]), pb.fp.index(lab["b2"])
        sem = dict(partner=o["T"][i, j], same=o["T"][i, i], refl=o["R"][i].sum(), outside=o["rad"][i])
        set_layer(T)
        s_h = sl / kt
        for mesh in ("coarse", "fine"):
            t0 = time.time()
            M = I.Model(**MESHES[mesh])
            d = I.solve(M, pb.Om, H0, s_h, kt_sem)
            ind = dict(partner=d["T"][1, 2], same=d["T"][1, 1], refl=d["R"][1].sum(), outside=d["rad"][1])
            dk = np.max(np.abs(d["k"] / (2 * np.pi) - np.array(kt_sem)) / np.array(kt_sem))
            rec = np.abs(d["T"] - d["T"].T).max()
            rows.append(dict(T=T, point=name, r=r, s=sl, mesh=mesh, sem=sem["partner"], indep=ind["partner"],
                             diff=ind["partner"] - sem["partner"], ind_same=ind["same"], ind_refl=ind["refl"],
                             ind_out=ind["outside"], sem_out=sem["outside"], dk=dk, recip=rec, ndof=d["ndof"],
                             sec=time.time() - t0))
            x = rows[-1]
            lines.append(f" {T:3d} C {name:32s} r {r:.4f} s/l0 {sl:.4f} {mesh:6s}: SEM {x['sem']:.6f}, indep {x['indep']:.6f}, "
                         f"diff {x['diff']:+.2e}; indep left in b1 {x['ind_same']:.6f}, reflected {x['ind_refl']:.1e}, "
                         f"outside {x['ind_out']:.6f} (SEM {x['sem_out']:.6f}); port k rel. diff {dk:.1e}; recip {rec:.1e}; "
                         f"{x['ndof']} dof, {x['sec']:.0f} s")
            print(lines[-1], flush=True)
    lines.append(f"peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")
    open(os.path.join(OUT, "step3_indep.txt"), "w").write("\n".join(lines) + "\n")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "step3_indep.csv"), index=False, float_format="%.10g")
