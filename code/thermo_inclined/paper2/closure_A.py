"""Paper 2, closure (docs/27, task A): upper pair b3 -> b4 with both codes refined.

Modes (run in this order; the prediction is written and committed before any two-dip run of this task)
  ports  : A(a) port wavenumbers of the independent FEM on two meshes beyond the paper-1 finest mesh (element rows added
           across the cross-section first, hx kept at 0.085 h), and SEM cross-section wavenumbers (scan mesh, p = 6, 7, 8);
           no two-dip run.  -> out/closure/A_ports.txt, .json
  sens   : sensitivity of the SEM full-trace two-dip partner power (scan mesh, M3 of sweepB.py) to a change of the
           flat-guide wavenumber of each trapped mode in the gap only (dips unchanged), central differences.  This is a
           property of the docs/26 reference model at the two docs/26 gaps, used to write the prediction.
           -> out/closure/A_sens.txt, .json
  expect : writes the prediction (out/closure/prediction_A.txt, .json) from A_ports, A_sens and the docs/26 outputs.
  up M   : A(a) independent FEM two-dip run at the two upper gaps on mesh M (xf1 | xf2), with peak memory and time.
           -> out/closure/A_up_<M>.txt, .json
  sem C  : A(b) SEM refined in the scattering as well: C = p7e2 (p = 7, epu = 2) or p6e3 (p = 6, epu = 3), both with the
           cross-section rows nL 3, nS 9, nP 6, Ls 4.5 h, Lp 3 h (the cross-section of sem_k_up.py, docs/26).
           -> out/closure/A_sem_<C>.txt, .json
  report : comparison against the written prediction -> out/closure/A_compare.txt, .json

Code used unchanged: indep_twodip.py (TwoDip, which uses wp4/indep.py and wp4/indep_chain.py), sweepB.py (build, Full),
array2.py, predict_B.py, wp4/core.py.  The two new independent meshes are added to the driver's mesh table in memory only.
Run with OMP_NUM_THREADS=1 (set below before numpy is imported)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, datetime, resource, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import indep_twodip as IT          # docs/24 driver, unchanged
import sweepB as SB                # docs/23 SEM cascade (M3), unchanged
import array2 as A, predict_B as B, smat
C = A.C
OUT = os.path.join(HERE, "out", "closure"); os.makedirs(OUT, exist_ok=True)
ROB = os.path.join(HERE, "out", "robustness")
GAPS = (("first maximum", 100.648), ("first minimum", 104.527))
LAB = ("b4", "b3", "b2", "b1", "b0")
# paper-1 finest mesh (Table "longfem") and the two new meshes: rows added across the cross-section, hx unchanged
MESH_ROWS = {"finest": dict(hx=0.085, nl=7, ns=10, npml=5),
             "xf1": dict(hx=0.085, nl=8, ns=12, npml=6),
             "xf2": dict(hx=0.085, nl=9, ns=14, npml=6)}
XSEC = dict(nL=3, nS=9, nP=6, Ls=4.5, Lp=3.0)
SEMCFG = {"scan": dict(C.SCAN), "p6x": dict(C.FINE, p=6, **XSEC), "p7x": dict(C.FINE, p=7, **XSEC), "p8x": dict(C.FINE, p=8, nL=4, nS=9, nP=6, Ls=4.5, Lp=3.0)}
RUNCFG = {"p7e2": dict(C.FINE, p=7, epu=2.0, **XSEC), "p6e3": dict(C.FINE, p=6, epu=3.0, **XSEC)}


def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2   # Linux: kB
def writer(path):
    L = []
    def P(s=""):
        L.append(s); print(s, flush=True); open(path, "w").write("\n".join(L) + "\n")
    return P


def ports():
    P = writer(os.path.join(OUT, "A_ports.txt")); js = dict(written_utc=now(), indep={}, sem={})
    d = SB.build("up"); kt = (d.k / (2 * np.pi)).tolist(); Om = float(d.pb.Om)
    P(f"Task A(a), port wavenumbers only (no two-dip run).  Upper pair, Omega {Om:.6f}.  Written {js['written_utc']}.")
    P("SEM cross-sections (wp4/core.Problem, unchanged): flat-guide k h of the trapped modes.")
    for name, cfg in SEMCFG.items():
        t0 = time.time(); pb = C.Problem("x34", cfg); k = {pb.lab[i]: float(pb.md.k[i].real) for i in pb.fp}
        js["sem"][name] = dict(cfg={a: cfg[a] for a in ("p", "nL", "nS", "nP", "Ls", "Lp")}, k=k, seconds=time.time() - t0)
        P(f"  {name} {js['sem'][name]['cfg']}: " + ", ".join(f"{l} {k[l]:.6f}" for l in LAB))
    ref = js["sem"]["p8x"]["k"]
    P("\nIndependent FEM ports (wp4/indep.Ports, unchanged; Ls 4 h, Lp 2.5 h as in indep.Model), modes picked by the SEM scan k:")
    P("| mesh | hx | rows layer/substrate/PML (total) | face dofs | b3-b4 | b2-b4 | b3-b4 minus SEM p8 | b2-b4 minus SEM p8 | time | peak RSS |")
    P("|---|---|---|---|---|---|---|---|---|---|")
    for mesh, mr in MESH_ROWS.items():
        t0 = time.time(); M = IT.indep.Model(**mr); pt = IT.indep.Ports(M, Om); idx = IT.indep.pick(pt, kt)
        k = dict(zip(d.lab, [float(pt.k[i].real) for i in idx]))
        cand = np.nonzero(pt.fwd & pt.quasi)[0]
        rec = dict(rows=mr, n_face=int(pt.n), k=k, n_fwd_quasi=int(len(cand)), distinct=len(set(idx)) == len(idx),
                   d34=k["b3"] - k["b4"] - (ref["b3"] - ref["b4"]), d24=k["b2"] - k["b4"] - (ref["b2"] - ref["b4"]),
                   seconds=time.time() - t0, peak_rss_GB=rss_gb())
        js["indep"][mesh] = rec
        P(f"| {mesh} | {mr['hx']} | {mr['nl']}/{mr['ns']}/{mr['npml']} ({mr['nl'] + mr['ns'] + mr['npml']}) | {pt.n} | {k['b3'] - k['b4']:.6f} | "
          f"{k['b2'] - k['b4']:.6f} | {rec['d34']:+.2e} | {rec['d24']:+.2e} | {rec['seconds']:.0f} s | {rec['peak_rss_GB']:.2f} GB |")
        P(f"     k h: " + ", ".join(f"{l} {k[l]:.6f}" for l in LAB) + f"; forward quasi-guided modes {len(cand)}, picks distinct {rec['distinct']}")
        json.dump(js, open(os.path.join(OUT, "A_ports.json"), "w"), indent=1)
    for name in ("scan", "p6x", "p7x"):
        k = js["sem"][name]["k"]
        P(f"SEM {name}: b3-b4 minus p8 {k['b3'] - k['b4'] - (ref['b3'] - ref['b4']):+.2e}, b2-b4 minus p8 {k['b2'] - k['b4'] - (ref['b2'] - ref['b4']):+.2e}")
    json.dump(js, open(os.path.join(OUT, "A_ports.json"), "w"), indent=1)


def m3_perturbed(d, g, dk):
    """SEM full-trace cascade with the flat-guide wavenumbers in the gap changed by dk (trapped modes, dict label -> dk);
    forward k + dk, backward k - dk.  Same algebra as array2.cascade_modal (one dip, flat gap, one dip)."""
    pb = d.pb; N = len(pb.fi); kf, kb = A.kf_kb(pb); kf = kf.copy(); kb = kb.copy()
    fi, bi = A.trapped_idx(pb); lab = [pb.lab[i] for i in pb.fp]
    for l, v in dk.items():
        j = lab.index(l); kf[fi[j]] += v; kb[bi[j]] -= v
    S_, nL = smat.star(d.Sd, N, smat.flat(kf, kb, g), N); S_, nL = smat.star(S_, nL, d.Sd, N)
    t, r = A.flux(pb, S_); return float(abs(t[d.m, d.n])**2)


def sens():
    P = writer(os.path.join(OUT, "A_sens.txt")); js = dict(written_utc=now(), gaps=[])
    d = SB.build("up"); F = SB.Full(d); h = 1e-6
    P("Sensitivity of the docs/26 SEM reference (scan mesh, M3) at the two upper gaps to the flat-guide wavenumber of each")
    P(f"trapped mode in the gap only (dips unchanged); central differences, step {h} /h.  dP/dk in h (P per unit change of k h).")
    P(f"Written {js['written_utc']}.  These are properties of the reference model; no independent or refined-SEM run is involved.")
    for kind, x in GAPS:
        g = x * d.lam0; P0 = m3_perturbed(d, g, {}); P3 = float(abs(F.M3(g)[0][d.n])**2)
        S = {l: (m3_perturbed(d, g, {l: h}) - m3_perturbed(d, g, {l: -h})) / (2 * h) for l in LAB}
        js["gaps"].append(dict(kind=kind, g_over_lambda0=x, g_h=g, P=P0, P_check_M3=P3, dPdk=S, sum=sum(S.values())))
        P(f"{kind} g/lambda0 {x} (g = {g:.4f} h): P {P0:.6f} (M3 check {P3:.6f}); dP/dk: " + ", ".join(f"{l} {S[l]:+.4f}" for l in LAB)
          + f"; sum {sum(S.values()):+.1e}")
    json.dump(js, open(os.path.join(OUT, "A_sens.json"), "w"), indent=1)


def expect():
    po = json.load(open(os.path.join(OUT, "A_ports.json"))); se = json.load(open(os.path.join(OUT, "A_sens.json")))
    old = {m: json.load(open(os.path.join(ROB, f"A_up_{m}.json")))["results"] for m in ("coarse", "fine", "finer", "finest")}
    ref = po["sem"]["p8x"]["k"]; scan = po["sem"]["scan"]["k"]
    beat = lambda k: (k["b3"] - k["b4"], k["b2"] - k["b4"])
    b8 = beat(ref); bs = beat(scan)
    stamp = now(); js = dict(written_utc=stamp, tol_pass=1e-3, meshes={}, sem_change={}, fit={})
    P = writer(os.path.join(OUT, "prediction_A.txt"))
    P(f"Task A prediction (docs/27), written {stamp}, BEFORE any two-dip run of this task (independent FEM on xf1 and xf2, and the")
    P("refined SEM).  Before this file only port wavenumbers (A_ports.txt) and the gap-phase sensitivity of the docs/26 SEM reference")
    P("(A_sens.txt) were computed.  The docs/26 upper-pair results (coarse to finest) were seen before this file: this prediction")
    P("is built on them.  The new meshes and the refined SEM two-dip values have not been seen.\n")
    P("1. New independent meshes (rows added across the cross-section first, hx kept at 0.085 h; Ls 4 h, Lp 2.5 h unchanged):")
    for m in ("finest", "xf1", "xf2"):
        r = po["indep"][m]; mr = r["rows"]
        P(f"   {m}: hx {mr['hx']}, rows layer {mr['nl']}, substrate {mr['ns']}, PML {mr['npml']} (total {mr['nl'] + mr['ns'] + mr['npml']}), "
          f"face dofs {r['n_face']}; beat b3-b4 error {r['d34']:+.2e} /h, b2-b4 error {r['d24']:+.2e} /h against SEM p = 8")
    P(f"   SEM scan mesh (the docs/26 reference): b3-b4 error {bs[0] - b8[0]:+.2e}, b2-b4 error {bs[1] - b8[1]:+.2e} /h against SEM p = 8.")
    P("\n2. Correlation from docs/26 (four meshes, coarse to finest) between the b2-b4 beat error and the P difference.")
    P("   Form A (as found in docs/26): P_indep - P_SEM(scan) = c_A d24_indep, d24 measured against SEM p = 8 (converged k).")
    P("   Form B: P_indep - P_SEM(scan) = c_B (d24_indep - d24_scan), i.e. the reference's own b2-b4 error (+9.0e-5 /h) taken off.")
    P("   Both fitted through the origin by least squares over the four docs/26 meshes, separately at each gap:")
    for gi, (kind, x) in enumerate(GAPS):
        xa, xb, ys = [], [], []
        for m in ("coarse", "fine", "finer", "finest"):
            r = old[m][gi]; k = dict(zip(r["labels"], r["kh_indep"]))
            xa.append(beat(k)[1] - b8[1]); xb.append(beat(k)[1] - bs[1]); ys.append(r["diff"])
        xa, xb, ys = np.array(xa), np.array(xb), np.array(ys)
        f = {}
        for form, xs in (("A", xa), ("B", xb)):
            c = float(xs @ ys / (xs @ xs)); f[form] = dict(c=c, ratios=(ys / xs).tolist(), x=xs.tolist())
            P(f"   {kind}, form {form}: per-mesh ratios " + ", ".join(f"{v:.1f}" for v in ys / xs) + f"; c_{form} = {c:.2f}")
        f["y"] = ys.tolist(); js["fit"][kind] = f
    P("\n3. Gap-phase sensitivity of the reference (A_sens.txt): the part of the difference that the wavenumber errors cause in the")
    P("   flat gap, dP = sum_j (dP/dk_j)(k_indep,j - k_scan,j), dP/dk_j already containing the gap length.  It leaves out every error")
    P("   inside the two dips (one-dip t-matrix, port projection at the dip edges).")
    sg = {g["kind"]: g["dPdk"] for g in se["gaps"]}
    def lin(kind, k_new, k_ref): return float(sum(sg[kind][l] * (k_new[l] - k_ref[l]) for l in LAB))
    for gi, (kind, x) in enumerate(GAPS):
        chk = []
        for m in ("coarse", "fine", "finer", "finest"):
            r = old[m][gi]; k = dict(zip(r["labels"], r["kh_indep"])); chk.append((m, lin(kind, k, scan), r["diff"]))
        P(f"   {kind}, docs/26 meshes (gap-phase estimate / observed difference): " + "; ".join(f"{m} {a:+.2e} / {b:+.2e}" for m, a, b in chk))
        js["fit"][kind]["sens_check"] = chk
    P("   Finding written now (from these numbers, before the new runs): the gap-phase part is one to two orders of magnitude smaller")
    P("   than the observed differences on every docs/26 mesh.  So if the docs/26 correlation is real, it does not act through the")
    P("   phase accumulated in the gap; the beat error and the remaining difference would both be symptoms of the cross-section")
    P("   resolution, and the difference itself would sit in the dips (one-dip t-matrix) or at the ports.  This is not tested here.")
    P("\n4. Prediction A(a): P_indep - P_SEM(scan, docs/26 reference values 0.136294 and 0.025304) on the new meshes.")
    P("   Primary: form A (the docs/26 correlation).  Secondary: form B, and the gap-phase part alone.")
    P("| mesh | gap | form A: c_A d24 | form A range (per-mesh ratios) | form B: c_B (d24 - d24_scan) | gap-phase part |")
    P("|---|---|---|---|---|---|")
    for m in ("xf1", "xf2"):
        r = po["indep"][m]; k = r["k"]; js["meshes"][m] = {}
        for kind, x in GAPS:
            f = js["fit"][kind]; da = beat(k)[1] - b8[1]; db = beat(k)[1] - bs[1]
            va = f["A"]["c"] * da; lo, hi = sorted([min(f["A"]["ratios"]) * da, max(f["A"]["ratios"]) * da]); vb = f["B"]["c"] * db
            s_ = lin(kind, k, scan)
            js["meshes"][m][kind] = dict(pred_corr=va, range=[lo, hi], pred_formB=vb, pred_sens=s_, d24_vs_p8=da, d24_minus_scan=db)
            P(f"| {m} | {kind} | {va:+.2e} | {lo:+.2e} to {hi:+.2e} | {vb:+.2e} | {s_:+.2e} |")
    P("\n5. Prediction A(b): change of the SEM reference when it is refined in the scattering as well (p7e2: p = 7, epu 2;")
    P("   p6e3: p = 6, epu 3; cross-section nL 3, nS 9, nP 6, Ls 4.5 h, Lp 3 h).  Two parts:")
    P("   (i) flat-guide wavenumbers in the gap, from the sensitivity: listed below; (ii) the dip blocks (element order, element length")
    P("   inside the dips, deeper substrate): not estimated.  Information seen before this file: the one-dip b3 -> b4 conversion of p7e2")
    P("   (0.816880, timing test, one dip only) differs from the scan value 0.817422 by -5.4e-4.  Form A of the correlation does not apply")
    P("   to the SEM (its d24 is 9e-5 /h, inside the data range only as an extrapolation); form B gives the value listed.")
    for name, key in (("p7e2", "p7x"), ("p6e3", "p6x")):
        k = po["sem"][key]["k"]; js["sem_change"][name] = {}
        for kind, x in GAPS:
            db = beat(k)[1] - bs[1]; vb = js["fit"][kind]["B"]["c"] * db; s_ = lin(kind, k, scan)
            js["sem_change"][name][kind] = dict(pred_corr=vb, pred_sens=s_)
            P(f"   {name}, {kind}: gap-phase part {s_:+.2e}; form B {vb:+.2e}")
    P("""   Expected (not a pass mark): the gap-phase part is below 1e-4, so any change of the SEM larger than about 3e-4 comes from the
   dip blocks.  The size of that part is not predicted; it is the quantity A(b) measures.

6. Pass marks and what a failure means (fixed now; the docs/26 tolerance 5e-3 is not changed and is reported as well).
   T1 (asked): |P_indep - P_SEM(scan)| < 1e-3 at both gaps, on xf1 and on xf2.
   T2: |P_indep - P_SEM(p7e2)| < 1e-3 at both gaps on xf2 (the most refined pair of the two codes).
   T3 (test of the docs/26 correlation, form A): on xf1 and xf2 the observed difference against the scan reference lies inside the
       form-A range of item 4 widened by 5e-4 at each end.  A miss means the beat error does not predict the difference.
   Expected outcome (not a pass mark): form A gives -1.4e-3 (range -1.4e-3 to -1.0e-3) at the maximum on xf1 and -8.0e-4
   (range -8.0e-4 to -5.6e-4) on xf2, so T1 is expected to fail at the maximum on xf1 and to pass, narrowly, on xf2; the
   minimum is expected to pass on both.  Form B would instead give |diff| below 4e-4 on both meshes; the two forms are
   told apart by the sign at the xf2 maximum (form A negative, form B positive).
   What a failure would mean.  T1 failing while T2 passes: the remaining difference sits in the docs/26 SEM reference (scan mesh),
   not in the independent code.  T2 failing: at least one of the two codes is not converged at the 1e-3 level at this point, and
   the upper-pair agreement stays at the 5e-3 level of docs/26.  T3 failing: the docs/26 correlation does not hold beyond its four
   meshes, and the cause of the mesh dependence remains unidentified.  No outcome changes a tolerance.
Resource rule (written now): each run single-threaded; if one mesh needs a peak resident memory above 7 GB or more than
60 min for one gap it is stopped and the measured memory and time are reported; the problem is not made smaller.""")
    json.dump(js, open(os.path.join(OUT, "prediction_A.json"), "w"), indent=1)


def up(mesh):
    P = writer(os.path.join(OUT, f"A_up_{mesh}.txt")); res = []
    pred = json.load(open(os.path.join(OUT, "prediction_A.json")))
    IT.MESHES.setdefault(mesh, MESH_ROWS[mesh])
    d = SB.build("up"); F = SB.Full(d); kt = (d.k / (2 * np.pi)).tolist(); m, n = d.m, d.n; t0 = time.time()
    P(f"Task A(a): independent FEM, upper pair b3 -> b4, mesh {mesh} {MESH_ROWS[mesh]} (prediction out/closure/prediction_A.txt, written {pred['written_utc']}).")
    T2 = IT.TwoDip(mesh, float(d.pb.Om), float(d.s), kt); tb = time.time() - t0
    kI = T2.pt.k[T2.idx].real; cand = np.nonzero(T2.pt.fwd & T2.pt.quasi)[0]
    P(f"blocks built in {tb:.0f} s, face dofs {T2.n}, peak RSS {rss_gb():.2f} GB")
    for j, l in enumerate(d.lab):
        others = [abs(T2.pt.k[i].real - d.k[j]) for i in cand if i != T2.idx[j]]
        P(f"   {l}: SEM {d.k[j]:.6f} -> indep {kI[j]:.6f}; nearest other {min(others):.3f} /h")
    P(f"   picks distinct {len(set(T2.idx)) == len(T2.idx)}; forward quasi-guided modes {len(cand)}")
    one = T2.solve(0.0, ndips=1)
    P(f"one dip: T b3->b4 indep {one['T'][m, n]:.6f}, SEM scan {abs(d.t1[m, n])**2:.6f}")
    for kind, x in GAPS:
        t1 = time.time(); g = x * d.lam0; q = T2.solve(g); Pi = float(q["T"][m, n])
        Ps = float(abs(F.M3(g)[0][n])**2)
        rec = dict(kind=kind, mesh=mesh, g_over_lambda0=x, P_indep=Pi, P_SEM_scan=Ps, diff_scan=Pi - Ps,
                   rad_indep=float(q["rad"][m]), R_indep=float(q["R"][m].sum()), ncols=int(q["ncols"]), nface=int(q["nface"]),
                   ndof_equiv=int(q["ndof_equiv"]), cond=float(q["cond"]), seconds=time.time() - t1, peak_rss_GB=rss_gb(),
                   kh_indep=[float(v) for v in kI], labels=list(d.lab), one_dip_partner_indep=float(one["T"][m, n]))
        res.append(rec)
        P(f"{kind} g/lambda0 {x}: P indep {Pi:.6f}, SEM scan {Ps:.6f}, diff {Pi - Ps:+.2e}; outside-trapped {rec['rad_indep']:.4f}; R {rec['R_indep']:.1e};"
          f" {rec['ncols']} columns, {rec['ndof_equiv']} dof equiv., cond {rec['cond']:.1e}; {rec['seconds']:.0f} s, peak RSS {rec['peak_rss_GB']:.2f} GB")
        json.dump(dict(results=res, total_seconds=time.time() - t0), open(os.path.join(OUT, f"A_up_{mesh}.json"), "w"), indent=1)
    P(f"total wall time {time.time() - t0:.0f} s, peak resident memory {rss_gb():.2f} GB (single thread)")


def sem(name):
    P = writer(os.path.join(OUT, f"A_sem_{name}.txt")); res = []; cfg = RUNCFG[name]; t0 = time.time()
    pred = json.load(open(os.path.join(OUT, "prediction_A.json")))
    P(f"Task A(b): SEM refined in the scattering, {name}: {cfg} (prediction out/closure/prediction_A.txt, written {pred['written_utc']}).")
    d0 = SB.build("up"); F0 = SB.Full(d0)
    pb = C.Problem("x34", cfg); d = B.OneDip(pb, d0.sl, "b3", "b4", B.SLOW["up"]); F = SB.Full(d)
    assert abs(d.lam0 - d0.lam0) < 1e-12 and d.lab == d0.lab
    P(f"modes {d.lab}; k h " + ", ".join(f"{l} {k:.6f}" for l, k in zip(d.lab, d.k)) + f"; {len(pb.fi)} flat-guide modes in the cascade")
    P(f"one dip: T b3->b4 {abs(d.t1[d.m, d.n])**2:.6f} (scan {abs(d0.t1[d0.m, d0.n])**2:.6f}); built in {time.time() - t0:.0f} s, peak RSS {rss_gb():.2f} GB")
    for kind, x in GAPS:
        g = x * d.lam0; t3, R3, rad3 = F.M3(g); Pr = float(abs(t3[d.n])**2); Ps = float(abs(F0.M3(g)[0][d0.n])**2)
        # nearest extremum of the refined curve (diagnostic): bounded search within +-0.3 lambda0
        from scipy.optimize import minimize_scalar
        sg = -1 if "max" in kind else 1
        o = minimize_scalar(lambda xx: sg * abs(F.M3(xx * d.lam0)[0][d.n])**2, bounds=(x - 0.3, x + 0.3), method="bounded", options=dict(xatol=1e-6))
        rec = dict(kind=kind, cfg=name, g_over_lambda0=x, P_refined=Pr, P_scan=Ps, change=Pr - Ps, rad_refined=float(rad3), R_refined=float(R3),
                   extremum_g=float(o.x), extremum_P=float(sg * o.fun), k=[float(v) for v in d.k], labels=list(d.lab))
        res.append(rec)
        P(f"{kind} g/lambda0 {x}: P refined {Pr:.6f}, scan {Ps:.6f}, change {Pr - Ps:+.2e}; outside-trapped {rad3:.4f}; R {R3:.1e};"
          f" nearest extremum of the refined curve at {o.x:.4f} lambda0, P {sg * o.fun:.6f}")
    P(f"total wall time {time.time() - t0:.0f} s, peak resident memory {rss_gb():.2f} GB (single thread)")
    json.dump(dict(results=res, seconds=time.time() - t0, peak_rss_GB=rss_gb()), open(os.path.join(OUT, f"A_sem_{name}.json"), "w"), indent=1)


def diag():
    """written after the xf1 / xf2 two-dip runs were seen: conditioning of the paper-1 port projection (indep_twodip.TwoDip inverts the
    forward and backward Floquet eigenvector matrices Wf, Wb of one flat column) for the meshes of task A and some row variants, and the
    one-dip / energy checks of each two-dip run.  Nothing in wp4/ or indep_twodip.py is changed."""
    P = writer(os.path.join(OUT, "A_xmesh_diag.txt")); js = dict(written_utc=now(), rows=[])
    P(f"Task A(a) diagnosis of the two extra meshes, written {js['written_utc']}, AFTER the xf1 and xf2 two-dip results were seen.")
    P("Port projection of the independent code: amplitudes and the port conditions use inv(Wf) and inv(Wb), the inverses of the forward and")
    P("backward Floquet eigenvector matrices of one flat element column (indep_twodip.TwoDip.solve, formulae of indep_chain.solve).")
    P("cond(W) in the 2-norm; column-scaled = with unit columns (shows that the size is not an artefact of the normalisation).\n")
    P("| rows l/s/p | face dofs | cond Wf | cond Wb | cond Wb, column-scaled |")
    P("|---|---|---|---|---|")
    Om = float(SB.build("up").pb.Om)
    for rows in [(7, 10, 5), (8, 10, 5), (7, 12, 5), (8, 12, 5), (9, 14, 5), (7, 10, 6), (8, 12, 6), (9, 14, 6)]:
        M = IT.indep.Model(hx=0.085, nl=rows[0], ns=rows[1], npml=rows[2]); pt = IT.indep.Ports(M, Om)
        fw = np.nonzero(pt.fwd)[0]; bw = np.nonzero(~pt.fwd)[0]; Wb = pt.W[:, bw]
        r = dict(rows=rows, nface=int(pt.W.shape[0]), cond_Wf=float(np.linalg.cond(pt.W[:, fw])), cond_Wb=float(np.linalg.cond(Wb)),
                 cond_Wb_scaled=float(np.linalg.cond(Wb / np.linalg.norm(Wb, axis=0))))
        js["rows"].append(r)
        P(f"| {rows[0]}/{rows[1]}/{rows[2]} | {r['nface']} | {r['cond_Wf']:.1e} | {r['cond_Wb']:.1e} | {r['cond_Wb_scaled']:.1e} |")
    P("\nChecks of each independent two-dip run (one-dip partner against the SEM scan value 0.817422; reflection; power outside the trapped modes):")
    P("| mesh | one-dip T indep | minus SEM | R at max | outside at max | cond(system) |")
    P("|---|---|---|---|---|---|")
    for m, path in [("finest", os.path.join(ROB, "A_up_finest.json"))] + [(m, os.path.join(OUT, f"A_up_{m}.json")) for m in ("xf1", "xf2")]:
        r = json.load(open(path))["results"][0]; od = r.get("one_dip_partner_indep")
        P(f"| {m} | {od:.6f} | {od - 0.817422:+.2e} | {r.get('R_indep', float('nan')):.1e} | {r.get('rad_indep', r.get('outside_indep', float('nan'))):.4f} | {r['cond']:.1e} |")
    json.dump(js, open(os.path.join(OUT, "A_xmesh_diag.json"), "w"), indent=1)


def report():
    pred = json.load(open(os.path.join(OUT, "prediction_A.json"))); P = writer(os.path.join(OUT, "A_compare.txt")); js = dict(rows=[])
    semr = {c: {r["kind"]: r for r in json.load(open(os.path.join(OUT, f"A_sem_{c}.json")))["results"]} for c in RUNCFG}
    old = {m: {r["kind"]: r for r in json.load(open(os.path.join(ROB, f"A_up_{m}.json")))["results"]} for m in ("coarse", "fine", "finer", "finest")}
    new = {m: {r["kind"]: r for r in json.load(open(os.path.join(OUT, f"A_up_{m}.json")))["results"]} for m in ("xf1", "xf2")}
    P(f"Task A comparison (closure_A.py report), against out/closure/prediction_A.txt (written {pred['written_utc']}).\n")
    P("A(b) SEM refined in the scattering, change of P against the docs/26 scan reference:")
    for c in RUNCFG:
        for kind, _ in GAPS:
            r = semr[c][kind]; pr = pred["sem_change"][c][kind]
            P(f"   {c} {kind}: P {r['P_refined']:.6f} (scan {r['P_scan']:.6f}), change {r['change']:+.2e}; predicted from the wavenumbers"
              f" {pr['pred_sens']:+.2e} (sensitivity), {pr['pred_corr']:+.2e} (correlation); remainder (dips) {r['change'] - pr['pred_sens']:+.2e}")
    P(f"   p7e2 minus p6e3: " + ", ".join(f"{kind} {semr['p7e2'][kind]['P_refined'] - semr['p6e3'][kind]['P_refined']:+.2e}" for kind, _ in GAPS))
    P("\nA(a) independent FEM, P_indep minus the SEM (scan reference of docs/26 | p7e2 | p6e3):")
    P("| mesh | rows (l/s/p) | gap | P indep | diff scan | diff p7e2 | diff p6e3 | predicted (correlation; sensitivity) |")
    P("|---|---|---|---|---|---|---|---|")
    for m, src in list(old.items()) + list(new.items()):
        mr = MESH_ROWS.get(m) or IT.MESHES.get(m) or dict(coarse=dict(nl=4, ns=7, npml=4), fine=dict(nl=6, ns=10, npml=6), finer=dict(nl=6, ns=9, npml=5))[m]
        for kind, _ in GAPS:
            r = src[kind]; Pi = r["P_indep"]; ds = Pi - semr["p7e2"][kind]["P_scan"]
            d7 = Pi - semr["p7e2"][kind]["P_refined"]; d6 = Pi - semr["p6e3"][kind]["P_refined"]
            pp = pred["meshes"].get(m, {}).get(kind)
            ptxt = f"{pp['pred_corr']:+.2e}; {pp['pred_sens']:+.2e}" if pp else "(docs/26 mesh)"
            P(f"| {m} | {mr['nl']}/{mr['ns']}/{mr['npml']} | {kind} | {Pi:.6f} | {ds:+.2e} | {d7:+.2e} | {d6:+.2e} | {ptxt} |")
            js["rows"].append(dict(mesh=m, kind=kind, P_indep=Pi, diff_scan=ds, diff_p7e2=d7, diff_p6e3=d6, pred=pp))
    T = lambda m, key: all(abs(next(x for x in js["rows"] if x["mesh"] == m and x["kind"] == k)[key]) < 1e-3 for k, _ in GAPS)
    t1 = {m: T(m, "diff_scan") for m in ("xf1", "xf2")}; t2 = T("xf2", "diff_p7e2")
    t3 = {}
    for m in ("xf1", "xf2"):
        ok = True
        for kind, _ in GAPS:
            lo, hi = pred["meshes"][m][kind]["range"]; v = next(x for x in js["rows"] if x["mesh"] == m and x["kind"] == kind)["diff_scan"]
            ok &= (lo - 5e-4) <= v <= (hi + 5e-4)
        t3[m] = bool(ok)
    t5 = {m: all(abs(new[m][k]["P_indep"] - semr["p7e2"][k]["P_scan"]) <= 5e-3 for k, _ in GAPS) for m in new}
    P(f"\nT1 |diff scan| < 1e-3 at both gaps: xf1 {'pass' if t1['xf1'] else 'FAIL'}, xf2 {'pass' if t1['xf2'] else 'FAIL'}")
    P(f"T2 |diff p7e2| < 1e-3 at both gaps on xf2: {'pass' if t2 else 'FAIL'}")
    P(f"T3 correlation range (widened by 5e-4): xf1 {'pass' if t3['xf1'] else 'FAIL'}, xf2 {'pass' if t3['xf2'] else 'FAIL'}")
    P(f"docs/26 tolerance 5e-3 against the scan reference: xf1 {'within' if t5['xf1'] else 'EXCEEDS'}, xf2 {'within' if t5['xf2'] else 'EXCEEDS'}")
    js.update(T1=t1, T2=t2, T3=t3, tol5e3=t5)
    json.dump(js, open(os.path.join(OUT, "A_compare.json"), "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "up": up(sys.argv[2])
    elif a == "sem": sem(sys.argv[2])
    else: {"ports": ports, "sens": sens, "expect": expect, "report": report, "diag": diag}[a]()
