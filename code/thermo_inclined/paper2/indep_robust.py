"""Paper 2, robustness (docs/26, task A): independent FEM at slope points, for the upper pair, and the one-dip / two-dip
difference on the coarse mesh.

The independent two-dip driver indep_twodip.py (docs/24) is imported and used UNCHANGED (TwoDip, MESHES); through it
wp4/indep.py and wp4/indep_chain.py are used unchanged.  The SEM reference is the full-trace cascade M3 of sweepB.py
(docs/23 code, scan mesh, Ls = 3 h), also unchanged.

Modes
  expect : SEM values written into the prediction file BEFORE any independent run of this task
           (out/robustness/prediction_A.txt, prediction_A.json)
  slope  : A(a) independent FEM at one slope gap each for low_half and low_r095, coarse and fine mesh
  onedip : A(c) independent one-dip t-matrix (coarse, fine) inserted into the two-path maximum formula of M0
  up     : A(b) independent FEM for the upper pair b3 -> b4 at the two gaps of docs/23 section 6; argument coarse|fine.
           Peak memory (ru_maxrss) and wall time are recorded.
Outputs: out/robustness/A_slope.txt/.json, A_onedip.txt/.json, A_up_<mesh>.txt/.json
Run with OMP_NUM_THREADS=1 (set below before numpy is imported)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, datetime, resource, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import indep_twodip as IT          # docs/24 driver, unchanged
import sweepB as SB                # docs/23 SEM cascade (M3), unchanged
OUT = os.path.join(HERE, "out", "robustness"); os.makedirs(OUT, exist_ok=True)
PREDB = json.load(open(os.path.join(HERE, "out", "followup", "prediction_B.json")))
TOL = 5e-3
# Added after the coarse and fine upper-pair runs (see out/robustness/prediction_A_addendum.txt): the two finest meshes of
# paper 1, Table "longfem" (paper/programs/chk9_long_fem.py), inserted into the driver's mesh table in memory only.
EXTRA_MESHES = {"finer": dict(hx=0.10, nl=6, ns=9, npml=5), "finest": dict(hx=0.085, nl=7, ns=10, npml=5)}


def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2   # Linux: kB


def slope_gap(name):
    """first predicted minimum (M0, prediction_B) + one quarter of the beat period 2 pi / |k_b1 - k_b2|, in lambda0."""
    p = PREDB[name]; k = np.array(p["k"]); m, n = p["modes"].index(p["inc"]), p["modes"].index(p["partner"])
    per = 2 * np.pi / abs(k[m] - k[n]) / p["lambda0"]
    assert abs(per - p["M0"]["period"]) < 1e-9
    return p["M0"]["min"][0] + per / 4, p["M0"]["min"][0], per


def m0_max(t, m, n):
    """two-path maximum value |t_mn|^2 (|t_mm| + |t_nn|)^2 (predict_B.two_path_closed)."""
    return float(abs(t[m, n])**2 * (abs(t[m, m]) + abs(t[n, n]))**2)


def expect():
    L = []; js = dict(written_utc=now(), tol=TOL, slope=[], up=[], onedip=[])
    def P(s=""): L.append(s); print(s, flush=True)
    P(f"Task A prediction (docs/26), written {js['written_utc']}, before any independent-FEM run of this task.")
    P("Branch paper2-robustness (from paper2-independent-check at b29e459).  P = |t_inc->partner|^2 after two identical")
    P("parabolic dips, H0/h = 0.3, set A, gamma 45 deg.  Expected values: SEM full-trace cascade M3 (sweepB.Full.M3, scan mesh,")
    P("Ls 3 h, PML 2 h), evaluated at exactly these gaps before this file was written.  The SEM is the reference here.")
    P("Independent FEM: indep_twodip.TwoDip (unchanged), meshes 'coarse' (hx 0.17 h, 4/7/4 rows, P3) and 'fine' (hx 0.12 h, 6/10/6).\n")
    P("A(a) slope points.  Gap = first predicted minimum of M0 (out/followup/prediction_B.txt) + one quarter of the beat period")
    P("2 pi / |k_b1 - k_b2| (SEM flat-guide wavenumbers), so that P is near one half of the maximum.")
    P("| case | first predicted min (g/lambda0) | beat period (lambda0) | slope gap g/lambda0 | expected P (SEM M3) | P / M0 maximum | tolerance |")
    P("|---|---|---|---|---|---|---|")
    for name in ("low_half", "low_r095"):
        d = SB.build(name); F = SB.Full(d); xs, xmin, per = slope_gap(name)
        t3, R3, rad3 = F.M3(xs * d.lam0); Ps = float(abs(t3[d.n])**2); pmax = PREDB[name]["M0"]["P_max"]
        js["slope"].append(dict(case=name, g_over_lambda0=xs, g_min=xmin, period=per, P_expected=Ps, rad_SEM=float(rad3), tol=TOL))
        P(f"| {name} | {xmin:.4f} | {per:.4f} | {xs:.4f} | {Ps:.6f} | {Ps / pmax:.3f} | {TOL:.0e} |")
    P("""
Prediction A(a).  |P_indep - P_SEM| <= 5e-3 at both slope gaps on both meshes.  Failure: any of the 4 differences above
5e-3.  The tolerance will not be changed after the run.
Expected size (estimate, not a bound).  On a slope dP/dphi is about P_max / 2 = 0.47 per radian of beat phase.  The
port wavenumbers of docs/24 give a b1-b2 beat wavenumber error (indep - SEM) of +1.85e-4 /h (coarse, low_half),
+1.8e-5 /h (fine, low_half), +4.7e-5 /h (coarse, low_r095), +4e-6 /h (fine, low_r095).  Over the gap (60.8 h for
low_half, 12.2 h for low_r095) this is a phase of 1.1e-2, 1.1e-3, 5.7e-4 and 5e-5 rad, so |diff| about 5e-3 (coarse,
low_half: at or just above the tolerance, P_indep expected higher since the slope rises with g), 5e-4, 3e-4 and below
1e-4.  The phase error inside the two dips adds to this and was not estimated.
""")
    P("A(b) upper pair b3 -> b4 (case up, Omega 7.592830, s/lambda0 6.75, lambda0 0.883002 h), gaps of docs/23 section 6:")
    P("| gap kind | g/lambda0 | expected P (SEM M3) | tolerance |")
    P("|---|---|---|---|")
    d = SB.build("up"); F = SB.Full(d)
    for kind, x in (("first maximum", 100.648), ("first minimum", 104.527)):
        t3, R3, rad3 = F.M3(x * d.lam0); Ps = float(abs(t3[d.n])**2)
        js["up"].append(dict(case="up", kind=kind, g_over_lambda0=x, P_expected=Ps, rad_SEM=float(rad3), tol=TOL))
        P(f"| {kind} | {x} | {Ps:.6f} | {TOL:.0e} |")
    P(f"""
SEM flat-guide k h used to pick the independent port modes: {', '.join(f'{l} {k:.6f}' for l, k in zip(d.lab, d.k))}.
Prediction A(b).  |P_indep - P_SEM| <= 5e-3 at both gaps, coarse mesh first.  Failure: a difference above 5e-3.
Not estimated beforehand: the size of the beat-phase error at Omega 7.59 (the independent ports were not computed for
this frequency before this file).  The gap is about 89 h, so a beat wavenumber error of 1e-4 /h already gives 9e-3 rad;
at an extremum this enters only at second order.
Resource rule (written now): the sandbox for this task is taken as 2 CPUs and about 8 GB.  The run is single-threaded.
If the coarse run needs a peak resident memory above 7 GB or more than 60 min of wall time for one gap, it is stopped
and the measured memory and time are reported; the problem is not made smaller.  The fine mesh is run only if the
coarse run stays within these limits.
""")
    P("A(c) one dip against two dips on the coarse mesh (docs/24 section 6, item 3).")
    P("Observation (docs/24): coarse one-dip partner T differs from the SEM by -2.3e-3 (low_half) and -2.2e-3 (low_r095), while")
    P("the two-dip maxima differ by only -4.8e-4 and +3.4e-4.")
    P("Hypothesis H-c.  A two-dip maximum of the two-path model is P_max = T_mn (|t_mm| + |t_nn|)^2.  For a lossless two-mode")
    P("junction |t_mm| = |t_nn| = sqrt(1 - T_mn), so P_max = 4 T_mn (1 - T_mn), which is stationary at T_mn = 1/2.  A half-")
    P("converter therefore passes an error in T_mn to the two-dip maximum only at second order, provided the error in T_mn")
    P("is accompanied by the opposite change in the through amplitudes (as power conservation demands).")
    P("Test (can fail).  Insert the independent one-dip t-matrix (same driver, ndips = 1) into the M0 maximum formula and")
    P("compare with the same formula evaluated with the SEM one-dip t-matrix:")
    P("| case | SEM one-dip T_mn | SEM |t_mm|, |t_nn| | M0 maximum from SEM one-dip t |")
    P("|---|---|---|---|")
    for name in ("low_half", "low_r095"):
        d = SB.build(name); t = d.t1; m, n = d.m, d.n; v = m0_max(t, m, n)
        js["onedip"].append(dict(case=name, T_SEM=float(abs(t[m, n])**2), tmm=float(abs(t[m, m])), tnn=float(abs(t[n, n])), Pmax_M0_SEM=v))
        P(f"| {name} | {abs(t[m, n])**2:.6f} | {abs(t[m, m]):.6f}, {abs(t[n, n]):.6f} | {v:.6f} |")
    P("""
Prediction H-c.  On the coarse mesh, |P_max(M0, indep one-dip t) - P_max(M0, SEM one-dip t)| <= 1e-3 for both cases,
that is less than half of the one-dip difference of about 2.3e-3.  H-c is refuted if either difference exceeds 1e-3.
Reported beside it (no pass mark): the same on the fine mesh, the first-order part alone (only T_mn replaced, through
amplitudes kept at the SEM values), and the observed two-dip maximum differences of docs/24.
""")
    open(os.path.join(OUT, "prediction_A.txt"), "w").write("\n".join(L) + "\n")
    json.dump(js, open(os.path.join(OUT, "prediction_A.json"), "w"), indent=1)


def case_obj(name):
    d = SB.build(name)
    return dict(d=d, F=SB.Full(d), Om=float(d.pb.Om), s_h=float(d.s), lam0=float(d.lam0), kt=(d.k / (2 * np.pi)).tolist(),
                lab=list(d.lab), m=d.m, n=d.n)


def slope():
    pred = json.load(open(os.path.join(OUT, "prediction_A.json"))); L = []; res = []
    def P(s=""): L.append(s); print(s, flush=True)
    P(f"Task A(a): independent FEM at slope gaps (prediction out/robustness/prediction_A.txt, written {pred['written_utc']}).")
    C = {nm: case_obj(nm) for nm in ("low_half", "low_r095")}
    for mesh in IT.MESHES:
        for p in pred["slope"]:
            c = C[p["case"]]; t0 = time.time()
            T2 = IT.TwoDip(mesh, c["Om"], c["s_h"], c["kt"]); g = p["g_over_lambda0"] * c["lam0"]
            q = T2.solve(g); Pi = float(q["T"][c["m"], c["n"]]); d_ = Pi - p["P_expected"]; ok = abs(d_) <= p["tol"]
            t3, _, rad3 = c["F"].M3(g); Ps = float(abs(t3[c["n"]])**2)
            rec = dict(case=p["case"], mesh=mesh, g_over_lambda0=p["g_over_lambda0"], P_indep=Pi, P_SEM_rerun=Ps, P_expected=p["P_expected"],
                       diff=d_, tol=p["tol"], within_tol=bool(ok), rad_indep=float(q["rad"][c["m"]]), rad_SEM=float(rad3),
                       kh_indep=[float(x) for x in T2.pt.k[T2.idx].real], kh_SEM=[float(x) * 2 * np.pi for x in c["kt"]],
                       ndof_equiv=int(q["ndof_equiv"]), ncols=int(q["ncols"]), cond=float(q["cond"]), seconds=time.time() - t0)
            m, n = c["m"], c["n"]; kI, kS = rec["kh_indep"], rec["kh_SEM"]
            rec["beat_dk_indep_minus_SEM"] = abs(kI[m] - kI[n]) - abs(kS[m] - kS[n])
            res.append(rec)
            P(f"{p['case']} {mesh}: g/lambda0 {p['g_over_lambda0']:.4f}: P indep {Pi:.6f}  SEM {p['P_expected']:.6f} (rerun {Ps:.6f})  diff {d_:+.2e}"
              f"  ({'within' if ok else 'EXCEEDS'} 5e-3); beat dk error {rec['beat_dk_indep_minus_SEM']:+.2e} /h;"
              f" outside-trapped indep {rec['rad_indep']:.4f} SEM {rad3:.4f}; {rec['ncols']} columns, {rec['seconds']:.0f} s")
    nf = sum(not r["within_tol"] for r in res)
    P(f"\nverdict: {len(res) - nf} of {len(res)} within the written tolerance 5e-3; largest |diff| {max(abs(r['diff']) for r in res):.2e}")
    json.dump(dict(results=res), open(os.path.join(OUT, "A_slope.json"), "w"), indent=1)
    open(os.path.join(OUT, "A_slope.txt"), "w").write("\n".join(L) + "\n")


def onedip():
    pred = json.load(open(os.path.join(OUT, "prediction_A.json"))); L = []; res = []
    def P(s=""): L.append(s); print(s, flush=True)
    P(f"Task A(c): hypothesis H-c (prediction out/robustness/prediction_A.txt, written {pred['written_utc']}).")
    old = {r["case"]: r for r in json.load(open(os.path.join(HERE, "out", "independent", "indep_twodip.json")))["results"]
           if r["kind"] == "first predicted maximum" and r["mesh"] == "coarse"}
    oldf = {r["case"]: r for r in json.load(open(os.path.join(HERE, "out", "independent", "indep_twodip.json")))["results"]
            if r["kind"] == "first predicted maximum" and r["mesh"] == "fine"}
    for mesh in IT.MESHES:
        for p in pred["onedip"]:
            c = case_obj(p["case"]); m, n = c["m"], c["n"]
            T2 = IT.TwoDip(mesh, c["Om"], c["s_h"], c["kt"]); q = T2.solve(0.0, ndips=1); t = q["t"]
            v = m0_max(t, m, n); dv = v - p["Pmax_M0_SEM"]
            first = float(abs(t[m, n])**2 * (p["tmm"] + p["tnn"])**2) - p["Pmax_M0_SEM"]
            obs = (old if mesh == "coarse" else oldf)[p["case"]]["diff"]
            ok = abs(dv) <= 1e-3
            rec = dict(case=p["case"], mesh=mesh, T_indep=float(abs(t[m, n])**2), T_SEM=p["T_SEM"], dT=float(abs(t[m, n])**2) - p["T_SEM"],
                       tmm=float(abs(t[m, m])), tnn=float(abs(t[n, n])), tmm_SEM=p["tmm"], tnn_SEM=p["tnn"],
                       Pmax_M0_indep=v, Pmax_M0_SEM=p["Pmax_M0_SEM"], dPmax_M0=dv, first_order_only=first,
                       observed_two_dip_max_diff=obs, Hc_test_applies=mesh == "coarse", Hc_ok=bool(ok))
            res.append(rec)
            P(f"{p['case']} {mesh}: one-dip T_mn indep {rec['T_indep']:.6f} SEM {p['T_SEM']:.6f} (dT {rec['dT']:+.2e}); |t_mm| {rec['tmm']:.6f} ({p['tmm']:.6f}),"
              f" |t_nn| {rec['tnn']:.6f} ({p['tnn']:.6f})")
            P(f"   M0 maximum: indep {v:.6f}, SEM {p['Pmax_M0_SEM']:.6f}, difference {dv:+.2e}"
              f"{' (H-c test: ' + ('passes, <= 1e-3' if ok else 'REFUTED, > 1e-3') + ')' if mesh == 'coarse' else ' (fine, no pass mark)'};"
              f" first-order part alone {first:+.2e}; observed two-dip maximum difference (docs/24) {obs:+.2e}")
    json.dump(dict(results=res), open(os.path.join(OUT, "A_onedip.json"), "w"), indent=1)
    open(os.path.join(OUT, "A_onedip.txt"), "w").write("\n".join(L) + "\n")


def up(mesh):
    pred = json.load(open(os.path.join(OUT, "prediction_A.json"))); L = []; res = []
    def P(s=""): L.append(s); print(s, flush=True)
    P(f"Task A(b): independent FEM, upper pair b3 -> b4, mesh {mesh} (prediction out/robustness/prediction_A.txt, written {pred['written_utc']}).")
    if mesh in EXTRA_MESHES: IT.MESHES.setdefault(mesh, EXTRA_MESHES[mesh])
    c = case_obj("up"); t0 = time.time()
    T2 = IT.TwoDip(mesh, c["Om"], c["s_h"], c["kt"]); tb = time.time() - t0
    kI = T2.pt.k[T2.idx].real; kS = np.array(c["kt"]) * 2 * np.pi
    cand = np.nonzero(T2.pt.fwd & T2.pt.quasi)[0]
    P(f"Omega {c['Om']:.6f}, s = {c['s_h']:.6f} h; blocks built in {tb:.0f} s, peak RSS {rss_gb():.2f} GB")
    P("mode map (SEM label: SEM k h -> picked independent port mode k h; nearest other forward quasi-guided independent mode):")
    for j, (l, ks) in enumerate(zip(c["lab"], kS)):
        others = [abs(T2.pt.k[i].real - ks) for i in cand if i != T2.idx[j]]
        P(f"   {l}: {ks:.6f} -> {kI[j]:.6f} (diff {kI[j] - ks:+.2e}); nearest other {min(others):.3f} /h away")
    P(f"   picked indices distinct: {len(set(T2.idx)) == len(T2.idx)}; number of forward quasi-guided independent modes {len(cand)}")
    one = T2.solve(0.0, ndips=1)
    P(f"one dip: T b3->b4 indep {one['T'][c['m'], c['n']]:.6f}, SEM {abs(c['d'].t1[c['m'], c['n']])**2:.6f}")
    for p in pred["up"]:
        t1 = time.time(); g = p["g_over_lambda0"] * c["lam0"]
        q = T2.solve(g); Pi = float(q["T"][c["m"], c["n"]]); d_ = Pi - p["P_expected"]; ok = abs(d_) <= p["tol"]
        rec = dict(case="up", kind=p["kind"], mesh=mesh, g_over_lambda0=p["g_over_lambda0"], P_indep=Pi, P_expected=p["P_expected"], diff=d_,
                   tol=p["tol"], within_tol=bool(ok), T_row_indep=[float(x) for x in q["T"][c["m"]]], rad_indep=float(q["rad"][c["m"]]),
                   rad_SEM=p["rad_SEM"], R_indep=float(q["R"][c["m"]].sum()), ncols=int(q["ncols"]), nface=int(q["nface"]),
                   ndof_equiv=int(q["ndof_equiv"]), cond=float(q["cond"]), seconds=time.time() - t1, peak_rss_GB=rss_gb(),
                   kh_indep=[float(x) for x in kI], kh_SEM=[float(x) for x in kS], labels=c["lab"],
                   one_dip_partner_indep=float(one["T"][c["m"], c["n"]]))
        res.append(rec)
        P(f"{p['kind']} g/lambda0 {p['g_over_lambda0']}: P indep {Pi:.6f}  SEM {p['P_expected']:.6f}  diff {d_:+.2e}  ({'within' if ok else 'EXCEEDS'} 5e-3);"
          f" outside-trapped indep {rec['rad_indep']:.4f} SEM {p['rad_SEM']:.4f}; R {rec['R_indep']:.1e}; {rec['ncols']} columns,"
          f" {rec['ndof_equiv']} dof equiv., cond {rec['cond']:.1e}; {rec['seconds']:.0f} s, peak RSS {rec['peak_rss_GB']:.2f} GB")
        json.dump(dict(results=res, total_seconds=time.time() - t0), open(os.path.join(OUT, f"A_up_{mesh}.json"), "w"), indent=1)
    P(f"total wall time {time.time() - t0:.0f} s, peak resident memory {rss_gb():.2f} GB (single thread)")
    open(os.path.join(OUT, f"A_up_{mesh}.txt"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "up": up(sys.argv[2])
    else: {"expect": expect, "slope": slope, "onedip": onedip}[a]()
