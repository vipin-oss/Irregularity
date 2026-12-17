"""Paper 2, closure (docs/27, task B): set B at a second frequency, set B with the independent FEM, set-B substrate depth.

Set B layer (paper 1, Table "mat"): built exactly as in predict_setB.py (wp5_closure/common6.tang_cao(20), qm()), the paper-1
code path, unchanged.  Lengths in the lambda0 of set A (1.078167 h for the lower pair), as in paper 1 and docs/26.  Branch
labels for set B: index counted from the largest wavenumber (b0 = largest k), as in predict_setB.py.

Modes
  predict2     : B(a) second frequency r2 = 0.95 r_B (r_B = 1.084731, the set-B level-C frequency of docs/26).  One-dip width scan
                 s/lambda0 = 2-12, half-conversion width, M0 / M2f / M2f+s extrema over 0-50 lambda0 (predict_B.predict), criteria
                 C1-C4 of docs/26 section 3.  -> out/closure/prediction_B2.txt, .json, B2_width_scan.csv
  sweep2       : B(a) SEM full-trace sweep 0-50 lambda0 at r2 and comparison -> out/closure/B2_compare.txt, .json, B2_sweep.csv, .png
  ports        : B(b) independent port wavenumbers for set B at Omega 5.910818 (coarse, fine; no two-dip run) and the gap-phase
                 sensitivity of the SEM reference at the two B(b) gaps -> out/closure/Bb_ports.txt, .json
  expectI      : B(b) prediction: expected P (SEM M3, scan mesh) at one extremum gap and one slope gap, tolerance 5e-3; and the
                 B(c) expectation -> out/closure/prediction_Bb.txt, .json
  indep M      : B(b) independent two-dip FEM for set B on mesh M (coarse | fine of docs/24) -> out/closure/Bb_indep_<M>.txt, .json
  Ls           : B(c) one two-dip gap (first M3 maximum of docs/26) with Ls = 3, 6 and 12 h -> out/closure/Bc_Ls.txt, .json

Independent FEM with set B: the paper-1 path of paper/programs/chk2.py (function indep_media, copied below verbatim apart
from the import), which replaces the typed-in set-A layer of wp4/indep.py by tang_cao(20) in memory; wp4/indep.py is not edited.
Run with OMP_NUM_THREADS=1 (set below before numpy is imported)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, datetime, resource, numpy as np
from scipy.optimize import brentq, minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import predict_setB as PS          # set-B constants (paper-1 code path), unchanged
import sweepB as SB                # Full (M3, M2), unchanged
import array2 as A, smat
B = PS.B; C = PS.C; K = PS.K
OUT = os.path.join(HERE, "out", "closure"); os.makedirs(OUT, exist_ok=True)
ROB = os.path.join(HERE, "out", "robustness")
R_B = PS.R_B
F2 = 0.95
R2 = F2 * R_B
TOL = 5e-3
QA = C.QM[0]                       # set-A layer operator, kept so that the set-A reference (Omega0, lambda0) is always built with set A


def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2
def writer(path):
    L = []
    def P(s=""):
        L.append(s); print(s, flush=True); open(path, "w").write("\n".join(L) + "\n")
    return P


def setB(r, cfg=None):
    """set-B Problem at r = Omega / Omega0 (Omega0, lambda0 of set A, x12), labels from the largest k (as predict_setB)."""
    assert C.QM is K.QM
    C.QM[0] = QA; ref = C.Problem("x12", C.SCAN)
    C.QM[0] = PS.QB
    pb = C.Problem(cfg=dict(C.SCAN) if cfg is None else cfg, Om=r * ref.Om, kt_ref=ref.kt_ref, b_inc=1)
    n = len(pb.fp); pb.lab = {i: f"b{n - 1 - q}" for q, i in enumerate(pb.fp)}
    return ref, pb


# ------------------------------------------------------------------ B(a)
def predict2():
    P = writer(os.path.join(OUT, "prediction_B2.txt")); js = {}
    stamp = now()
    P(f"Task B(a) prediction (docs/27), set B at a second frequency, from one-dip data only; written {stamp}, before any two-dip run")
    P("at this frequency.  Branch paper2-closure.  P = |t_b1->b2|^2 after two identical dips, g = edge-to-edge gap in lambda0.")
    P("Related results seen before this file: the docs/26 set-B result at r_B (all four criteria passed, SEM only).")
    PS.material_lines(P)
    ref, pb = setB(R2)
    P(f"Choice of frequency: r2 = 0.95 r_B = 0.95 x {R_B:.6f} = {R2:.6f} (Omega = {pb.Om:.6f}).  Reasons: (1) it is the example given in the")
    P("task and the same relative step as the second set-A frequency of docs/23 (r = 0.95); (2) it lies below r_B, further from the")
    P("set-B M1/M2 avoided crossing (paper 1: 1.21 Omega0), so b1 and b2 keep their identity; (3) a check of the trapped modes only")
    P("(no scattering run) at 0.90, 0.95 and 1.05 r_B gave four trapped modes in each case, with b1 and b2 trapped.")
    lab = [pb.lab[i] for i in pb.fp]
    P("trapped forward modes (index from the largest k): " + ", ".join(f"{pb.lab[i]} k h {pb.md.k[i].real:.6f}" for i in pb.fp))
    if "b1" not in lab or "b2" not in lab:
        P("b1 or b2 is not trapped: B(a) stops here."); return
    rows = []; prev = None; root = None
    for sl in np.round(np.arange(2.0, 12.0 + 1e-9, 0.25), 4):
        d = B.OneDip(pb, sl, "b1", "b2"); T = abs(d.t1[d.m, d.n])**2
        rad = 1 - (abs(d.t1[d.m])**2).sum() - (abs(d.r1[d.m])**2).sum(); rows.append((sl, T, rad))
        if prev is not None and root is None and (prev[1] - 0.5) * (T - 0.5) < 0:
            root = brentq(lambda x: abs((lambda dd: dd.t1[dd.m, dd.n])(B.OneDip(pb, x, "b1", "b2")))**2 - 0.5, prev[0], sl, xtol=1e-6)
        prev = (sl, T)
    with open(os.path.join(OUT, "B2_width_scan.csv"), "w") as fh:
        fh.write(f"# one-dip width scan, set B, b1 -> b2, Omega {pb.Om:.6f} (r = {R2:.6f}), H0/h 0.3, scan mesh\ns_over_lambda0,T_b1_b2,outside_trapped\n")
        for r in rows: fh.write(f"{r[0]:.4f},{r[1]:.9e},{r[2]:.9e}\n")
    P(f"width scan s/lambda0 2-12 (step 0.25): T_b1->b2 from {min(r[1] for r in rows):.4f} to {max(r[1] for r in rows):.4f}")
    if root is None:
        P("no crossing of T = 0.5: no usable half-conversion width; B(a) stops here."); return
    sl = round(root, 3)
    P(f"first crossing of 0.5 at s/lambda0 = {root:.6f} (chosen width, rounded to {sl})")
    B.predict(P, js, "setB2", B.OneDip(pb, sl, "b1", "b2"), (0.0, 50.0))
    js["setB2"].update(r=R2, factor=F2, r_B=R_B, written_utc=stamp, width_root=root, trapped=lab)
    P("""
What counts as failure (fixed before the sweep; the criteria of docs/26 section 3 = docs/23 section 7, unchanged):
 M0 two-path against the SEM full-trace cascade M3 (sweep 0-50 lambda0, step 0.02 lambda0, extrema refined):
   C1 position of every predicted minimum within 0.5 lambda0 of an M3 minimum;
   C2 position of every predicted maximum within 1.5 lambda0 of an M3 maximum;
   C3 every matched M3 maximum value within 0.06 of the predicted M0 maximum value;
   C4 every M3 minimum in 0-50 lambda0 below 1e-2.
 The rule holds for set B at this second frequency if C1-C4 all pass.  M2f is judged against the same criteria and reported beside M0.
 Expected (not a pass mark): minima within 0.2 lambda0, maxima within 0.6 lambda0, maximum values within 0.03, minima below 1e-3.""")
    json.dump(js, open(os.path.join(OUT, "prediction_B2.json"), "w"), indent=1)


def sweep2():
    PRED = json.load(open(os.path.join(OUT, "prediction_B2.json")))["setB2"]
    t0 = time.time(); ref, pb = setB(R2)
    d = B.OneDip(pb, PRED["s_over_lambda0"], "b1", "b2"); F = SB.Full(d); lam = d.lam0; m, n = d.m, d.n
    assert abs(pb.Om - PRED["Omega"]) < 1e-12 and d.lab == PRED["modes"]
    rows = []
    for x in np.arange(0.0, 50.0 + 1e-9, 0.02):
        g = x * lam; t3, R3, rad3 = F.M3(g); t2 = F.M2(g)
        rows.append((x, abs(t3[n])**2, abs(t3[m])**2, R3, rad3, abs(t2[n])**2, abs(d.M0(g))**2, abs(d.M2f(g))**2, abs(d.M2fs(g))**2))
    arr = np.array(rows)
    np.savetxt(os.path.join(OUT, "B2_sweep.csv"), arr, delimiter=",", comments="", fmt="%.10e",
               header="g_over_lambda0,P_M3,Pinc_M3,R_M3,outside_trapped_M3,P_M2,P_M0,P_M2f,P_M2fs")
    fP = lambda x: abs(F.M3(x * lam)[0][n])**2
    gs, v = arr[:, 0], arr[:, 1]; ex = {"max": [], "min": []}
    for i in range(1, len(gs) - 1):
        for kind, c in (("max", v[i] > v[i - 1] and v[i] >= v[i + 1]), ("min", v[i] < v[i - 1] and v[i] <= v[i + 1])):
            if c:
                sg = -1 if kind == "max" else 1
                o = minimize_scalar(lambda x: sg * fP(x), bounds=(gs[i - 1], gs[i + 1]), method="bounded", options=dict(xatol=1e-7))
                ex[kind].append((float(o.x), float(fP(o.x))))
    P = writer(os.path.join(OUT, "B2_compare.txt")); js = dict(extrema_M3=ex)
    P(f"Task B(a): set B at the second frequency, two-dip sweep (closure_B.py sweep2), run after prediction_B2.txt (written {PRED['written_utc']}).")
    P(f"b1 -> b2, Omega {pb.Om:.6f} (r {PRED['r']:.6f} = 0.95 r_B), s/lambda0 {PRED['s_over_lambda0']}, trapped {d.lab}, grid 0-50 lambda0 step 0.02")
    P(f"M3: {len(ex['max'])} maxima, {len(ex['min'])} minima; max R_M3 {arr[:, 3].max():.2e}; outside-trapped {arr[:, 4].min():.4f}-{arr[:, 4].max():.4f}")
    errs = {k: float(np.abs(arr[:, j] - arr[:, 1]).max()) for k, j in (("M2", 5), ("M0", 6), ("M2f", 7), ("M2f+s", 8))}
    P("max |P_model - P_M3| on the grid: " + ", ".join(f"{k} {e:.2e}" for k, e in errs.items()))
    P("M3 maxima (g/lambda0, P): " + "; ".join(f"{g:.3f}, {p:.4f}" for g, p in ex["max"]))
    P("M3 minima (g/lambda0, P): " + "; ".join(f"{g:.3f}, {p:.1e}" for g, p in ex["min"]))
    js.update(max_abs_err=errs, R_M3_max=float(arr[:, 3].max()), out_range=[float(arr[:, 4].min()), float(arr[:, 4].max())])
    def nearest(g, lst): return min(lst, key=lambda e: abs(e[0] - g)) if lst else (np.nan, np.nan)
    for key, pmx, pmn in (("M0", [(g, PRED["M0"]["P_max"]) for g in PRED["M0"]["max"]], [(g, PRED["M0"]["P_min"]) for g in PRED["M0"]["min"]]),
                          ("M2f", PRED["M2f"]["max"], PRED["M2f"]["min"])):
        mx = [(g, p, *nearest(g, ex["max"])) for g, p in pmx]; mn = [(g, p, *nearest(g, ex["min"])) for g, p in pmn]
        c1 = max(abs(c - g) for g, _, c, _ in mn); c2 = max(abs(c - g) for g, _, c, _ in mx)
        c3 = max(abs(vc - p) for _, p, _, vc in mx); c4 = max(p for _, p in ex["min"])
        crit = dict(C1=(c1, c1 <= 0.5), C2=(c2, c2 <= 1.5), C3=(c3, c3 <= 0.06), C4=(c4, c4 < 1e-2))
        exp_ok = c1 <= 0.2 and c2 <= 0.6 and c3 <= 0.03 and c4 <= 1e-3
        P(f"\n{key}: predicted {len(pmx)} maxima / {len(pmn)} minima; M3 has {len(ex['max'])} / {len(ex['min'])}")
        P("   max: " + "; ".join(f"pred {g:.3f} ({p:.4f}) -> M3 {c:.3f} ({vc:.4f})" for g, p, c, vc in mx))
        P("   min: " + "; ".join(f"pred {g:.3f} ({p:.1e}) -> M3 {c:.3f} ({vc:.1e})" for g, p, c, vc in mn))
        for nm, lim in (("C1", 0.5), ("C2", 1.5), ("C3", 0.06), ("C4", 1e-2)):
            P(f"   {nm}: {crit[nm][0]:.3g} (limit {lim}): {'pass' if crit[nm][1] else 'FAIL'}")
        P(f"   within the expected accuracy (0.2, 0.6, 0.03, 1e-3): {'yes' if exp_ok else 'no'}")
        js[key] = dict(max=mx, min=mn, criteria={k: [float(a), bool(b)] for k, (a, b) in crit.items()}, expected_ok=bool(exp_ok))
    allp = all(b for _, b in js["M0"]["criteria"].values())
    P(f"\nverdict (M0 against C1-C4): {'the two-dip rule holds for set B at the second frequency' if allp else 'the two-dip rule FAILS for set B at the second frequency'}")
    js["verdict_M0"] = allp; js["seconds"] = time.time() - t0
    P(f"run time {js['seconds']:.0f} s")
    json.dump(js, open(os.path.join(OUT, "B2_compare.json"), "w"), indent=1, default=float)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 3.6))
    for j, lab, sty in ((1, "M3 full trace", "k-"), (6, "M0 two-path (prediction)", "C1--"), (7, "M2f forward (prediction)", "C0:")):
        ax.plot(arr[:, 0], arr[:, j], sty, lw=1, label=lab)
    ax.set_xlabel("g / lambda0"); ax.set_ylabel("partner power b1 -> b2")
    ax.set_title(f"set B, r = {PRED['r']:.4f} (0.95 r_B), s/lambda0 = {PRED['s_over_lambda0']}", fontsize=9)
    ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(OUT, "B2_sweep.png"), dpi=130)


# ------------------------------------------------------------------ B(b)
def indep_media(m):
    """paper/programs/chk2.py, indep_media (paper-1 path for set B in the independent code), copied."""
    import indep
    lay = dict(C=indep.voigt_c(m["c11"], m["c12"], m["c13"], m["c33"], m["c44"], m["c66"]), e=indep.piezo(m["e31"], m["e33"], m["e15"]),
               h=indep.piezo(0, 0, 0), eps=np.diag([m["eps11"], m["eps11"], m["eps33"]]), mu=np.diag([m["mu11"], m["mu11"], m["mu33"]]), rho=m["rho"])
    SUB_I = indep.MEDIA[1]
    indep.MEDIA = [indep.rotate(lay, indep.GAMMA), SUB_I]
    indep.KS = [indep.stiffness(x) for x in indep.MEDIA]; indep.RHOS = [x["rho"] / indep.C0 * (indep.CL**2) for x in indep.MEDIA]


def caseB1():
    """docs/26 set-B operating point (r_B, s/lambda0 5.137) and its written M0 extrema."""
    pred = json.load(open(os.path.join(ROB, "prediction_setB.json")))["setB"]
    ref, pb = setB(R_B); d = B.OneDip(pb, pred["s_over_lambda0"], "b1", "b2")
    assert abs(pb.Om - pred["Omega"]) < 1e-12 and d.lab == pred["modes"]
    # extremum gap: the first maximum of the SEM M3 curve of docs/26 (out/robustness/B_setB_compare.json), so that the independent point
    # sits at a stationary point of P; slope gap: first predicted M0 minimum + one quarter of the beat period (as in docs/26, task A(a))
    xmax = json.load(open(os.path.join(ROB, "B_setB_compare.json")))["extrema_M3"]["max"][0][0]
    xmin = pred["M0"]["min"][0]; per = pred["M0"]["period"]
    gaps = [("first maximum (SEM M3, docs/26)", xmax), ("slope: first predicted minimum + quarter beat period", xmin + per / 4)]
    return pred, pb, d, gaps


def ports():
    import indep_twodip as IT
    P = writer(os.path.join(OUT, "Bb_ports.txt")); js = dict(written_utc=now(), meshes={}, sens=[])
    pred, pb, d, gaps = caseB1(); F = SB.Full(d)
    indep_media(K.tang_cao(20))
    P(f"Task B(b), set B: independent port wavenumbers (no two-dip run) and the gap-phase sensitivity of the SEM reference.  Written {js['written_utc']}.")
    P(f"Omega {pb.Om:.6f}, s/lambda0 {pred['s_over_lambda0']}; SEM scan k h: " + ", ".join(f"{l} {k:.6f}" for l, k in zip(d.lab, d.k)))
    kt = (d.k / (2 * np.pi)).tolist()
    for mesh in ("coarse", "fine"):
        t0 = time.time(); M = IT.indep.Model(**IT.MESHES[mesh]); pt = IT.indep.Ports(M, pb.Om); idx = IT.indep.pick(pt, kt)
        k = dict(zip(d.lab, [float(pt.k[i].real) for i in idx])); cand = np.nonzero(pt.fwd & pt.quasi)[0]
        js["meshes"][mesh] = dict(k=k, n_fwd_quasi=int(len(cand)), distinct=len(set(idx)) == len(idx), beat12=k["b1"] - k["b2"],
                                  beat12_err=(k["b1"] - k["b2"]) - (d.k[d.m] - d.k[d.n]), seconds=time.time() - t0)
        P(f"  {mesh} {IT.MESHES[mesh]}: k h " + ", ".join(f"{l} {k[l]:.6f}" for l in d.lab) + f"; b1-b2 {k['b1'] - k['b2']:.6f} (SEM scan "
          f"{d.k[d.m] - d.k[d.n]:.6f}, difference {js['meshes'][mesh]['beat12_err']:+.2e}); forward quasi-guided {len(cand)}, picks distinct {len(set(idx)) == len(idx)}")
    h = 1e-6; N = len(pb.fi); fi, bi = A.trapped_idx(pb); kf0, kb0 = A.kf_kb(pb)
    def Pk(g, dk):
        kf, kb = kf0.copy(), kb0.copy()
        for l, v in dk.items():
            j = d.lab.index(l); kf[fi[j]] += v; kb[bi[j]] -= v
        S_, nL = smat.star(d.Sd, N, smat.flat(kf, kb, g), N); S_, nL = smat.star(S_, nL, d.Sd, N)
        t, r = A.flux(pb, S_); return float(abs(t[d.m, d.n])**2)
    for kind, x in gaps:
        g = x * d.lam0; S = {l: (Pk(g, {l: h}) - Pk(g, {l: -h})) / (2 * h) for l in d.lab}
        est = {mesh: float(sum(S[l] * (js["meshes"][mesh]["k"][l] - d.k[d.lab.index(l)]) for l in d.lab)) for mesh in ("coarse", "fine")}
        js["sens"].append(dict(kind=kind, g_over_lambda0=x, dPdk=S, gap_phase_estimate=est))
        P(f"  {kind}, g/lambda0 {x:.4f}: dP/dk (h) " + ", ".join(f"{l} {S[l]:+.4f}" for l in d.lab)
          + f"; gap-phase estimate of P_indep - P_SEM: coarse {est['coarse']:+.2e}, fine {est['fine']:+.2e}")
    json.dump(js, open(os.path.join(OUT, "Bb_ports.json"), "w"), indent=1)


def expectI():
    P = writer(os.path.join(OUT, "prediction_Bb.txt")); stamp = now(); js = dict(written_utc=stamp, tol=TOL, gaps=[])
    po = json.load(open(os.path.join(OUT, "Bb_ports.json")))
    pred, pb, d, gaps = caseB1(); F = SB.Full(d)
    P(f"Task B(b) and B(c) prediction (docs/27), written {stamp}, before any set-B independent two-dip run and any set-B substrate-depth run.")
    P("Related results seen before this file: the docs/26 set-B SEM sweep (B_setB_compare.txt) and the paper-1 one-dip set-B check with")
    P("the independent code (paper/data/indep.json, x12_TC20: +1.2e-3 coarse, +3.5e-4 fine, at a different width and frequency); the")
    P("independent port wavenumbers and the gap-phase sensitivity of out/closure/Bb_ports.txt.\n")
    P(f"B(b).  Set B, b1 -> b2, Omega {pb.Om:.6f} (r_B {R_B:.6f}), s/lambda0 {pred['s_over_lambda0']} (docs/26).  Independent FEM: indep_twodip.TwoDip")
    P("(unchanged) with the set-B layer inserted by the paper-1 function chk2.indep_media(tang_cao(20)); meshes coarse (hx 0.17 h, 4/7/4 rows)")
    P("and fine (hx 0.12 h, 6/10/6), those of docs/24.  Expected P = SEM full-trace cascade M3 (scan mesh, Ls 3 h), the docs/26 reference.")
    P("| gap | g/lambda0 | expected P (SEM M3) | tolerance |")
    P("|---|---|---|---|")
    for kind, x in gaps:
        t3, R3, rad3 = F.M3(x * d.lam0); Ps = float(abs(t3[d.n])**2)
        js["gaps"].append(dict(kind=kind, g_over_lambda0=x, P_expected=Ps, outside_SEM=float(rad3)))
        P(f"| {kind} | {x:.4f} | {Ps:.6f} | {TOL:.0e} |")
    se = {s["kind"]: s["gap_phase_estimate"] for s in po["sens"]}
    P(f"""
Prediction B(b): |P_indep - P_SEM| <= 5e-3 at both gaps on both meshes (4 comparisons).  Failure: any difference above 5e-3.
The tolerance will not be changed after the run.
Expected size (estimate, not a bound): the gap-phase part from the port wavenumbers is {se[gaps[0][0]]['coarse']:+.1e} (coarse) and
{se[gaps[0][0]]['fine']:+.1e} (fine) at the maximum, {se[gaps[1][0]]['coarse']:+.1e} and {se[gaps[1][0]]['fine']:+.1e} at the slope gap.  The error inside the dips
is not estimated from first principles; from the lower pair of set A (docs/24, docs/26: extrema within 4.8e-4, slope points up to
5.4e-3 coarse and 1.0e-3 fine) the expectation is a few 1e-4 at the maximum and up to about 5e-3 at the slope gap on the coarse mesh,
about 1e-3 on the fine mesh.  The coarse slope point is therefore the comparison most likely to fail.
Resource rule: single thread; a run above 7 GB or 60 min for one gap is stopped and reported, not made smaller.

B(c).  Set B at r_B, one two-dip gap: the first M3 maximum of docs/26, g/lambda0 {gaps[0][1]:.4f} (B_setB_compare.json), SEM full trace, Ls = 3, 6,
12 h with PML 2 Ls/3 and the scan element sizes (followup_power.cfg_Ls, as in docs/23 and docs/24).
Known before the run: at Ls 3 h four modes are trapped, b0-b3 (b3 k h 5.488175).  The substrate limiting wavenumber is
Omega / c_lim = {pb.Om / 1.14961130:.4f} /h (c_lim / c_L = 1.14961130 as in followup_upLs.py), so b3 is below the limiting speed and is a guided
branch of the half-space, not a substrate mode; the fourth guided branch is therefore already trapped at Ls 3 h for set B at this
frequency, and the question of B(c) becomes whether a fifth one (b4) appears.
Expectation (not a pass mark): no further mode (b4) becomes trapped at Ls 6 or 12 h; the partner power changes by less than 1e-3 and the
power outside the trapped modes by less than 2e-3.  Refuted if a fifth trapped mode appears with more than 1e-3 of the power, or the partner
changes by more than 1e-2.""")
    js["Bc"] = dict(g_over_lambda0=gaps[0][1], Ls=[3, 6, 12], k_lim=float(pb.Om / 1.14961130))
    json.dump(js, open(os.path.join(OUT, "prediction_Bb.json"), "w"), indent=1)


def indep_run(mesh):
    import indep_twodip as IT
    P = writer(os.path.join(OUT, f"Bb_indep_{mesh}.txt")); res = []
    pr = json.load(open(os.path.join(OUT, "prediction_Bb.json")))
    pred, pb, d, gaps = caseB1(); F = SB.Full(d); m, n = d.m, d.n; t0 = time.time()
    indep_media(K.tang_cao(20))
    P(f"Task B(b): independent FEM, set B, b1 -> b2, mesh {mesh} {IT.MESHES[mesh]} (prediction out/closure/prediction_Bb.txt, written {pr['written_utc']}).")
    T2 = IT.TwoDip(mesh, float(pb.Om), float(d.s), (d.k / (2 * np.pi)).tolist())
    kI = T2.pt.k[T2.idx].real
    P(f"blocks built in {time.time() - t0:.0f} s; port k h " + ", ".join(f"{l} {k:.6f}" for l, k in zip(d.lab, kI)) + f"; picks distinct {len(set(T2.idx)) == len(T2.idx)}")
    one = T2.solve(0.0, ndips=1)
    P(f"one dip: T b1->b2 indep {one['T'][m, n]:.6f}, SEM {abs(d.t1[m, n])**2:.6f}")
    for p in pr["gaps"]:
        t1 = time.time(); g = p["g_over_lambda0"] * d.lam0; q = T2.solve(g); Pi = float(q["T"][m, n]); df = Pi - p["P_expected"]
        rec = dict(kind=p["kind"], mesh=mesh, g_over_lambda0=p["g_over_lambda0"], P_indep=Pi, P_expected=p["P_expected"], diff=df,
                   within_tol=bool(abs(df) <= TOL), outside_indep=float(q["rad"][m]), outside_SEM=p["outside_SEM"], R_indep=float(q["R"][m].sum()),
                   ncols=int(q["ncols"]), ndof_equiv=int(q["ndof_equiv"]), cond=float(q["cond"]), seconds=time.time() - t1, peak_rss_GB=rss_gb(),
                   kh_indep=[float(v) for v in kI], one_dip_indep=float(one["T"][m, n]), one_dip_SEM=float(abs(d.t1[m, n])**2))
        res.append(rec)
        P(f"{p['kind']} g/lambda0 {p['g_over_lambda0']:.4f}: P indep {Pi:.6f}, SEM {p['P_expected']:.6f}, diff {df:+.2e} ({'within' if rec['within_tol'] else 'EXCEEDS'} 5e-3);"
          f" outside-trapped indep {rec['outside_indep']:.4f} SEM {p['outside_SEM']:.4f}; {rec['ncols']} columns; {rec['seconds']:.0f} s, peak RSS {rec['peak_rss_GB']:.2f} GB")
        json.dump(dict(results=res), open(os.path.join(OUT, f"Bb_indep_{mesh}.json"), "w"), indent=1)
    P(f"total wall time {time.time() - t0:.0f} s, peak resident memory {rss_gb():.2f} GB (single thread)")


# ------------------------------------------------------------------ B(c)
def Ls_run():
    import followup_power as FP
    P = writer(os.path.join(OUT, "Bc_Ls.txt")); js = {}
    pr = json.load(open(os.path.join(OUT, "prediction_Bb.json"))); x = pr["Bc"]["g_over_lambda0"]
    pred = json.load(open(os.path.join(ROB, "prediction_setB.json")))["setB"]
    P(f"Task B(c): set B substrate depth, b1 -> b2 at r_B, s/lambda0 {pred['s_over_lambda0']}, one gap g/lambda0 {x} (first M3 maximum of docs/26).")
    P(f"SEM full-trace cascade (M3).  Prediction/expectation: out/closure/prediction_Bb.txt (written {pr['written_utc']}).  Fractions of the incident power.\n")
    base = None
    for Ls in pr["Bc"]["Ls"]:
        t0 = time.time(); cfg = FP.cfg_Ls(Ls); ref, pb = setB(R_B, cfg)
        lab = [pb.lab[i] for i in pb.fp]
        d = B.OneDip(pb, pred["s_over_lambda0"], "b1", "b2"); F = SB.Full(d); g = x * d.lam0
        t, r = A.flux(pb, A.cascade_modal(pb, d.Sd, g)); T = np.abs(t[d.m])**2; Rr = np.abs(r[d.m])**2
        par = float(T[d.n]); out = float(1 - T.sum() - Rr.sum())
        known = ["b0", "b1", "b2", "b3"]; extra = [l for l in lab if l not in known]
        kmap = {pb.lab[i]: float(pb.md.k[i].real) for i in pb.fp}
        rec = dict(cfg={a: cfg[a] for a in ("p", "nL", "nS", "nP", "Ls", "Lp")}, trapped=kmap, extra=extra, T={l: float(T[j]) for j, l in enumerate(lab)},
                   partner=par, outside=out, outside_b0_b3=float(1 - sum(T[j] for j, l in enumerate(lab) if l in known) - Rr.sum()),
                   R=float(Rr.sum()), one_dip_partner=float(abs(d.t1[d.m, d.n])**2), seconds=time.time() - t0)
        js[f"Ls{Ls}"] = rec
        if base is None: base = rec
        P(f"Ls {Ls} h {rec['cfg']}: trapped " + ", ".join(f"{l} {k:.6f}" for l, k in kmap.items()) + f"; further trapped modes: {extra if extra else 'none'}")
        P(f"   one-dip partner {rec['one_dip_partner']:.6f}; two-dip: partner {par:.6f} (change from Ls 3: {par - base['partner']:+.2e}); T into further trapped modes "
          f"{ {l: rec['T'][l] for l in extra} if extra else '-'}; outside the trapped modes {out:.6f}; outside b0-b3 {rec['outside_b0_b3']:.6f}; R {rec['R']:.1e}; {rec['seconds']:.0f} s")
        json.dump(js, open(os.path.join(OUT, "Bc_Ls.json"), "w"), indent=1)
    P(f"\nmax |partner(Ls) - partner(3)| {max(abs(v['partner'] - base['partner']) for v in js.values()):.2e}; "
      f"max |outside b0-b3 (Ls) - (3)| {max(abs(v['outside_b0_b3'] - base['outside_b0_b3']) for v in js.values()):.2e}")


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "indep": indep_run(sys.argv[2])
    else: {"predict2": predict2, "sweep2": sweep2, "ports": ports, "expectI": expectI, "Ls": Ls_run}[a]()
