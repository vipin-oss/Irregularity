"""Paper 2 follow-up, task B: two-dip sweeps run AFTER the written-first prediction (predict_B.py, commit 7511681).

For each case the partner power P_n = |t_mn|^2 is computed with
  M3     full-trace modal cascade (all flat-guide modes at the junction; reference of this study)
  M2     trapped-mode cascade (forward and backward)
  M0     two-path closed form, M2f forward multimode over all trapped modes, M2f+s forward with the slow mode added
(the reduced models are the same functions as in predict_B.py).  M3 extrema are located on the grid and refined by a
bounded scalar search, then matched to the predicted extrema and judged against the failure criteria written in
out/followup/prediction_B.txt.  All models use the same element matrices and the same one-dip S-matrix, so the
comparison tests the cascade algebra and the model reduction, not the discretisation.
Run: python3 sweepB.py <case>   (case = up | low_half | low_r095); then python3 sweepB.py report
Outputs: out/followup/B_sweep_<case>.csv, B_sweep_<case>.json, B_compare.txt, B_compare.json, B_sweep.png"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A, predict_B as B
from sweep2 import sub_cascade
from scipy.optimize import minimize_scalar
C = A.C
OUT = B.OUT
PRED = json.load(open(os.path.join(OUT, "prediction_B.json")))
# (grid range, step) per case; up also gets a coarser 0-100 sweep for the extrema count
GRID = {"up": [(100.0, 140.0, 0.02), (0.0, 100.0, 0.05)], "low_half": [(50.0, 80.0, 0.02)], "low_r095": [(0.0, 50.0, 0.02)]}

def build(name):
    if name == "low_r095":
        ref = C.Problem("x12", C.SCAN)
        pb = C.Problem(cfg=C.SCAN, Om=PRED[name]["r"] * ref.Om, kt_ref=ref.kt_ref, b_inc=1)
        return B.OneDip(pb, PRED[name]["s_over_lambda0"], "b1", "b2")
    pb, sl, _, _ = A.case(name)
    inc, par = ("b3", "b4") if name == "up" else ("b1", "b2")
    return B.OneDip(pb, sl, inc, par, B.SLOW[name])

class Full:
    def __init__(self, d):
        self.d = d; pb = d.pb; self.fi, self.bi = A.trapped_idx(pb)
    def M3(self, g):
        t, r = A.flux(self.d.pb, A.cascade_modal(self.d.pb, self.d.Sd, g)); q = A.summary(t, r); m = self.d.m
        return t[m], q["R"][m].sum(), q["rad"][m]
    def M2(self, g):
        t, r = A.flux(self.d.pb, sub_cascade(self.d.pb, self.d.Sd, g, self.fi, self.bi)); return t[self.d.m]

def run(name):
    d = build(name); F = Full(d); lam = d.lam0; m, n = d.m, d.n
    t0 = time.time(); rows = []
    for lo, hi, st in GRID[name]:
        for x in np.arange(lo, hi + 1e-9, st):
            g = x * lam; t3, R3, rad3 = F.M3(g); t2 = F.M2(g)
            rows.append((x, abs(t3[n])**2, abs(t3[m])**2, R3, rad3, abs(t2[n])**2, abs(d.M0(g))**2, abs(d.M2f(g))**2, abs(d.M2fs(g))**2))
    rows.sort(key=lambda r: r[0]); arr = np.array(rows)
    _, u = np.unique(np.round(arr[:, 0], 6), return_index=True); arr = arr[u]
    hdr = "g_over_lambda0,P_M3,Pinc_M3,R_M3,rad_M3,P_M2,P_M0,P_M2f,P_M2fs"
    np.savetxt(os.path.join(OUT, f"B_sweep_{name}.csv"), arr, delimiter=",", header=hdr, comments="", fmt="%.10e")
    fP = lambda x: abs(F.M3(x * lam)[0][n])**2
    ex = {}
    for lo, hi, st in GRID[name]:
        sel = (arr[:, 0] >= lo - 1e-9) & (arr[:, 0] <= hi + 1e-9); gs, v = arr[sel, 0], arr[sel, 1]
        for kind in ("max", "min"):
            res = []
            for i in range(1, len(gs) - 1):
                c = (v[i] > v[i - 1] and v[i] >= v[i + 1]) if kind == "max" else (v[i] < v[i - 1] and v[i] <= v[i + 1])
                if c:
                    sg = -1 if kind == "max" else 1
                    o = minimize_scalar(lambda x: sg * fP(x), bounds=(gs[i - 1], gs[i + 1]), method="bounded", options=dict(xatol=1e-7))
                    res.append((float(o.x), float(fP(o.x))))
            ex[f"{lo:g}-{hi:g}_{kind}"] = res
    js = dict(case=name, extrema_M3=ex, R_M3_max=float(arr[:, 3].max()), rad_M3_range=[float(arr[:, 4].min()), float(arr[:, 4].max())],
              grids=GRID[name], seconds=time.time() - t0,
              max_abs_err={k: float(np.abs(arr[:, j] - arr[:, 1]).max()) for k, j in (("M2", 5), ("M0", 6), ("M2f", 7), ("M2f+s", 8))})
    json.dump(js, open(os.path.join(OUT, f"B_sweep_{name}.json"), "w"), indent=1)
    print(name, "done", round(js["seconds"]), "s", flush=True)

def match(pred, comp, kind):
    """for each predicted extremum, nearest computed extremum of the same kind."""
    out = []
    for g, v in pred:
        if not comp: out.append((g, v, None, None)); continue
        gc, vc = min(comp, key=lambda e: abs(e[0] - g)); out.append((g, v, gc, vc))
    return out

def report():
    L = []; js = {}
    def P(s=""): L.append(s); print(s)
    P("Task B comparison (sweepB.py), run after the prediction commit 7511681 (prediction_B.txt written 2026-12-16T17:37:06Z).")
    P("Partner power P_n after two identical dips; g = edge-to-edge gap in lambda0.  Errors are absolute (computed minus predicted).")
    P("All models share the element matrices and the one-dip S-matrix: this tests the cascade algebra and the reduction only.\n")
    for name in ("up", "low_half", "low_r095"):
        S = json.load(open(os.path.join(OUT, f"B_sweep_{name}.json"))); pr = PRED[name]; lo, hi = pr["range"]
        cmax = S["extrema_M3"][f"{lo:g}-{hi:g}_max"]; cmin = S["extrema_M3"][f"{lo:g}-{hi:g}_min"]
        P(f"{name}: {pr['inc']} -> {pr['partner']}, Omega {pr['Omega']:.6f}, s/lambda0 {pr['s_over_lambda0']}, range {lo:g}-{hi:g} lambda0")
        P(f"  M3: {len(cmax)} maxima, {len(cmin)} minima; max R_M3 on the swept grid {S['R_M3_max']:.2e}; rad_M3 {S['rad_M3_range'][0]:.4f}-{S['rad_M3_range'][1]:.4f}")
        P("  max |P_model - P_M3| on the swept grid: " + ", ".join(f"{k} {v:.2e}" for k, v in S["max_abs_err"].items()))
        rec = dict(n_M3_max=len(cmax), n_M3_min=len(cmin), M3_max=cmax, M3_min=cmin, sweep=S)
        models = [("M0", [(g, pr["M0"]["P_max"]) for g in pr["M0"]["max"]], [(g, pr["M0"]["P_min"]) for g in pr["M0"]["min"]]),
                  ("M2f", pr["M2f"]["max"], pr["M2f"]["min"]), ("M2f+s", pr["M2f+s"]["max"], pr["M2f+s"]["min"])]
        for key, pmx, pmn in models:
            mm = match(pmx, cmax, "max"); mn = match(pmn, cmin, "min")
            dgx = [abs(c - g) for g, v, c, _ in mm if c is not None]; dvx = [abs(vc - v) for g, v, _, vc in mm if vc is not None]
            dgn = [abs(c - g) for g, v, c, _ in mn if c is not None]; dvn = [abs(vc - v) for g, v, _, vc in mn if vc is not None]
            P(f"  {key:6s}: predicted {len(pmx)} max / {len(pmn)} min; |dg| max {max(dgx, default=np.nan):.3f} (maxima), "
              f"{max(dgn, default=np.nan):.3f} (minima); |dP| max {max(dvx, default=np.nan):.2e} (maxima), {max(dvn, default=np.nan):.2e} (minima)")
            for kind, lst in (("max", mm), ("min", mn)):
                P(f"      {kind}: " + "; ".join(f"pred {g:.3f} ({v:.4f}) -> M3 {c:.3f} ({vc:.4f})" for g, v, c, vc in lst if c is not None))
            rec[key] = dict(max=mm, min=mn, dg_max=max(dgx, default=None), dg_min=max(dgn, default=None),
                            dP_max=max(dvx, default=None), dP_min=max(dvn, default=None))
        # verdict against the written criteria
        if name == "up":
            r = rec["M2f"]; fail = []
            if r["dg_max"] > 0.5 or r["dg_min"] > 0.5: fail.append("an extremum off by more than 0.5 lambda0")
            if r["dP_max"] > 5e-3 or r["dP_min"] > 5e-3: fail.append("a value off by more than 5e-3")
            if len(pr["M2f"]["max"]) != len(cmax): fail.append("different number of maxima")
            exp_ok = r["dg_max"] <= 0.1 and r["dg_min"] <= 0.1 and r["dP_max"] <= 2e-3 and r["dP_min"] <= 2e-3
            c0 = S["extrema_M3"]["0-100_max"], S["extrema_M3"]["0-100_min"]
            P(f"  count over 0-100 lambda0: M3 {len(c0[0])} maxima, {len(c0[1])} minima; M2f predicted {pr['M2f_count']['n_max']}, {pr['M2f_count']['n_min']} (not blind)")
            rec["count_0_100"] = [len(c0[0]), len(c0[1])]
        else:
            r = rec["M0"]; fail = []
            if r["dg_min"] > 0.5: fail.append("a minimum off by more than 0.5 lambda0")
            if r["dg_max"] > 1.5: fail.append("a maximum off by more than 1.5 lambda0")
            if r["dP_max"] > 0.06: fail.append("a maximum value off by more than 0.06")
            if max(v for _, v in cmin) > 1e-2: fail.append("a minimum value above 1e-2")
            exp_ok = r["dg_min"] <= 0.2 and r["dg_max"] <= 0.6 and r["dP_max"] <= 0.03 and max(v for _, v in cmin) <= 1e-3
        verdict = ("FAILED: " + "; ".join(fail)) if fail else ("passed, within the expected accuracy" if exp_ok else "passed the failure test, outside the expected accuracy")
        P(f"  verdict ({'M2f' if name == 'up' else 'M0'} against the written criteria): {verdict}")
        if name == "low_r095":
            ok = min(v for _, v in cmax) > 0.9 and max(v for _, v in cmin) < 1e-2
            P(f"  half-conversion design rule at r = 0.95: M3 maxima {', '.join(f'{v:.4f}' for _, v in cmax)}; minima "
              f"{', '.join(f'{v:.1e}' for _, v in cmin)} -> {'confirmed' if ok else 'not confirmed'}")
            rec["design_rule"] = ok
        rec["verdict"] = verdict; js[name] = rec; P()
    open(os.path.join(OUT, "B_compare.txt"), "w").write("\n".join(L) + "\n")
    json.dump(js, open(os.path.join(OUT, "B_compare.json"), "w"), indent=1, default=float)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(8, 9))
    for a, name in zip(ax, ("up", "low_half", "low_r095")):
        arr = np.loadtxt(os.path.join(OUT, f"B_sweep_{name}.csv"), delimiter=",", skiprows=1); lo, hi = PRED[name]["range"]
        s = (arr[:, 0] >= lo) & (arr[:, 0] <= hi)
        for j, lab, sty in ((1, "M3 full trace", "k-"), (6, "M0 two-path", "C1--"), (7, "M2f forward", "C0:"), (8, "M2f+s", "C2-.")):
            a.plot(arr[s, 0], arr[s, j], sty, lw=1, label=lab)
        a.set_title(f"{name}: {PRED[name]['inc']} -> {PRED[name]['partner']}", fontsize=9); a.set_xlabel("g / lambda0"); a.set_ylabel("P partner")
    ax[0].legend(fontsize=7, ncol=4); fig.tight_layout(); fig.savefig(os.path.join(OUT, "B_sweep.png"), dpi=130)

if __name__ == "__main__":
    report() if sys.argv[1] == "report" else run(sys.argv[1])
