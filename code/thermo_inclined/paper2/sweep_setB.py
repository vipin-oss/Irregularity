"""Paper 2, robustness (docs/26, task B): two-dip sweep for data set B, run AFTER the prediction commit
(predict_setB.py, out/robustness/prediction_setB.txt).

Same operating point as the prediction (set B layer built by the paper-1 code, r = 1.0847, s/lambda0 from the written
width).  Models: M3 full-trace modal cascade (reference), M2 trapped cascade, M0, M2f, M2f+s (sweepB.Full and
predict_B.OneDip, unchanged).  Grid 0-50 lambda0, step 0.02; M3 extrema refined by a bounded scalar search.  Judged
against criteria C1-C4 written in the prediction file.  All models share the element matrices and the one-dip
S-matrix (SEM): this tests the two-dip rule within one discretisation, not the discretisation.
Run: python3 sweep_setB.py -> out/robustness/B_setB_sweep.csv, B_setB_compare.txt, B_setB_compare.json, B_setB_sweep.png"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, numpy as np
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import predict_setB as PS           # set-B problem (paper-1 constants)
import sweepB as SB                 # Full (M3, M2), unchanged
B = PS.B
OUT = PS.OUT
PRED = json.load(open(os.path.join(OUT, "prediction_setB.json")))["setB"]
LO, HI, ST = 0.0, 50.0, 0.02


def main():
    t0 = time.time(); ref, pb = PS.setB_problem()
    d = B.OneDip(pb, PRED["s_over_lambda0"], "b1", "b2"); F = SB.Full(d); lam = d.lam0; m, n = d.m, d.n
    assert abs(pb.Om - PRED["Omega"]) < 1e-12 and d.lab == PRED["modes"]
    rows = []
    for x in np.arange(LO, HI + 1e-9, ST):
        g = x * lam; t3, R3, rad3 = F.M3(g); t2 = F.M2(g)
        rows.append((x, abs(t3[n])**2, abs(t3[m])**2, R3, rad3, abs(t2[n])**2, abs(d.M0(g))**2, abs(d.M2f(g))**2, abs(d.M2fs(g))**2))
    arr = np.array(rows)
    np.savetxt(os.path.join(OUT, "B_setB_sweep.csv"), arr, delimiter=",", comments="", fmt="%.10e",
               header="g_over_lambda0,P_M3,Pinc_M3,R_M3,rad_M3,P_M2,P_M0,P_M2f,P_M2fs")
    fP = lambda x: abs(F.M3(x * lam)[0][n])**2
    gs, v = arr[:, 0], arr[:, 1]; ex = {"max": [], "min": []}
    for i in range(1, len(gs) - 1):
        for kind, c in (("max", v[i] > v[i - 1] and v[i] >= v[i + 1]), ("min", v[i] < v[i - 1] and v[i] <= v[i + 1])):
            if c:
                sg = -1 if kind == "max" else 1
                o = minimize_scalar(lambda x: sg * fP(x), bounds=(gs[i - 1], gs[i + 1]), method="bounded", options=dict(xatol=1e-7))
                ex[kind].append((float(o.x), float(fP(o.x))))
    L = []; js = dict(extrema_M3=ex, seconds=None)
    def P(s=""): L.append(s); print(s, flush=True)
    P(f"Task B, set B: two-dip sweep (sweep_setB.py), run after the prediction (prediction_setB.txt, written {PRED['written_utc']}).")
    P(f"b1 -> b2, Omega {pb.Om:.6f} (r {PRED['r']:.6f}), s/lambda0 {PRED['s_over_lambda0']}, trapped {d.lab}, grid {LO:g}-{HI:g} lambda0 step {ST}")
    P(f"M3: {len(ex['max'])} maxima, {len(ex['min'])} minima; max R_M3 {arr[:, 3].max():.2e}; outside-trapped rad_M3 {arr[:, 4].min():.4f}-{arr[:, 4].max():.4f}")
    errs = {k: float(np.abs(arr[:, j] - arr[:, 1]).max()) for k, j in (("M2", 5), ("M0", 6), ("M2f", 7), ("M2f+s", 8))}
    errs20 = {k: float(np.abs(arr[gs >= 20, j] - arr[gs >= 20, 1]).max()) for k, j in (("M2", 5), ("M0", 6), ("M2f", 7), ("M2f+s", 8))}
    P("max |P_model - P_M3| on the grid (all g / g >= 20 lambda0): " + ", ".join(f"{k} {errs[k]:.2e} / {errs20[k]:.2e}" for k in errs))
    P("M3 maxima (g/lambda0, P): " + "; ".join(f"{g:.3f}, {p:.4f}" for g, p in ex["max"]))
    P("M3 minima (g/lambda0, P): " + "; ".join(f"{g:.3f}, {p:.1e}" for g, p in ex["min"]))
    js.update(max_abs_err=errs, max_abs_err_g20=errs20, R_M3_max=float(arr[:, 3].max()), rad_range=[float(arr[:, 4].min()), float(arr[:, 4].max())])
    def nearest(g, lst): return min(lst, key=lambda e: abs(e[0] - g)) if lst else (np.nan, np.nan)
    for key, pmx, pmn in (("M0", [(g, PRED["M0"]["P_max"]) for g in PRED["M0"]["max"]], [(g, PRED["M0"]["P_min"]) for g in PRED["M0"]["min"]]),
                          ("M2f", PRED["M2f"]["max"], PRED["M2f"]["min"]), ("M2f+s", PRED["M2f+s"]["max"], PRED["M2f+s"]["min"])):
        mx = [(g, p, *nearest(g, ex["max"])) for g, p in pmx]; mn = [(g, p, *nearest(g, ex["min"])) for g, p in pmn]
        c1 = max(abs(c - g) for g, _, c, _ in mn); c2 = max(abs(c - g) for g, _, c, _ in mx)
        c3 = max(abs(vc - p) for _, p, _, vc in mx); c4 = max(p for _, p in ex["min"])
        crit = dict(C1=(c1, c1 <= 0.5), C2=(c2, c2 <= 1.5), C3=(c3, c3 <= 0.06), C4=(c4, c4 < 1e-2))
        exp_ok = c1 <= 0.2 and c2 <= 0.6 and c3 <= 0.03 and c4 <= 1e-3
        P(f"\n{key}: predicted {len(pmx)} maxima / {len(pmn)} minima; M3 has {len(ex['max'])} / {len(ex['min'])}")
        P("   max: " + "; ".join(f"pred {g:.3f} ({p:.4f}) -> M3 {c:.3f} ({vc:.4f})" for g, p, c, vc in mx))
        P("   min: " + "; ".join(f"pred {g:.3f} ({p:.1e}) -> M3 {c:.3f} ({vc:.1e})" for g, p, c, vc in mn))
        P(f"   C1 minima position: max |dg| {c1:.3f} lambda0 (limit 0.5): {'pass' if crit['C1'][1] else 'FAIL'}")
        P(f"   C2 maxima position: max |dg| {c2:.3f} lambda0 (limit 1.5): {'pass' if crit['C2'][1] else 'FAIL'}")
        P(f"   C3 maximum values: max |dP| {c3:.3f} (limit 0.06): {'pass' if crit['C3'][1] else 'FAIL'}")
        P(f"   C4 M3 minima: largest {c4:.1e} (limit 1e-2): {'pass' if crit['C4'][1] else 'FAIL'}")
        P(f"   within the expected accuracy (0.2, 0.6, 0.03, 1e-3): {'yes' if exp_ok else 'no'}")
        js[key] = dict(max=mx, min=mn, criteria={k: [float(a), bool(b)] for k, (a, b) in crit.items()}, expected_ok=bool(exp_ok),
                       count_match=len(pmx) == len(ex["max"]) and len(pmn) == len(ex["min"]))
    allp = all(b for _, b in js["M0"]["criteria"].values())
    P(f"\nverdict (M0 against C1-C4): {'the two-dip rule holds for set B at this frequency' if allp else 'the two-dip rule FAILS for set B at this frequency'}")
    js["verdict_M0"] = allp; js["seconds"] = time.time() - t0
    P(f"run time {js['seconds']:.0f} s")
    open(os.path.join(OUT, "B_setB_compare.txt"), "w").write("\n".join(L) + "\n")
    json.dump(js, open(os.path.join(OUT, "B_setB_compare.json"), "w"), indent=1, default=float)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 3.6))
    for j, lab, sty in ((1, "M3 full trace", "k-"), (6, "M0 two-path (prediction)", "C1--"), (7, "M2f forward (prediction)", "C0:")):
        ax.plot(arr[:, 0], arr[:, j], sty, lw=1, label=lab)
    ax.set_xlabel("g / lambda0"); ax.set_ylabel("partner power b1 -> b2"); ax.set_title(f"set B, r = {PRED['r']:.4f}, s/lambda0 = {PRED['s_over_lambda0']}", fontsize=9)
    ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(OUT, "B_setB_sweep.png"), dpi=130)


if __name__ == "__main__":
    main()
