"""Sensitivity to the electrical surface condition: open (D2 = 0, used in the paper) versus metallised (phi = 0), set A.
(1) crossing frequency shift of each pair (flat-guide k(Omega)); (2) conversion at the paper's optimum operating point;
(3) local re-optimisation of (r, s) in the metallised case; penalty-independence check P = 1e5 vs 1e6."""
import sys, os, json, numpy as np
from scipy.optimize import minimize
import metal
from pcommon import *
out = {}; opt = json.load(open(os.path.join(DATA, "optima.json")))
def gap(case, r):
    a = At("CLEVITE", case, r); md = a.pb.md; k = np.sort(md.k[a.pb.fp].real)[::-1]      # trapped, descending
    return a, k
for kind, P in (("open", 0.0), ("metal", 1e5), ("metal", 1e6)):
    metal.set_surface(kind, P); tag = kind if kind == "open" else f"metal_P{P:g}"; res = {}
    for case, key in (("x12", "x12_CLEVITE"), ("x34", "x34_CLEVITE_long")):
        o = opt[key]; a = At("CLEVITE", case, o["r"])
        res[f"{case}_T_at_paper_optimum"] = float(a.T(o["s"])); res[f"{case}_trapped_at_r"] = int(a.n)
        # crossing frequency: Omega at which the two relevant branches are closest in kh (scan over Omega/Omega0)
        best = None
        for r in np.arange(0.85, 1.35, 0.01):
            aa = At("CLEVITE", case, r)
            if max(aa.inc, aa.out) >= aa.n: continue
            i, j = aa.pos(aa.inc), aa.pos(aa.out)
            kf = aa.pb.md.k[aa.pb.fp].real; d = abs(kf[i] - kf[j])
            if best is None or d < best[0]: best = (d, r)
        res[f"{case}_closest_approach"] = dict(dk=float(best[0]), r=float(best[1]))
        print(tag, case, res[f"{case}_T_at_paper_optimum"], res[f"{case}_closest_approach"], flush=True)
    out[tag] = res; json.dump(out, open(os.path.join(DATA, "surface_condition.json"), "w"), indent=1)
# re-optimisation in the metallised case (P = 1e5)
metal.set_surface("metal", 1e5)
for case, key, bounds in (("x12", "x12_CLEVITE", None), ("x34", "x34_CLEVITE_w40", None)):
    o = opt[key]; cr = out["metal_P100000"][f"{case}_closest_approach"]["r"]; sc = [o["s"], 10.0, 20.0]
    best = None
    for r0 in (cr - 0.06, cr - 0.03, cr):
        for s0 in (8.0, 10.0, 14.0) if case == "x12" else (12.0, 20.0, 30.0):
            a = At("CLEVITE", case, r0); v = a.T(s0)
            if best is None or v > best[0]: best = (v, r0, s0)
    f = lambda v: -At("CLEVITE", case, v[0]).T(v[1])
    res = minimize(f, [best[1], best[2]], method="Nelder-Mead", options=dict(xatol=2e-3, fatol=1e-5, maxfev=50, initial_simplex=[[best[1], best[2]], [best[1] + 0.01, best[2]], [best[1], best[2] + 0.6]]))
    out[f"metal_reopt_{case}"] = dict(start=[best[1], best[2], float(best[0])], r=float(res.x[0]), s=float(res.x[1]), T=float(-res.fun), nfev=int(res.nfev))
    print("reopt", case, out[f"metal_reopt_{case}"], flush=True); json.dump(out, open(os.path.join(DATA, "surface_condition.json"), "w"), indent=1)
