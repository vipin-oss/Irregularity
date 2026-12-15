"""Local SEM re-optimisation of the set-A M3->M4 long-dip peak under refined settings, plus a fine local map (SCAN settings)
for the figure.   python3 chk11_reopt.py map | reopt"""
import sys, os, json, time, numpy as np
from scipy.optimize import minimize
from pcommon import *
CFG = {"scan": dict(SCAN),
       "refined_A": dict(SCAN, p=6, Ls=4.5, beta=6.0),
       "refined_B": dict(SCAN, p=5, epu=3.0, Ls=4.5, Lp=2.5, beta=6.0, nS=5, nL=3)}
def T(cfgname, r, s):
    a = At("CLEVITE", "x34", r, cfg=CFG[cfgname]); return a.T(s)
if sys.argv[1] == "map":
    rs = np.round(np.arange(0.915, 0.9271, 0.002), 4); ss = np.arange(54.0, 63.1, 1.5)
    M = np.zeros((len(rs), len(ss)))
    for i, r in enumerate(rs):
        a = At("CLEVITE", "x34", r)
        for j, s in enumerate(ss): M[i, j] = a.T(s)
        print(r, M[i].max(), ss[M[i].argmax()], flush=True)
        np.savez(os.path.join(DATA, "map_x34_peak_zoom.npz"), r=rs, s=ss, T=M, done=i)
else:
    res = {}; fn = os.path.join(DATA, "reopt_long.json")
    for name in ("refined_A", "refined_B"):
        t0 = time.time(); n = [0]
        def f(v):
            n[0] += 1; val = T(name, v[0], v[1]); print(name, n[0], v, val, flush=True); return -val
        o = minimize(f, [0.9206, 58.6], method="Nelder-Mead", options=dict(xatol=2e-4, fatol=1e-6, initial_simplex=[[0.9206, 58.6], [0.9216, 58.6], [0.9206, 59.4]], maxfev=45))
        res[name] = dict(cfg=CFG[name], r=float(o.x[0]), s_over_lambda0=float(o.x[1]), T=float(-o.fun), nfev=int(o.nfev), seconds=round(time.time() - t0))
        json.dump(res, open(fn, "w"), indent=1)
    # evaluation of the scan-setting optimum under every setting
    ev = {}
    for name in CFG: ev[name] = float(T(name, 0.9206, 58.6))
    res["at_scan_optimum_0.9206_58.6"] = ev; json.dump(res, open(fn, "w"), indent=1)
