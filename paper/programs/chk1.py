"""Check 1: CLEVITE x34, continuation of the width search beyond s/lambda0 = 40, with frequency re-optimisation.
Check 2: optimiser bounds and termination status of every (frequency, width) optimum quoted in the paper."""
import json
from scipy.optimize import minimize
from pcommon import *
res = json.load(open(os.path.join(DATA, "optima.json"))) if os.path.exists(os.path.join(DATA, "optima.json")) else {}
lo_r, hi_r, lo_s = 0.8, 1.5, 2.0
def opt(name, case, x0, smax, tag):
    if tag in res: return
    f = lambda z: -At(name, case, z[0]).T(z[1]) if (lo_r <= z[0] <= hi_r and lo_s <= z[1] <= smax) else 0.0
    x0 = np.array(x0, float)
    m = minimize(f, x0, method="Nelder-Mead", options=dict(initial_simplex=[x0, x0 + (0.01, 0), x0 + (0, 0.6)], xatol=1e-3, fatol=1e-6, maxiter=200))
    r, s = m.x; a = At(name, case, r); o = a.solve(s); i, j = a.pos(a.inc), a.pos(a.out)
    res[tag] = dict(set=name, case=case, x0=list(x0), r=float(r), s=float(s), partner=float(o["T"][i, j]), same=float(o["T"][i, i]),
                    radiated=float(o["rad"][i]), r_bounds=[lo_r, hi_r], s_bounds=[lo_s, smax], success=bool(m.success),
                    message=str(m.message), nit=int(m.nit), nfev=int(m.nfev),
                    interior=bool(lo_r + 2e-3 < r < hi_r - 2e-3 and lo_s + 0.05 < s < smax - 0.05))
    print(tag, json.dumps(res[tag]), flush=True)
    json.dump(res, open(os.path.join(DATA, "optima.json"), "w"), indent=1)
opt("CLEVITE", "x12", (0.9096, 9.914), 40, "x12_CLEVITE")
opt("TC20", "x12", (1.0847, 9.707), 40, "x12_TC20")
opt("TC20", "x34", (1.0294, 17.875), 40, "x34_TC20")
opt("CLEVITE", "x34", (0.9046, 39.4), 40, "x34_CLEVITE_w40")
opt("CLEVITE", "x34", (0.9046, 40.5), 120, "x34_CLEVITE_w120")
# continuation: best width at each r near the old optimum, s/lambda0 up to 120
rs = np.array([0.895, 0.90, 0.905, 0.91, 0.915]); xs = np.arange(2.0, 120.01, 2.0)
M = list(np.load(os.path.join(DATA, "x34_cont.npz"))["T"]) if os.path.exists(os.path.join(DATA, "x34_cont.npz")) else []
for r in rs[len(M):]:
    a = At("CLEVITE", "x34", r); v = [a.T(x) for x in xs]; M.append(v)
    np.savez(os.path.join(DATA, "x34_cont.npz"), r=rs[:len(M)], s=xs, T=np.array(M))
    q = int(np.argmax(v)); print(f"r {r:.3f}: best sampled {v[q]:.4f} at s/l {xs[q]:.0f}", flush=True)
