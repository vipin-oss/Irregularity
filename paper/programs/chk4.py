"""Extension of check 1: r beyond 0.915 and local refinement of the long-width x34 optimum (s/lambda0 <= 120)."""
import json
from scipy.optimize import minimize
from pcommon import *
p = os.path.join(DATA, "x34_cont.npz"); z = np.load(p); rs, xs, M = list(z["r"]), z["s"], list(z["T"])
for r in (0.920, 0.925, 0.930):
    if any(abs(r - q) < 1e-9 for q in rs): continue
    a = At("CLEVITE", "x34", r); v = [a.T(x) for x in xs]; rs.append(r); M.append(v)
    np.savez(p, r=rs, s=xs, T=np.array(M)); q = int(np.argmax(v)); print(f"r {r:.3f}: {v[q]:.4f} at {xs[q]:.0f}", flush=True)
M = np.array(M); i, j = np.unravel_index(np.argmax(M), M.shape); x0 = np.array([rs[i], xs[j]])
f = lambda y: -At("CLEVITE", "x34", y[0]).T(y[1]) if (0.8 <= y[0] <= 1.5 and 2 <= y[1] <= 120) else 0.0
m = minimize(f, x0, method="Nelder-Mead", options=dict(initial_simplex=[x0, x0 + (0.003, 0), x0 + (0, 0.8)], xatol=5e-4, fatol=1e-6, maxiter=120))
a = At("CLEVITE", "x34", m.x[0]); o = a.solve(m.x[1]); i, j = a.pos(a.inc), a.pos(a.out)
res = json.load(open(os.path.join(DATA, "optima.json")))
res["x34_CLEVITE_long"] = dict(set="CLEVITE", case="x34", x0=list(x0), r=float(m.x[0]), s=float(m.x[1]), partner=float(o["T"][i, j]),
    same=float(o["T"][i, i]), radiated=float(o["rad"][i]), r_bounds=[0.8, 1.5], s_bounds=[2, 120], success=bool(m.success),
    message=str(m.message), nit=int(m.nit), nfev=int(m.nfev), interior=bool(2.05 < m.x[1] < 119.9))
json.dump(res, open(os.path.join(DATA, "optima.json"), "w"), indent=1); print(res["x34_CLEVITE_long"])
