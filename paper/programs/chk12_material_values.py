"""Exact frequency/width behind the set-A upper-pair values quoted in the material-sensitivity discussion."""
import json, os, numpy as np
from scipy.optimize import minimize_scalar
from pcommon import *
out = {}
for case, name, tag, r in (("x34", "CLEVITE", "same", 1.0), ("x34", "CLEVITE", "own", 1.0028), ("x12", "CLEVITE", "same", 1.0), ("x12", "CLEVITE", "own", 1.0016),
                           ("x34", "TC20", "same", 1.0), ("x34", "TC20", "own", 1.2363), ("x12", "TC20", "same", 1.0), ("x12", "TC20", "own", 1.2084)):
    a = At(name, case, r)
    ss = np.arange(3.0, 40.01, 0.25) if (tag == "same" and name == "TC20") else np.arange(4.0, 9.01, 0.25)
    v = np.array([a.T(x) for x in ss]); i = int(v.argmax())
    o = minimize_scalar(lambda x: -a.T(x), bracket=(ss[max(i-1, 0)], ss[i], ss[min(i+1, len(ss)-1)]), tol=1e-4)
    # value at the fixed width s/lambda0 = 6.75 (first maximum of set A at Omega0) for reference
    out[f"{case}_{name}_{tag}"] = dict(r=r, grid_max=float(v.max()), grid_s=float(ss[i]), refined_s=float(o.x), refined_T=float(-o.fun), T_at_6p75=float(a.T(6.75)))
    print(case, name, tag, out[f"{case}_{name}_{tag}"], flush=True)
    json.dump(out, open(os.path.join(DATA, "material_values.json"), "w"), indent=1)
