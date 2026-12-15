"""Independent FEM, finer mesh at the long x34 point (memory-conscious: smaller substrate/PML, finer hx)."""
import json
from pcommon import *
import indep
o = json.load(open(os.path.join(DATA, "optima.json")))["x34_CLEVITE_long"]
a = At("CLEVITE", "x34", o["r"]); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out); kt = s["k"].real/(2*np.pi)
out = json.load(open(os.path.join(DATA, "indep.json")))
for name, mesh in (("fine_b", dict(hx=0.115, nl=5, ns=7, npml=4)),):
    M = indep.Model(**mesh); res = indep.solve(M, a.Om, 0.3, o["s"]/a.kt, kt, pt=indep.Ports(M, a.Om))
    out[f"x34_CLEVITE_long_{name}"] = dict(partner=float(res["T"][i, j]), same=float(res["T"][i, i]), ndof=int(res["ndof"]), sem_partner=float(s["T"][i, j]), diff=float(res["T"][i, j]-s["T"][i, j]))
    print(name, out[f"x34_CLEVITE_long_{name}"], flush=True); json.dump(out, open(os.path.join(DATA, "indep.json"), "w"), indent=1)
