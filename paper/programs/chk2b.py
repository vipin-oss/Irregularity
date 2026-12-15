"""Check 3: independent FEM (wp4/indep.py, scikit-fem, own material tables and Floquet ports) at the principal optima.
Check 4: identity of incident/partner in the corrected Tang-Cao temperature scenario where trapped modes go 4 -> 3."""
import json
from pcommon import *
import indep
opt = json.load(open(os.path.join(DATA, "optima.json")))
def indep_media(m):
    lay = dict(C=indep.voigt_c(m["c11"], m["c12"], m["c13"], m["c33"], m["c44"], m["c66"]), e=indep.piezo(m["e31"], m["e33"], m["e15"]),
               h=indep.piezo(0, 0, 0), eps=np.diag([m["eps11"], m["eps11"], m["eps33"]]), mu=np.diag([m["mu11"], m["mu11"], m["mu33"]]), rho=m["rho"])
    indep.MEDIA = [indep.rotate(lay, indep.GAMMA), SUB_I]
    indep.KS = [indep.stiffness(x) for x in indep.MEDIA]; indep.RHOS = [x["rho"] / indep.C0 * (indep.CL**2) for x in indep.MEDIA]
SUB_I = indep.MEDIA[1]; ORIG = (indep.MEDIA, indep.KS, indep.RHOS)
out = json.load(open(os.path.join(DATA, "indep.json")))
for tag in ("x34_CLEVITE_long", "x34_CLEVITE_w40"):
    o = opt[tag]; a = At(o["set"], o["case"], o["r"]); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out)
    kt = s["k"].real / (2 * np.pi)
    if o["set"] == "CLEVITE": indep.MEDIA, indep.KS, indep.RHOS = ORIG      # indep's own typed-in constants
    else: indep_media(tang_cao(20))
    for name, mesh in (("coarse", dict(hx=0.17, nl=4, ns=7, npml=4)), ("mid", dict(hx=0.14, nl=5, ns=8, npml=5))):
        if f"{tag}_{name}" in out: continue
        M = indep.Model(**mesh)
        res = indep.solve(M, a.Om, 0.3, o["s"] / a.kt, kt, pt=indep.Ports(M, a.Om))   # width in h units = (s/lambda0)/kt_ref, as core.solve
        out[f"{tag}_{name}"] = dict(partner=float(res["T"][i, j]), same=float(res["T"][i, i]), ndof=int(res["ndof"]),
                                    sem_partner=float(s["T"][i, j]), diff=float(res["T"][i, j] - s["T"][i, j]))
        print(tag, name, out[f"{tag}_{name}"], flush=True)
        json.dump(out, open(os.path.join(DATA, "indep.json"), "w"), indent=1)
