"""Finer independent FEM at the set-A M3->M4 long-dip optimum with the column-chain (Schur) solver: no global factorisation.
Writes data/indep_long_chain.json after every mesh."""
import sys, os, time, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code", "thermo_inclined", "wp4"))
import indep, indep_chain
from pcommon import *
o = json.load(open(os.path.join(DATA, "optima.json")))["x34_CLEVITE_long"]
a = At("CLEVITE", "x34", o["r"]); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out); kt = s["k"].real/(2*np.pi)
fn = os.path.join(DATA, "indep_long_chain.json")
out = json.load(open(fn)) if os.path.exists(fn) else {}
MESHES = [("mid_repro", dict(hx=0.14, nl=5, ns=8, npml=5)), ("fine_1", dict(hx=0.115, nl=5, ns=7, npml=4)),
          ("fine_2", dict(hx=0.10, nl=6, ns=9, npml=5)), ("fine_3", dict(hx=0.085, nl=7, ns=10, npml=5))]
for name, mesh in MESHES:
    if name in out: continue
    t0 = time.time(); M = indep.Model(**mesh); pt = indep.Ports(M, a.Om)
    q = indep_chain.solve(M, a.Om, 0.3, o["s"]/a.kt, kt, pt=pt)
    out[name] = dict(mesh=mesh, partner=float(q["T"][i, j]), same=float(q["T"][i, i]), reflected=float(q["R"][i].sum()), radiated=float(q["rad"][i]),
                     ncols=int(q["ncols"]), nface=int(q["nface"]), ndof_equiv=int(q["ndof_equiv"]), sem_partner=float(s["T"][i, j]),
                     diff=float(q["T"][i, j]-s["T"][i, j]), seconds=round(time.time()-t0))
    print(name, out[name], flush=True); json.dump(out, open(fn, "w"), indent=1)
