"""Complex partner and same-mode amplitudes, SEM vs the independent FEM on its two finest meshes (column-chain solver) at the long-dip optimum.
Mode phases: eigenvector phase fixed by the largest interface displacement component real positive in both solvers; amplitudes are referred to x1 = 0 with
each solver's own wavenumbers.  SEM reference: scan settings and refined settings (p = 6, Ls = 4.5h, beta = 6)."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code", "thermo_inclined", "wp4"))
import indep, indep_chain
from pcommon import *
o = json.load(open(os.path.join(DATA, "optima.json")))["x34_CLEVITE_long"]
out = {}
sem = {}
for lab, cfg in (("scan", SCAN), ("refined", dict(SCAN, p=6, Ls=4.5, beta=6.0))):
    a = At("CLEVITE", "x34", o["r"], cfg=cfg); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out)
    sem[lab] = dict(partner=complex(s["t"][i, j]), same=complex(s["t"][i, i]), T=float(s["T"][i, j]), refl=float(s["R"][i].sum()), rad=float(s["rad"][i]),
                    recip=float(abs(s["T"][i, j] - s["T"][j, i])), csym=float(abs(s["t"][i, j] - s["t"][j, i])), kt=(s["k"].real / (2 * np.pi)))
    out[f"sem_{lab}"] = {k: ([v.real, v.imag] if isinstance(v, complex) else v) for k, v in sem[lab].items() if k != "kt"}
a = At("CLEVITE", "x34", o["r"]); i, j = a.pos(a.inc), a.pos(a.out); kt = sem["scan"]["kt"]
for name, mesh in (("fine_2", dict(hx=0.10, nl=6, ns=9, npml=5)), ("fine_3", dict(hx=0.085, nl=7, ns=10, npml=5))):
    M = indep.Model(**mesh); q = indep_chain.solve(M, a.Om, 0.3, o["s"] / a.kt, kt, pt=indep.Ports(M, a.Om))
    d = dict(mesh=mesh, partner=[q["t"][i, j].real, q["t"][i, j].imag], same=[q["t"][i, i].real, q["t"][i, i].imag], T=float(q["T"][i, j]), refl=float(q["R"][i].sum()), rad=float(q["rad"][i]),
             recip=float(abs(q["T"][i, j] - q["T"][j, i])), csym=float(abs(q["t"][i, j] - q["t"][j, i])))
    for lab in ("scan", "refined"):
        d[f"dt_partner_vs_{lab}"] = float(abs(q["t"][i, j] - sem[lab]["partner"])); d[f"phase_diff_deg_vs_{lab}"] = float(np.degrees(np.angle(q["t"][i, j] / sem[lab]["partner"])))
        d[f"dt_same_vs_{lab}"] = float(abs(q["t"][i, i] - sem[lab]["same"]))
    out[name] = d; print(name, d, flush=True); json.dump(out, open(os.path.join(DATA, "complex_fem_vs_sem.json"), "w"), indent=1)
