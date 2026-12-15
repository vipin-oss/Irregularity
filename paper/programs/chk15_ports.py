"""Port / lead consistency of the SEM solver and complex comparison with the fully discrete independent FEM leads.
(a) flat guide (H0 = 0): the dip solver must return unit transmission in the incident mode and no conversion, reflection or radiation;
    phase of t_mm against exp(i k_m * 0) (reference plane x1 = 0 on both sides) -> longitudinal mismatch of the SAFE port operator.
(b) port margin: long-dip optimum with margin 0.5, 1, 2 (in h).
(c) complex t (partner and same-mode) SEM vs FEM (column-chain, discrete Floquet-Bloch leads) at the long-dip optimum, hx = 0.14 mesh.
   Mode phases: both solvers fix the eigenvector phase by the largest interface displacement component real positive; amplitudes are referred to x1 = 0 with each solver's own wavenumbers."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code", "thermo_inclined", "wp4"))
import indep, indep_chain
from pcommon import *
out = {}
o = json.load(open(os.path.join(DATA, "optima.json")))["x34_CLEVITE_long"]
# (a) flat guide
for case, r in (("x34", o["r"]), ("x12", 1.0)):
    a = At("CLEVITE", case, r)
    for sl in (10.0, 58.6):
        s = a.solve(sl, H0=0.0); i = a.pos(a.inc)
        out[f"flat_{case}_s{sl}"] = dict(T_same_minus_1=float(s["T"][i, i] - 1), partner_T=float(s["T"][i, a.pos(a.out)]), conv_other_max=float(np.max(np.delete(s["T"][i], i))),
                                         reflected=float(s["R"][i].sum()), radiated=float(s["rad"][i]), phase_t_same=float(np.angle(s["t"][i, i])))
        print("flat", case, sl, out[f"flat_{case}_s{sl}"], flush=True)
# (b) margin
for m in (0.5, 1.0, 2.0):
    a = At("CLEVITE", "x34", o["r"], cfg=dict(SCAN, margin=m)); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out)
    out[f"margin_{m}"] = dict(partner=float(s["T"][i, j]), phase_partner=float(np.angle(s["t"][i, j])), radiated=float(s["rad"][i]))
    print("margin", m, out[f"margin_{m}"], flush=True)
json.dump(out, open(os.path.join(DATA, "port_checks.json"), "w"), indent=1)
# (c) complex comparison with FEM
a = At("CLEVITE", "x34", o["r"]); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out); kt = s["k"].real / (2 * np.pi)
M = indep.Model(hx=0.14, nl=5, ns=8, npml=5); q = indep_chain.solve(M, a.Om, 0.3, o["s"] / a.kt, kt, pt=indep.Ports(M, a.Om))
# the FEM t is indexed by the modes in order of kt (same as s['k'] ordering)
out["complex_sem_vs_fem_hx0.14"] = dict(sem_partner=[s["t"][i, j].real, s["t"][i, j].imag], fem_partner=[q["t"][i, j].real, q["t"][i, j].imag],
    abs_diff_partner=float(abs(s["t"][i, j] - q["t"][i, j])), sem_same=[s["t"][i, i].real, s["t"][i, i].imag], fem_same=[q["t"][i, i].real, q["t"][i, i].imag],
    abs_diff_same=float(abs(s["t"][i, i] - q["t"][i, i])), phase_diff_partner_deg=float(np.degrees(np.angle(q["t"][i, j] / s["t"][i, j]))),
    sem_reflected=float(s["R"][i].sum()), fem_reflected=float(q["R"][i].sum()),
    recip_sem=float(abs(s["T"][i, j] - s["T"][j, i])), recip_fem=float(abs(q["T"][i, j] - q["T"][j, i])),
    complex_symmetry_sem=float(abs(s["t"][i, j] - s["t"][j, i])), complex_symmetry_fem=float(abs(q["t"][i, j] - q["t"][j, i])))
print(out["complex_sem_vs_fem_hx0.14"], flush=True)
json.dump(out, open(os.path.join(DATA, "port_checks.json"), "w"), indent=1)
