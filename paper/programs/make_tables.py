"""LaTeX tables generated from stored outputs (data/*.json, code/.../out/radiation.txt)."""
import json, os, re
from pcommon import *
M = os.path.join(ROOT, "paper", "manuscript")
def fmt(x):
    m, e = f"{x:+.1e}".split("e"); return f"{m}\\times10^{{{int(e)}}}"
# ---- long-dip independent FEM
fem = json.load(open(os.path.join(DATA, "indep_long_chain.json"))); old = json.load(open(os.path.join(DATA, "indep.json")))
rows = [("coarse", "0.170", "4/7/4", old["x34_CLEVITE_long_coarse"]["ndof"], old["x34_CLEVITE_long_coarse"]["partner"], old["x34_CLEVITE_long_coarse"]["diff"], "")]
for k, lab in (("mid_repro", "intermediate"), ("fine_1", "fine"), ("fine_2", "finer"), ("fine_3", "finest")):
    if k in fem:
        d = fem[k]; m = d["mesh"]; rows.append((lab, f"{m['hx']:.3f}", f"{m['nl']}/{m['ns']}/{m['npml']}", d["ndof_equiv"], d["partner"], d["diff"], d["nface"]))
t = ["\\begin{table}[tbp]\\centering\\small", "\\caption{Independent finite-element solutions of the long dip of Table~\\ref{tab:opt} ($M_3\\to M_4$, set A, $s/\\lambda_0=58.6$) on successively finer meshes. $h_x$ is the element size along the guide, the three integers are the numbers of element layers in the layer, the substrate and the absorbing layer, and the degrees of freedom are those of the complete discrete system. The difference refers to the spectral-element value $0.9706$ of the scan settings; with $p=6$, $L_s=4.5h$, $\\beta=6$ the spectral-element value at the same point is $0.9711$.}\\label{tab:longfem}",
     "\\begin{tabular}{lcccccc}\\toprule", "Mesh & $h_x/h$ & Layers & DOF & Cross-section DOF & Partner power & Difference\\\\\\midrule"]
for lab, hx, lay, nd, pw, df, nf in rows:
    t.append(f"{lab} & {hx} & {lay} & {nd:,} & {nf if nf else '--'} & {pw:.4f} & ${fmt(df)}$\\\\".replace(",", "\\,") )
t += ["\\bottomrule\\end{tabular}\\end{table}"]
open(os.path.join(M, "table_longfem.tex"), "w").write("\n".join(t) + "\n")
# ---- radiation accounting
ext = json.load(open(os.path.join(DATA, "radiation_chain.json")))
stored = []
for ln in open(os.path.join(OLD, "wp4", "out", "radiation.txt")):
    m = re.match(r"(x12|x34) H0 0.3 s/l (\d+): inferred radiated ([\d.]+) \| direct: PML absorption ([\d.]+) \+ non-guided end flux ([+\-\d.]+) = ([\d.]+) \| flux balance .*?([+\-][\d.e\-]+)$", ln.strip())
    if m and (m.group(1), m.group(2)) in (("x12", "5"), ("x12", "8"), ("x34", "5"), ("x34", "8")):
        stored.append((m.group(1), 1.0, float(m.group(2)), float(m.group(4)), float(m.group(5)), float(m.group(6)), float(m.group(3)), float(m.group(7))))
t = ["\\begin{table}[tbp]\\centering\\small", "\\caption{Radiated power from the flux accounting compared with the power deficit of the trapped channels. The direct value is the power absorbed in the perfectly matched layer plus the non-guided flux through the two end planes. The deficit is $1-\\sum T-\\sum R$ of the trapped channels; the closure of the two, listed in the text, is at most $5\\times10^{-13}$ (a test of the discrete accounting, not of the radiation condition). The first four rows are for set A on the production mesh ($\\Omega=\\Omega_0$), the last four are for the scan mesh.}\\label{tab:rad}",
     "\\begin{tabular}{llccccc}\\toprule", "Pair & $\\Omega/\\Omega_0$ & $s/\\lambda_0$ & PML absorption & Non-guided flux & Direct & Deficit \\\\\\midrule"]
for c, r, s, pa, ng, di, de, bal in stored:
    t.append(f"{'$M_1\\to M_2$' if c=='x12' else '$M_3\\to M_4$'} & {r:.4f} & {s:g} & {pa:.5f} & {ng:+.5f} & {di:.5f} & {de:.5f}\\\\")
for k, v in ext.items():
    t.append(f"$M_3\\to M_4$ & {v['r']:.4f} & {v['s_over_lambda0']:g} & {v['pml_absorption']:.5f} & {v['nonguided_right']+v['nonguided_left']:+.5f} & {v['direct']:.5f} & {v['deficit']:.5f}\\\\")
t += ["\\bottomrule\\end{tabular}\\end{table}"]
open(os.path.join(M, "table_rad.tex"), "w").write("\n".join(t) + "\n")
# ---- mechanism away from the reference frequency
d = json.load(open(os.path.join(DATA, "mech_detuned.json")))
t = ["\\begin{table}[tbp]\\centering\\small", "\\caption{$M_3\\to M_4$ conversion, set A, $H_0/h=0.3$: partner power of the full spectral-element solution (SEM) and of the coupled-mode models with $M_3,M_4$ only (pair), with $M_2,M_3,M_4$ and with all trapped modes. Each model entry gives the power and, in brackets, the modulus of the difference of its complex partner amplitude from the SEM amplitude.}\\label{tab:mech}",
     "\\begin{tabular}{ccccccc}\\toprule", "$\\Omega/\\Omega_0$ & $s/\\lambda_0$ & SEM & Radiated & Pair & $M_2$--$M_4$ & All modes\\\\\\midrule"]
for key, lab in (("x34_r1.0", "1"), ("x34_r0.9206", "0.9206")):
    for w, row in d[key]["widths"].items():
        if float(w) not in (10.0, 20.0, 30.0, 40.0, 58.6): continue
        f = lambda n: f"{row[n]['T']:.3f} ({row[n]['dt']:.3f})"
        t.append(f"{lab} & {float(w):g} & {row['sem_T']:.3f} & {row['radiated']:.3f} & {f('pair')} & {f('M2M3M4')} & {f('all')}\\\\")
    t.append("\\midrule" if lab == "1" else "")
t += ["\\bottomrule\\end{tabular}\\end{table}"]
open(os.path.join(M, "table_mech.tex"), "w").write("\n".join(t) + "\n")
print("tables written")
