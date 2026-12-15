"""Supplementary tables S1 and S3 from stored JSON (S2 is table_rad.tex from make_tables.py)."""
import json, os, numpy as np
from pcommon import DATA
M = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "manuscript")
c = json.load(open(os.path.join(DATA, "sem_conv_long.json"))); pc = json.load(open(os.path.join(DATA, "port_checks.json"))); cf = json.load(open(os.path.join(DATA, "complex_fem_vs_sem.json")))
lab = {"base": "scan settings ($p=5$)", "p6": "$p=6$", "p7": "$p=7$", "elements 3/unit": "three elements per unit length", "Ls4.5": "$L_s=4.5h$", "PML beta 6": r"$\beta=6$"}
t = [r"\begin{table}[tbp]\centering\small", r"\caption{Sensitivity of the long-dip partner power ($M_3\to M_4$, set A, $\Omega/\Omega_0=0.9206$, $s/\lambda_0=58.6$) to the spectral-element discretisation, and the reciprocity defect $|T_{34}-T_{43}|$.}\label{tab:S1}",
     r"\begin{tabular}{lccc}\toprule", r"Setting & Partner power & Radiated & Reciprocity defect\\\midrule"]
for k, l in lab.items():
    v = c[k]; t.append(f"{l} & {v['partner']:.5f} & {v['rad']:.5f} & ${v['recip']:.1e}$\\\\".replace("e-0", r"\times10^{-").replace("e-", r"\times10^{-") .replace("$", "$", 1))
t[-6:] = [x if "times" not in x else x.replace("$\\times", "$").replace("\\times10^{-", "\\times10^{-") for x in t[-6:]]
t += [r"\bottomrule\end{tabular}\end{table}"]
# fix exponent formatting properly
def f(x):
    m, e = f"{x:.1e}".split("e"); return f"${m}\\times10^{{{int(e)}}}$"
t = t[:3 + 1]
for k, l in lab.items():
    v = c[k]; t.append(f"{l} & {v['partner']:.5f} & {v['rad']:.5f} & {f(v['recip'])}\\\\")
t += [r"\bottomrule\end{tabular}\end{table}"]
open(os.path.join(M, "table_S1.tex"), "w").write("\n".join(t) + "\n")
fl = lambda k: pc[k]
r = [r"\begin{table}[tbp]\centering\footnotesize", r"\caption{Checks of the port operators for the long-dip operating point. (a) Flat guide ($H_0=0$), incident mode $M_3$ (upper pair) or $M_1$ (lower pair) transmitted without conversion. (b) Partner power and phase for three distances of the ports from the dip. (c) Complex partner amplitude of the independent finite-element program (FEM) compared with the spectral-element solver (SEM, scan settings), with the same reference plane.}\label{tab:S3}",
     r"\begin{tabular}{lccccc}\toprule", r"(a) Flat guide & $|T-1|$ & Reflection & Conversion & Radiated & Phase (rad)\\\midrule"]
for k, l in (("flat_x34_s58.6", r"$M_3$, $s/\lambda_0=58.6$"), ("flat_x34_s10.0", r"$M_3$, $s/\lambda_0=10$"), ("flat_x12_s58.6", r"$M_1$, $s/\lambda_0=58.6$"), ("flat_x12_s10.0", r"$M_1$, $s/\lambda_0=10$")):
    v = pc[k]; r.append(f"{l} & {f(abs(v['T_same_minus_1']))} & {f(v['reflected'])} & {f(max(v['conv_other_max'],1e-12))} & {f(max(v['radiated'],1e-12))} & {v['phase_t_same']:.1e}\\\\")
r += [r"\midrule (b) Port distance & Partner power & Phase (rad) & Radiated & & \\\midrule"]
for k, l in (("margin_0.5", "$0.5h$"), ("margin_1.0", "$h$"), ("margin_2.0", "$2h$")):
    v = pc[k]; r.append(f"{l} & {v['partner']:.6f} & {v['phase_partner']:.4f} & {v['radiated']:.5f} & & \\\\")
r += [r"\midrule (c) FEM mesh $h_x/h$ & $|t_{\rm FEM}-t_{\rm SEM}|$ & Phase difference & $|t_{\rm FEM}|^2$ & $|t_{mn}-t_{nm}|$ & \\\midrule"]
v = pc["complex_sem_vs_fem_hx0.14"]; r.append(f"0.140 & {v['abs_diff_partner']:.4f} & ${v['phase_diff_partner_deg']:.2f}^\\circ$ & -- & {f(v['complex_symmetry_fem'])} & \\\\")
for k, h in (("fine_2", "0.100"), ("fine_3", "0.085")):
    v = cf[k]; r.append(f"{h} & {v['dt_partner_vs_scan']:.4f} & ${v['phase_diff_deg_vs_scan']:.2f}^\\circ$ & {v['T']:.5f} & {f(v['csym'])} & \\\\")
r += [r"\bottomrule\end{tabular}\end{table}"]
open(os.path.join(M, "table_S3.tex"), "w").write("\n".join(r) + "\n")
print("ok")
