"""Tables 2 and 3 of the paper-2 draft.  Reads only stored outputs of code/thermo_inclined/temp_pilot/out/
(step1_flat.csv, step4_flatq.csv, step4_best.csv, step5_coupled_mode.csv, step5_curves.csv) and writes
paper2/manuscript/table_modes.tex and table_cm.tex.  Nothing is solved here.
Theta = 2 int_0^H0 |C21| dd is the trapezoid rule on the 61 stored depths of step5_curves.csv (as in make_figs.py)."""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "code", "thermo_inclined", "temp_pilot", "out")
MS = os.path.join(ROOT, "paper2", "manuscript")

s1 = pd.read_csv(os.path.join(OUT, "step1_flat.csv")).set_index("T_C")
fq = pd.read_csv(os.path.join(OUT, "step4_flatq.csv"))
cm = pd.read_csv(os.path.join(OUT, "step5_coupled_mode.csv"))
cv = pd.read_csv(os.path.join(OUT, "step5_curves.csv"))

# ---- Table 2: normal modes of the uniform structure
L = [r"\begin{table}[tbp]\centering\small",
     r"\caption{Normal modes of the uniform structure against temperature. Left: lower pair at the paper-1 frequency $r=1.0847$ (wavenumbers of $M_1$ and $M_2$, their difference and the number $N$ of trapped modes). Right: at the re-tuned frequency $r_{\rm best}$, the gap $\Delta k\,H$ of the pair and the frequency $r_x$ of the closest approach of the two branches in $r=1.0$--$1.3$. Upper block: lower pair $M_1,M_2$; lower block: upper pair $M_3,M_4$.}\label{tab:modes}",
     r"\begin{tabular}{rcccc|cccc}\toprule",
     r" & \multicolumn{4}{c|}{$r=1.0847$} & \multicolumn{4}{c}{$r=r_{\rm best}(T)$}\\",
     r"$T$ (\si{\celsius}) & $k_1H$ & $k_2H$ & $\Delta k\,H$ & $N$ & $r_{\rm best}$ & $\Delta k\,H$ & $r_x$ & $N$\\\midrule"]
for _, q in fq[fq.pair == "low"].sort_values("T_C").iterrows():
    T = int(q.T_C); a = s1.loc[T]
    L.append(f"{T} & {a.k_b1_h:.4f} & {a.k_b2_h:.4f} & {a.dk_h:.4f} & {int(a.n_trapped)} & {q.r_best:.3f} & {q.gap_h:.4f} & {q.r_x:.4f} & {int(q.n_trapped)}\\\\")
L.append(r"\midrule")
L.append(r" & \multicolumn{4}{c|}{} & $r_{\rm best}$ & $(k_3-k_4)H$ & $r_x$ & $N$\\\midrule")
for _, q in fq[fq.pair == "up"].sort_values("T_C").iterrows():
    rx = f"{q.r_x:.4f}" if q.r_x_interior else f"({q.r_x:.4f})$^{{a}}$"
    L.append(f"{int(q.T_C)} & & & & & {q.r_best:.3f} & {q.gap_h:.4f} & {rx} & {int(q.n_trapped)}\\\\")
L += [r"\bottomrule\end{tabular}",
      r"\\[1mm]{\footnotesize $^{a}$ End of the range $r=1.3$, not a minimum.}",
      r"\end{table}"]
open(os.path.join(MS, "table_modes.tex"), "w").write("\n".join(L) + "\n")

# ---- Table 3: coupled-mode prediction against the full solution
def theta(p, T):
    g = cv[(cv.pair == p) & (cv.T_C == T)].sort_values("d_h")
    return 2 * np.trapezoid(g.absC_h.values, g.d_h.values)

L = [r"\begin{table}[tbp]\centering\footnotesize",
     r"\caption{Coupled-mode prediction against the full solution at the best points. $\varepsilon=H_0/s$; $\Delta\varphi$ accumulated phase, Eq.~\eqref{eq:phase}; $\Theta$ coupling strength, Eq.~\eqref{eq:theta}; $P_{\rm Born}$ first Born iteration, Eq.~\eqref{eq:born}; $P_2$ two-mode model; $P_{\rm all}$ all trapped modes; $P_{\rm full}$ full numerical solution. Differences to $P_{\rm full}$ in parentheses.}\label{tab:cm}",
     r"\setlength{\tabcolsep}{3.5pt}",
     r"\begin{tabular}{lrcccccccc}\toprule",
     r"Pair & $T$ & $r$ & $s/\lambda_0$ & $\varepsilon$ & $\Delta\varphi$ & $\Theta$ & $P_{\rm Born}$ & $P_2$ & $P_{\rm all}$ & $P_{\rm full}$\\\midrule"]
L[3] = r"\begin{tabular}{lrccccccccc}\toprule"
for _, q in cm.sort_values(["pair", "T_C"]).iterrows():
    name = "lower" if q.pair == "low" else "upper"
    L.append(f"{name} & {int(q.T_C)} & {q.r:.3f} & {q.s_over_lambda0:.1f} & {q.eps:.4f} & {q.dphi:.3f} & {theta(q.pair, q.T_C):.3f} & {q.P_born:.3f} & "
             f"{q.P_2:.4f} ({q.d_2:+.4f}) & {q.P_all:.4f} ({q.d_all:+.4f}) & {q.P_sem:.4f}\\\\")
    if q.pair == "low" and q.T_C == 120:
        L.append(r"\midrule")
L += [r"\bottomrule\end{tabular}\end{table}"]
open(os.path.join(MS, "table_cm.tex"), "w").write("\n".join(L) + "\n")

# ---- New tables (branch paper2-refs-style, 2026-12-19): they only gather stored values that the draft
# gave in the running text; table_modes.tex and table_cm.tex above are unchanged.
s2 = pd.read_csv(os.path.join(OUT, "step2_sem.csv"))
bp = pd.read_csv(os.path.join(OUT, "step4_best.csv"))
rf = pd.read_csv(os.path.join(OUT, "step4_refine.csv"))
cp = pd.read_csv(os.path.join(OUT, "step4_compare.csv"))

# Table: detuning at the paper-1 frequency (three width choices)
L = [r"\begin{table}[htbp]\centering\small",
     r"\caption{Lower pair at the paper-1 frequency $r=1.0847$ for three choices of the width: the paper-1 width, the width rule $s(T)$ of Eq.~\eqref{eq:srule} and the best width at that frequency. $T_{12}$ partner power; $P_{1}$ power left in $M_1$; $P_{\rm refl}$ reflected power; $P_{\rm out}$ power outside the trapped modes.}\label{tab:detune}",
     r"\begin{tabular}{rlccccc}\toprule",
     r"$T$ (\si{\celsius}) & width & $s/\lambda_0$ & $T_{12}$ & $P_1$ & $P_{\rm refl}$ & $P_{\rm out}$\\\midrule"]
names = {"(a) paper-1 width": "paper-1", "(b) s(T) rule": "rule $s(T)$", "(c) local best width": "best"}
for T in (20, 70, 120):
    for _, q in s2[s2.T_C == T].iterrows():
        if T == 20 and q.case.startswith("(b)"):
            continue
        L.append(f"{T} & {names[q.case]} & {q.s_over_lambda0:.3f} & {q.partner_T12:.4f} & {q.left_in_b1:.4f} & \\num{{{q.reflected:.1e}}} & {q.outside:.6f}\\\\")
    if T != 120:
        L.append(r"\midrule")
L += [r"\bottomrule\end{tabular}",
      r"\\[1mm]{\footnotesize At \SI{20}{\celsius} the rule gives the paper-1 width.}",
      r"\end{table}"]
open(os.path.join(MS, "table_detune.tex"), "w").write("\n".join(L) + "\n")

# Table: best points along the re-tuning path, with the partner power at the fixed point
fixed = {("low", 20): s2[(s2.T_C == 20) & s2.case.str.startswith("(a)")].partner_T12.iloc[0],
         ("low", 70): s2[(s2.T_C == 70) & s2.case.str.startswith("(a)")].partner_T12.iloc[0],
         ("low", 120): s2[(s2.T_C == 120) & s2.case.str.startswith("(a)")].partner_T12.iloc[0]}
up20 = bp[(bp.pair == "up") & (bp.T_C == 20)].iloc[0]
fixed[("up", 20)] = up20.partner
g = rf[(rf.pair == "up") & (rf.T_C == 70) & np.isclose(rf.r, up20.r_best) & np.isclose(rf.s_over_lambda0, up20.s_over_lambda0)]
fixed[("up", 70)] = g.partner.iloc[0]
L = [r"\begin{table}[htbp]\centering\small",
     r"\caption{Best points of the re-tuning search, Eq.~\eqref{eq:best}. $P_{\rm best}$ partner power at the best point; $P_{\rm fixed}$ partner power at the fixed point (lower pair: paper-1 point; upper pair: \SI{20}{\celsius} best point), given where it was solved; $P_{\rm inc}$ power left in the incident mode; $P_{\rm out}$ power outside the trapped modes; $N$ trapped modes.}\label{tab:best}",
     r"\begin{tabular}{lrccccccc}\toprule",
     r"Pair & $T$ (\si{\celsius}) & $r_{\rm best}$ & $s/\lambda_0$ & $P_{\rm best}$ & $P_{\rm fixed}$ & $P_{\rm inc}$ & $P_{\rm out}$ & $N$\\\midrule"]
for _, q in bp.sort_values(["pair", "T_C"]).iterrows():
    f = fixed.get((q.pair, int(q.T_C)))
    fs = f"{f:.4f}" if f is not None else "--"
    inc = f"{q.left_in_inc:.4f}" if q.pair == "low" else f"\\num{{{q.left_in_inc:.1e}}}"
    L.append(f"{'lower' if q.pair == 'low' else 'upper'} & {int(q.T_C)} & {q.r_best:.3f} & {q.s_over_lambda0:.1f} & {q.partner:.4f} & {fs} & {inc} & {q.outside:.4f} & {int(q.n_trapped)}\\\\")
    if q.pair == "low" and q.T_C == 120:
        L.append(r"\midrule")
L += [r"\bottomrule\end{tabular}\end{table}"]
open(os.path.join(MS, "table_best.tex"), "w").write("\n".join(L) + "\n")

# Table: flat-guide candidates for the best frequency
lab = {"r_x": "closest approach $r_x$", "r_cut_next": "cut-off of the next mode", "r_iso_gap": "constant gap",
       "r_cut_out": "cut-off of the partner", "r_iso_k_out": "constant partner wavenumber", "r_iso_k_inc": "constant incident wavenumber"}
L = [r"\begin{table}[htbp]\centering\small",
     r"\caption{Largest and mean difference $|\eta_q-\eta_{\rm best}|$ of the six flat-guide candidates over the temperatures solved (eleven for the lower pair, three for the upper pair). One grid step of $r$ is $0.0018$ in $\eta$.}\label{tab:cand}",
     r"\begin{tabular}{lcccc}\toprule",
     r" & \multicolumn{2}{c}{lower pair} & \multicolumn{2}{c}{upper pair}\\",
     r"Candidate & largest & mean & largest & mean\\\midrule"]
for c in ["r_x", "r_cut_next", "r_iso_gap", "r_cut_out", "r_iso_k_out", "r_iso_k_inc"]:
    a = cp[(cp.pair == "low") & (cp.candidate == c)].iloc[0]; b = cp[(cp.pair == "up") & (cp.candidate == c)].iloc[0]
    if c == "r_x":
        L.append(f"{lab[c]} & {a.max_abs_diff:.5f} & {a.mean_abs_diff:.5f} & ({b.max_abs_diff:.5f})$^{{a}}$ & ({b.mean_abs_diff:.5f})$^{{a}}$\\\\")
    else:
        L.append(f"{lab[c]} & {a.max_abs_diff:.5f} & {a.mean_abs_diff:.5f} & {b.max_abs_diff:.5f} & {b.mean_abs_diff:.5f}\\\\")
L += [r"\bottomrule\end{tabular}",
      r"\\[1mm]{\footnotesize $^{a}$ At \SI{120}{\celsius} the closest approach of the upper pair lies at the end of the range $r=1.3$, not at a minimum, so this candidate is not ranked for the upper pair.}",
      r"\end{table}"]
open(os.path.join(MS, "table_cand.tex"), "w").write("\n".join(L) + "\n")

print(open(os.path.join(MS, "table_modes.tex")).read()); print(open(os.path.join(MS, "table_cm.tex")).read())
