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
     r"\caption{Normal modes of the uniform structure against temperature. Left: lower pair at the paper-1 frequency $r=1.0847$ (wavenumbers of $M_1$ and $M_2$, their difference and the number $N$ of trapped modes). Right: at the re-tuned frequency $r_{\rm best}$ of Section~\ref{sec:res_retune}, the gap $\Delta k\,H$ of the pair and the frequency $r_x$ of the closest approach of the two branches in $r=1.0$--$1.3$. Upper block: lower pair $M_1,M_2$; lower block: upper pair $M_3,M_4$.}\label{tab:modes}",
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
     r"\caption{Coupled-mode prediction against the full solution at the best points. $\varepsilon=H_0/s$; $\Delta\varphi$ accumulated phase, Eq.~\eqref{eq:phase}; $\Theta$ coupling strength, Eq.~\eqref{eq:theta}; $P_{\rm Born}$ first-order estimate, Eq.~\eqref{eq:born}; $P_2$ two-mode model; $P_{\rm all}$ all trapped modes; $P_{\rm full}$ full numerical solution. Differences to $P_{\rm full}$ in parentheses.}\label{tab:cm}",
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
print(open(os.path.join(MS, "table_modes.tex")).read()); print(open(os.path.join(MS, "table_cm.tex")).read())
