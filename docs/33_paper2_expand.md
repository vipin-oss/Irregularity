# 33. Paper 2 expanded to a full research paper (branch paper2-expand)

Date: 2026-12-18. Branch `paper2-expand`, from `paper2-temperature-draft` (eef50a3). Not merged into main.

Request (author, 2026-12-18): about ten multi-panel figures, the mathematics and calculations set out in full,
about 35 pages (33 to 37) in the review layout, every added page mathematics, a calculation, a table or a figure.
No new physics, no new results, no new scattering (SEM/FEM) solve.

Commits, in the requested order:

1. `066eee2` ten multi-panel figures from stored data
2. `cd72cac` mathematical expansion
3. `3097604` captions, cross-references and page count
4. this file, the decision-log line in docs/06 and the README row

## 1. Result in numbers

- Cloud check build (pdflatex + bibtex, in a copy outside the repository): **35 pages**, 0 undefined references,
  0 overfull boxes, 0 red TODO boxes. The author builds the final PDF in Overleaf.
- Before this branch the draft had 19 pages and four figures.
- Pages per part (page where it starts): Section 1 (p. 1), 2 (p. 2), 3 (p. 9), 4 (p. 19), 5 (p. 20), 6 (p. 29),
  Appendix A (p. 30), B to D (p. 33), references (p. 34). Mathematics and calculations: Sections 2 and 3 with the
  worked example, about 16 pages (p. 2 to 19, less Fig. 1 and Table 1); the target was 12 to 15.
- Flat SAFE solves (uniform structure only): **157**, wall time **37.7 s** on 2 CPU
  (`paper2/programs/safe_extra.py`, report in `out/step7_safe_report.txt`). 62 for the lower-pair dispersion
  curves (2 temperatures x 31 frequencies), 93 for the upper pair (3 x 31), 2 for the mode shapes. Control against the
  stored step3 wavenumbers: largest difference 5.5e-10. No SEM or FEM solve was made.
- `make_tables.py` and `make_figs.py` were run again at the end: `derived_numbers.txt` (md5 f33eda2a...) and the table
  data are unchanged. The only table change is the caption of `table_modes.tex` (a section reference removed, in
  `make_tables.py`). The figure PDFs differ from commit 1 only in their creation date, so they were not committed again.
- grep: "radiated", "Akshaya", "Wang2023" do not occur in paper2/. No build file and no manuscript PDF was committed
  (the historical `paper2/manuscript/main.pdf` and `main.bbl` were not touched).

## 2. Figures and the stored files behind every panel

All files are in `code/thermo_inclined/temp_pilot/out/` unless stated. Style: STIX (Times-like) font, one width for
all figures, vector PDF plus PNG, panel letters inside the panels, Okabe-Ito colours, and the same colour and line
style for the same temperature in every figure (20 C blue solid, 70 C green dashed, 120 C vermillion dash-dot).

| Fig. | File | Panels and stored data |
|---|---|---|
| 1 | fig01_geometry | (a) layer, dip d(x1)=H0(1-4x1^2/s^2), substrate, ports, absorbing layer; (b) axes and inclined poling, gamma=45 deg. Drawing only. |
| 2 | fig02_checks | (a) SEM minus independent FEM on the meshes: step3_indep.csv (lower), step6_indep_upper.csv (upper, three meshes); (b) reciprocity defect: step4_best.csv; (c) energy closure: step4_checks.txt (lower), step6_energy_upper.csv (upper); (d) power outside the trapped modes, SEM and direct: the same two files. |
| 3 | fig03_modes | (a) k_nH of M0 to M3 against r at 20 and 120 C: step7_flat_dispersion.csv (new SAFE); (b) gap, k1H, k2H against T at r=1.0847: step1_flat.csv; (c) gap against r at 20, 70, 120 C: step6_fig1b_gap_curves.csv; (d) phase and group speed of M1, M2: step3_flat.csv (spline in r). |
| 4 | fig04_shapes | u3, phi_hat, psi_hat, u2 of M1 and M2 across the thickness at r=1.0847, 20 and 120 C: step7_mode_shapes.csv (new SAFE, unit power flow). |
| 5 | fig05_detuning | (a) partner power against width at r=1.0847: step2_width_scan.csv; (b)-(d) partner power, power left in M1, power outside against T for the paper-1 width, the width rule and the best width: step2_sem.csv. |
| 6 | fig06_maps | (a)-(c) partner power maps over (r, s/lambda0) at 20, 70, 120 C with the best grid point: step3_grid.csv; (d) profile along r at s/lambda0=10.0: step3_grid.csv. |
| 7 | fig07_retune | (a) eta of the best point and the six flat-guide candidates: step4_best.csv, step4_flatq.csv; (b) best width: step4_best.csv; (c) re-tuned and fixed-point partner power: step4_best.csv, step2_sem.csv; (d) accumulated phase and Theta: step5_coupled_mode.csv, step5_curves.csv (trapezoid). |
| 8 | fig08_upper | (a) gap (k3-k4)H against r: step7_flat_dispersion.csv (new SAFE); (b) partner map at 120 C: step4_refine.csv; (c) r_best, s_best: step4_best.csv; (d) re-tuned and 20 C point fixed: step4_best.csv, step4_refine.csv. |
| 9 | fig09_local | (a) abs(C21)H against d/H; (b) local gap against x1; (c) accumulated phase against x1; (d) coupling density abs(d') abs(C21) H against x1: step5_curves.csv, step5_coupled_mode.csv. |
| 10 | fig10_coupled | (a), (b) lower pair: full, two modes, all trapped, and differences: step5_coupled_mode.csv; (c), (d) upper pair: full, two, three, five modes, five plus the sixth branch b5, and differences: step5_coupled_mode.csv, step6_cm_extra_mode.csv. |

The old figures are kept in `paper2/figures/` as history and are no longer used by the manuscript:
fig1_modes is replaced by Figs. 3 and 4, fig2_detuning by Figs. 5 and 6, fig3_retune by Figs. 7 and 8, and
fig4_coupled by Figs. 9 and 10.

## 3. Decisions taken (no question was asked)

1. Order: the checks figure (requested F10) is Fig. 2, because the Verification section comes before the results.
   The requested F2 to F9 became Figs. 3 to 10 in the requested order. The figures are first referred to in this order.
2. Substitutes where the requested panel was not stored:
   - Fig. 9(d): the amplitudes abs(a1), abs(a2) along x1 were not stored by step5. The panel shows the coupling density
     abs(d') abs(C21) H (the integrand of Theta), computed from step5_curves.csv. The text says so.
   - Fig. 4(d): u2 in place of the fourth potential; the magnetic potential is (c) and is very small.
   - Fig. 8(d): the 20 C upper best point kept fixed is stored only at 20 and 70 C (step4_refine.csv); 120 C is not
     plotted and the text says it was not solved.
   - Fig. 6(d): profile at s/lambda0=10.0, the stored grid width nearest to the best widths.
   - Fig. 5(b)-(d): three temperatures (step2 has 20, 70, 120 C only).
   - Fig. 7(a): candidates shown as eta (relative to 20 C), as in the stored comparison.
   - Fig. 3(d): r from 1.00 to 1.25 (range of step3_flat.csv).
   - The MAC between the 20 C and 120 C mode shapes is not stored, so it is not quoted.
3. The detailed benchmark (Kubrusly et al.) moved to Appendix C to keep the Verification section compact.
4. The derivation of the coupled-mode equations, formerly Appendix "Coupled-mode equations", is now in Section 3.3,
   so the appendix was removed (no repetition).
5. The upper-pair finest-mesh sentence from docs/31 was added to Section 4 ("between -1.6e-4 and +2.8e-5").
6. The upper-pair difference with the sixth branch, +0.023 to +0.029, is stated in Section 5 and the conclusions as
   not identified (wording of docs/31). The 70 C direct-solve difference of 1.1e-5 is not in the manuscript.
7. New Appendix B: the rotated constants at 20 C and 120 C (`table_rot.tex`, made by
   `paper2/programs/make_rotated.py` with the solver's rotation routine; the Bond-matrix form agrees to a relative
   difference of 1.6e-16). New symbol table (Table A.6) next to the existing notation table.
8. Worked example (Section 3.9, Table 2): every step from stored numbers. Two pieces of trivial arithmetic on stored
   data are shown as checks: the scaling relation reproduces the stored local gap (0.3483 against 0.3482), and
   Simpson's rule on seven stored depths gives Theta = 1.4018 and 1.3418 against the stored 1.402 and 1.342.
9. Equation numbers only on equations referred to; the other displays are unnumbered (equation*, align*).
10. Section references: none in captions; at most one per paragraph except the organisation paragraph of Section 1.
11. Words removed from the text: "therefore", "thus", "hence" and sentences starting with "So".

## 4. Not done

- No figure of the amplitudes abs(a1), abs(a2) along x1 (not stored; substitute above).
- No MAC between temperatures in the text (not stored).
- Fig. 3(d) panel letter sits close to a curve label; it is readable and was left.
- The mathematics part is about 16 pages, slightly above the 12 to 15 target, because the worked example and its
  table were counted as calculation. Nothing was cut to meet the target.

## 5. Spot-check list for the author (most changed text)

1. Section 2.4, inclined poling: the rotation matrix, the Bond matrix M_gamma, the closed forms at 45 deg and the
   worked 20 C numbers; Table B.7 in Appendix B.
2. Section 2.5, the explicit Q_ab matrices of the layer and the substrate, and which constants couple u3 with u1, u2
   and phi.
3. Section 2.7, the scaled examples (c'11 2.750, e'15 0.801, eps'11 3.90, rho ratio 1.0146; substrate 0.896, 1.10,
   31.8, 0.7067).
4. Section 3.1, the SAFE form (K1 + i k K2 + k^2 K3 - Omega^2 M) W = 0 with K1 = K22, K2 = K12^T - K12, K3 = K11,
   and the linearised problem: please check the sign convention against your own derivation in paper 1.
5. Section 3.2, the bilinear form, orthogonality, the mirror mode and the normalisation J = 2i.
6. Sections 3.3 to 3.6, the coupled-mode equations, the scaling relation, the phase integral and the Born bound
   P_Born <= Theta^2.
7. Section 3.8, the six candidate rules written as equations and the width rule.
8. Section 3.9, the worked example, Steps 1 to 8.
9. Section 5, the figure-by-figure readings (all numbers from the stored files listed in Part 2).

## 6. Files

New: `docs/33_paper2_expand.md`, `paper2/programs/safe_extra.py`, `paper2/programs/make_rotated.py`,
`paper2/manuscript/table_rot.tex`, `paper2/figures/fig01_geometry` to `fig10_coupled` (.pdf, .png),
`code/thermo_inclined/temp_pilot/out/step7_flat_dispersion.csv`, `step7_mode_shapes.csv`, `step7_safe_report.txt`.
Changed: `paper2/programs/make_figs.py`, `make_tables.py` (one caption), `paper2/manuscript/sec1` to `sec6`,
`table_modes.tex` (caption), `docs/06_next_steps.md`, `README.md`. No stored output was overwritten.
