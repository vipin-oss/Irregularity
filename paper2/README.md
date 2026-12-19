# Paper 2 (temperature): manuscript draft

Branch `paper2-temperature-draft`, from `temp-retune-curve` 8ce1d3e. Draft for the author; not submitted. Date 2026-12-18.

**2026-12-19, branch `paper2-submission-ready`:** the manuscript was restructured as a journal paper (sections: Introduction, Formulation, Method, Data and calculations, Verification, Results, Conclusions; five tables: `table_mat`, `table_operating`, `table_cand`, `table_cm` and the checks table in `sec4_verification.tex`; appendices in `sec6_conclusions.tex` and `app_checks.tex`). Files no longer used are in `manuscript/superseded/`. The contents list below describes the earlier draft. See `docs/35_paper2_submission_ready.md`.

**2026-12-19, branch `paper2-final-polish`:** generic text inside Figs. 1, 2, 5 and 7 (data unchanged), two-author title page, generic keywords, declarations (competing interest, data availability) and the completed earlier-paper reference. Open author items: e-mails, ORCIDs and the second author's affiliation. See `docs/36_final_polish.md`.

Title: *Temperature detuning and frequency re-tuning of guided-mode conversion at a parabolic interface dip in a
piezoelectric layer on a piezomagnetic half-space.* Same class, preamble and section order as paper 1
(`paper/manuscript`, which is not touched).

## Contents
- `manuscript/main.tex` + `sec1_intro.tex` ... `sec6_conclusions.tex` (appendices A notation and switches, B data and
  programs), `table_mat.tex`, `table_modes.tex`, `table_cm.tex`, `refs.bib`; `main.pdf` is the compiled draft
  (`latexmk -pdf main.tex` in `manuscript/`).
- `figures/fig1_modes`, `fig2_detuning`, `fig3_retune`, `fig4_coupled` (.pdf, .png): 4 figures.
- `programs/make_figs.py` (figures and `derived_numbers.txt`), `programs/make_tables.py` (Tables 2 and 3). Both only
  read stored outputs of `code/thermo_inclined/temp_pilot/out/` (steps 1-5); nothing is solved.

## Where the numbers come from
- Steps 1-4 (normal modes, detuning, re-tuning, checks): existing outputs, docs/27, docs/28, docs/29. Not recomputed.
- Step 5 (the one new calculation): `code/thermo_inclined/temp_pilot/step5_coupled_mode.py`, the paper-1 coupled
  local-mode program `wp4/reduced.Local` called unchanged at the 11 lower-pair and 3 upper-pair best points of
  `out/step4_best.csv`. Outputs `out/step5_coupled_mode.csv`, `step5_curves.csv`, `step5_report.txt`. Control: set A,
  x12, r = 1, s/lambda0 = 10, two modes: 0.4423835758 against 0.4423835756 stored with paper 1.
- Result: lower pair two-mode minus full +0.0022 to +0.0026, all trapped modes +0.0006 to +0.0009, drop 20 -> 120 C
  -0.0355 (two modes) against -0.0351 (full); upper pair two modes +0.044 to +0.046, with M2 +0.030 to +0.034, all
  trapped +0.025 to +0.030. First-order (Born) estimate > 1 for both pairs. Approximation, no error bound.

## Switch
Temperature is the only new term. T = 20 C is set B of paper 1 constant by constant; the full solution reproduces the
paper-1 values to 4e-11. The chain paper 1 -> AMM 2026 eq. (54) does not apply (docs/20); the paper says so (closed 2026-12-18).

## Author TODOs (printed in red in the PDF)
1. Novelty statement (Introduction): open until Sharma and Kumar 2025 and Katter and Sahu 2026 are read.
2. (Closed 2026-12-18) Tang and Cao 2015 and its erratum are entries of docs/02; the units of the table were confirmed from the header of Table I.
3. (Closed 2026-12-18) Paper 1 reference: entered as manuscript prepared for Applied Mathematical Modelling (AD-001, 2026-12-15), not yet submitted. Update when submitted. Author names of Yu 2026, Anisimkin 2015, Zhao 2026 completed from the first pages of the papers.
4. (Closed 2026-12-18) Chain to AMM 2026 eq. (54): the paper states that it is not claimed (docs/20 says it does not apply to paper 1).

## Limits (as stated in the draft)
Dataset-specific local numerical results, not global optima, not experimental. Substrate, densities and geometry
fixed (no temperature data); no thermal expansion or thermal stress. Upper pair: independent FEM at 20 and 120 C only (agreement 3e-4 on the finer mesh, up to 4.4e-3 on the coarser); direct energy
balance done (closure 3e-14). No convergence order or error bound (meshes not self-similar).
