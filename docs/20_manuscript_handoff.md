# Manuscript stage handoff (2026-12-15)
Branch `wp1-solver-validation`; nothing merged to main. New work is under `paper/` (manuscript, figures, programs, data, verification). WP1-WP5 files unchanged.
Author-facing files: `paper/manuscript/Gupta_multimode_conversion_manuscript.pdf`, Overleaf ZIP and reproducibility ZIP (see manifest in `paper/MANIFEST.sha256`), `paper/figures/figure_register.md`, `paper/verification/final_verification_report.md`.

## Phase acceptance (Research-Skills v2.2 phases)
| phase | state |
|---|---|
| 00-02 scope, literature, model | frozen scope per GPT review; literature limited (34 verified references) |
| 03-04 formulation, numerics | done (Sections 2-3) |
| 05 evidence | A math checks, C published analytical benchmark (Liu closed form, 55 points), D independent FEM (converging at long dips), E experimental: none available, F n/a |
| 06-07 results, figures | 13 substantive figures + geometry, inspected |
| 08 manuscript | complete LaTeX, 17 pages, compiled |
| 09 verification | report in paper/verification; items "stored" are marked |
| 10-11 package, release | ZIPs, manifest, commit |
Open for the author: target journal, affiliation wording, competing-interest statement, whether to keep the 5-section structure with article class.

## Decision log (also in docs/06_next_steps.md)
- Scope: the manuscript is the classical piezoelectric/piezomagnetic inclined-poling multimode model, **not** the older nonlocal/flexomagnetic plan in README; AMM 2026 notation (u_z, a1, a2, f41 ...) is therefore not used; it follows the model of docs/13-14. The "reduces to AMM 2026 eq. (54)" chain does not apply to this paper.
- x34 set A quoted as two separate local maxima (0.887 in s<=40; 0.971 at s/lambda0 58.6), with the independent-FEM convergence limit stated.
- Thermal work stays in the repository; the manuscript has no thermal claim (the brief allowed a short sensitivity paragraph; the data-set sensitivity of Sec. 4.6 serves that role without temperature).
