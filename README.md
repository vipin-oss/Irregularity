# Irregularity: SH waves in flexomagnetic layered structures with interfacial irregularity

Research workspace of Dr. Vipin Gupta (Department of Mathematics, Gurugram University) for a follow-up to:

> V. Gupta, S. Das, M. Marin, B. Almohsen, R. Dutta, "Modeling SH-wave dynamics in a size-dependent poroelastic-flexomagnetic layered waveguide structure with parabolic interfacial discontinuity", *Applied Mathematical Modelling* 150 (2026) 116393. DOI: [10.1016/j.apm.2025.116393](https://doi.org/10.1016/j.apm.2025.116393)

**Current manuscript:** mode-resolved scattering in an inclined-poled piezoelectric layer on a piezomagnetic half-space. Liu et al. (2008) supplies the aligned, flat-guide benchmark. The 2026 AMM paper motivated the study of irregular interfaces.

## Current status (13 Dec 2026)

| Step | Status | File |
| --- | --- | --- |
| Base paper summarised (model, equations, BCs, method, validation) | Done | [docs/01_base_paper.md](docs/01_base_paper.md) |
| 2025–26 literature, DOIs checked | Done | [docs/02_literature.md](docs/02_literature.md) |
| Gap map | Done | [docs/03_gap_map.md](docs/03_gap_map.md) |
| Candidate problems (4) | Done | [docs/04_problem_ideas.md](docs/04_problem_ideas.md) |
| Chosen problem + formulation outline + validation chain | Done (outline) | [docs/05_formulation_outline.md](docs/05_formulation_outline.md) |
| Reproduction benchmark: Liu et al. 2008 JSV ([code and results](code/benchmark_liu2008/README.md)) | Done: Figs. 2, 4, 5 reproduced | [docs/07_reproduction_benchmark.md](docs/07_reproduction_benchmark.md) |
| Extended model (Liu 2008 + heat + parabolic irregularity), outline | Draft, waiting for the author's OK | [docs/08_extended_model_thermal.md](docs/08_extended_model_thermal.md) |
| Full derivation, numerics, figures, manuscript | Not started | [docs/06_next_steps.md](docs/06_next_steps.md) |
| WP4: dip-width scans, conversion mechanism, independent check (branch `wp1-solver-validation`) | Done, waiting for review | [docs/14_WP4_report.md](docs/14_WP4_report.md) |
| WP4 verification addendum after GPT conditional pass (audit, edge asymptotics, frequency scan) | Done, waiting for review | [docs/16_WP4_addendum.md](docs/16_WP4_addendum.md) |
| WP5: perturbative thermal sensitivity (assumed constants; not full thermal scattering) | Done, waiting for review | [docs/17_WP5_report.md](docs/17_WP5_report.md) |
| WP5 addendum: equilibrium prestress, temperature-dependent constants, formulation audit (limits WP5 conclusions) | Done, waiting for review | [docs/18_WP5_addendum.md](docs/18_WP5_addendum.md) |
| WP5 closure: erratum correction (supersedes temperature numbers in docs/18), second PZT-4 data set | Done, waiting for review | [docs/19_closure.md](docs/19_closure.md) |
| Manuscript stage (editorial and presentation revision on q1-presentation-polish: 32 pp + supplement, 57 refs, 3 appendices) | Done, waiting for author review (not merged, not submitted) | [docs/20_manuscript_handoff.md](docs/20_manuscript_handoff.md) |
| Numbers audit corrections (branch q1-audit-corrections, from a2b2cfa): 11 statements corrected after an independent audit, 4 unstored values recomputed and stored | Done, waiting for author review (not merged, not submitted) | [paper/verification/audit_corrections.md](paper/verification/audit_corrections.md) |
| Journal format: Applied Mathematical Modelling (branch q1-amm-format, from q1-audit-corrections): elsarticle review class, numbered references, highlights file, generative-AI declaration | Done except author items listed in paper/submission/AMM_author_items.md (not merged, not submitted) | [paper/submission/AMM_author_items.md](paper/submission/AMM_author_items.md) |
| Paper 2 validation (branch paper2-validation, from q1-language-pass): free-plate SH option and Kubrusly et al. 2019 benchmark (Figs 12, 13) against digitised curves and the authors' tabulated values | Done, waiting for author review: within 0.046 with an 8-cycle burst model; single frequency alone does not match (not merged) | [docs/21_paper2_validation_report.md](docs/21_paper2_validation_report.md) |
| Paper 2 array pilot (branch paper2-array-pilot, from paper2-validation): plate cascade check, two identical dips (N = 2) in the paper-1 structure, two-path prediction written before the gap sweep | Done, waiting for author review: conditional go; lower-pair suppression gaps predicted within 0.03-0.15 lambda0, upper pair needs a multimode model; gap-dependent loss not yet explained (not merged) | [docs/22_paper2_array_pilot_report.md](docs/22_paper2_array_pilot_report.md) |
| Paper 2 follow-up (branch paper2-array-pilot2, from paper2-array-pilot): power outside the trapped modes and the upper-pair prediction, both written before the runs | Done, waiting for author review: lower-pair g-dependent loss is a beat with the guided branch b3 near cut-off, cut off by the 3 h substrate (not radiation); upper-pair forward multimode prediction met on 100-140 lambda0 within 0.002 lambda0; lower pair confirmed on fresh ranges and at r = 0.95; reflection bound corrected to 4e-6 (not merged) | [docs/23_paper2_followup_report.md](docs/23_paper2_followup_report.md) |
| Paper 2 independent check (branch paper2-independent-check, from ce36ce8): paper-1 scikit-fem FEM on its own mesh against the SEM cascade at four two-dip gaps; upper-pair substrate depth study; docs/22 open question 1 | Done, waiting for author review: 8 of 8 within the written 5e-3 (largest 4.8e-4); upper-pair power outside the trapped modes does not depend on Ls 3-12 h and no further mode becomes trapped; docs/22 9e-7 is a mesh-asymmetry effect (4e-13 with a symmetric mesh) (not merged) | [docs/24_paper2_independent_check_report.md](docs/24_paper2_independent_check_report.md) |
| Paper 2 robustness (branch paper2-robustness, from b29e459): independent FEM at slope points and for the upper pair, two-dip rule for set B, paper-2 outline | Done, waiting for author review: slope points 3 of 4 within 5e-3 (coarse low_half 5.4e-3 above); upper pair agrees only on the finest paper-1 mesh (-2.0e-3, -7.5e-4; coarse to finer miss the maximum); set B passes all four criteria at one frequency (SEM only); outline in docs/25_paper2_outline.md (not merged) | [docs/26_paper2_robustness_report.md](docs/26_paper2_robustness_report.md) |
| Paper 2 closure (branch paper2-closure, from 8a41ce8): upper pair with both codes refined, set B at a second frequency, with the independent FEM and with Ls 3-12 h, paper-2 evidence table | Done, waiting for author review: refined SEM converged at the upper gaps (2.4e-6; P +1.4e-3 over the docs/26 reference); independent FEM finest -3.4e-3 / -1.0e-3, two finer meshes not usable (port step at the limit of double precision), so the upper pair stays partly supported; set B at 0.95 r_B passes C1-C4; set B independent 4 of 4 within 5e-3; set B Ls 3-12 h partner change 4e-6, no fifth trapped mode; evidence table in docs/25 section 7; recommendation: first draft now (not merged) | [docs/27_paper2_closure_report.md](docs/27_paper2_closure_report.md) |
| BibTeX of all papers cited here | Done | [references.bib](references.bib) |

## Historical project plan

*SH waves in a nonlocal strain-gradient fissured porous layer imperfectly bonded to a flexomagnetic substrate across a parabolic interface.*

New ingredients over AMM 2026: strain gradient + micro-inertia in the porous layer, micro-inertia in the substrate, imperfect mechanical (K_T) and magnetic (K_M) bonding, magnetically open vs shorted interface, zero-group-velocity / cut-off analysis.
Validation: K_T, K_M → ∞, shorted interface, l₁ = η₁ = η₂ = 0 gives AMM 2026 eq. (54) exactly.

## For any AI or collaborator picking this up

Start with [AGENTS.md](AGENTS.md). It explains the reading order, conventions and what must not be changed without the author's say.

Copyrighted PDFs are **not** stored here; papers are referenced by DOI only.

- docs/09_open_doubts_prompt.md: prompt listing all open doubts, to ask a second AI (13 Dec 2026)
- docs/10_WP1_report.md (branch `wp1-solver-validation`): WP1 solver check, mode tracking and reruns; approved with conditions, cleanup in its section 16
- docs/11_WP2_report.md (same branch): WP2 material-property sources and heat-law admissibility (MGT K*); waiting for review
- docs/14_WP4_report.md (same branch): WP4 fine width scans, coupled-mode mechanism, edge effect, independent FEM; waiting for review


**Language and calculation-exposition pass (2026-12-15, branch q1-language-pass):** done; private log in `paper/verification/language_pass_log.md`. Release package below is refreshed with the revised sources.

**Release package (2026-12-15, branch q1-language-pass):** `paper/Gupta_multimode_reproducible_package.zip` is the single self-contained zip (manuscript sources, refs.bib, PDF figures, data, all scripts, solver code). It supersedes `Overleaf_submission_source.zip` and `Reproducibility_package.zip`.
