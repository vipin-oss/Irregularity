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
| Temperature pilot (branch temp-sweep-pilot, from paper2-lit-check 3e5d356): set-B layer at 20-120 C from the full corrected Tang and Cao table, substrate fixed; flat-guide gap at r = 1.0847, then one-dip SEM at 20, 70, 120 C | Done, waiting for author review: Step 1 passes (b1-b2 gap +13.7 %, 4 trapped modes throughout); partner power at the paper-1 width 0.909, 0.870, 0.789; the s(T) rule gives less (0.845, 0.715); local best width 0.883, 0.828; dataset-specific, one operating point, no independent check (not merged) | [docs/27_temperature_pilot.md](docs/27_temperature_pilot.md) |
| Temperature pilot, frequency re-tuning (branch temp-freq-retune, from temp-sweep-pilot 9c1f5dd): r = 1.00-1.25 x s/lambda0 = 5-15 at 20, 70, 120 C, local refinement, energy balance, independent FEM at the 120 C best and the 20 C reference | Done, waiting for author review: no r skipped (4 trapped modes everywhere); best partner power 0.9089 (20 C, r 1.084), 0.8936 (70 C, r 1.114), 0.8738 (120 C, r 1.150), width near 9.8 lambda0; outcome (b) partly recovered at 70 and 120 C; independent FEM within 6e-4 (fine mesh); dataset-specific, scanned window only (not merged) | [docs/28_temperature_freq_retune.md](docs/28_temperature_freq_retune.md) |
| Temperature pilot, retune curve (branch temp-retune-curve, from temp-freq-retune 2b343d3): local retune of r and s/lambda0 at all 11 temperatures (20-120 C), flat-guide quantities, and the paper-1 upper pair (M3 -> M4, set B) at 20, 70, 120 C | Done, waiting for author review: lower-pair r_best 1.084 -> 1.150 rises at every 10 C step, partner power 0.9089 -> 0.8738; closest flat-guide quantity is the b1/b2 nearest-approach frequency (max ratio difference 0.0024, mean 0.0012); upper pair r_best 1.030, 1.060, 1.096 (+2.91 %, +6.41 % against +2.77 %, +6.09 % for the lower pair), partner power 0.954-0.955; energy closure <= 1.3e-14; dataset-specific local results, no independent check (not merged) | [docs/29_temperature_retune_curve.md](docs/29_temperature_retune_curve.md) |
| Paper 2 (temperature) manuscript draft (branch paper2-temperature-draft, from temp-retune-curve 8ce1d3e): LaTeX draft in paper2/ (paper-1 class and section order), normal modes vs T, detuning, re-tuning, and one new calculation: coupled-mode (perturbation) prediction with the unchanged paper-1 reduced model at the 14 best points (step5_coupled_mode.py) | Draft done, waiting for author review: PDF builds (16 pages, 4 figures, 3 tables); coupled-mode minus full: lower pair +0.0022 to +0.0026 (two modes), +0.0006 to +0.0009 (all trapped), 20->120 C drop -0.0355 vs -0.0351; upper pair +0.044 to +0.046 (two modes), +0.025 to +0.030 (all trapped); approximation without error bound; 4 author TODOs incl. novelty statement (not merged, not submitted) | [paper2/README.md](paper2/README.md) |
| Paper 2 upper-pair checks (branch paper2-upper-checks, from paper2-temperature-draft 290b6c4): Fig. 1(b) gap data to r = 1.30, local trapped modes in the upper-pair dip, coupled modes with the extra local branch, independent FEM and direct energy balance for the upper pair | Done, waiting for author review: all Fig. 1(b) minima inside r 1.00-1.30; a sixth local branch b5 is trapped for d/H > about 0.10 and changes the coupled-mode prediction by only 0.001-0.002 (P - SEM still +0.023 to +0.029); SEM - FEM upper pair +2.9e-3 to +4.4e-3 (coarse) and within 2.6e-4 (fine); energy closure <= 2.7e-14; manuscript not edited (not merged) | [docs/31_paper2_upper_checks.md](docs/31_paper2_upper_checks.md) |
| Paper 2 polish (branch paper2-polish, from paper2-temperature-draft 2b7a5cd): Fig. 1(b) to r = 1.30, docs/30 audit fixes and notation, novelty sentence, style pass | Done, waiting for author review: 4 commits; cloud build 19 pages, no undefined references, 0 red TODO; tables unchanged except the Table 3 caption wording; no 'radiated'; no number changed; Katter and Sahu 2026 still abstract only (not merged, not submitted) | [docs/32_paper2_polish.md](docs/32_paper2_polish.md) |
| Paper 2 expanded (branch paper2-expand, from paper2-temperature-draft eef50a3): ten multi-panel figures from stored data, full derivations and a worked example, compact verification, appendices with rotated constants and symbols | Done, waiting for author review: 4 commits; cloud check build 35 pages, 0 undefined references; 157 flat SAFE solves, no new scattering solve (not merged, not submitted) | [docs/33_paper2_expand.md](docs/33_paper2_expand.md) |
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
