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
| BibTeX of all papers cited here | Done | [references.bib](references.bib) |

| Paper 3: comparison of single-dip shapes (`paper3-shapes`) | Exploratory shape study complete; independent FEM outstanding; not manuscript-ready, not merged | [docs/30_paper3_shapes_report.md](docs/30_paper3_shapes_report.md) |

| Paper 3 follow-up (`paper3-independent`) | First-order ranking and local extrema checks complete; independent FEM blocked by dependency installation; no manuscript-ready claim | [docs/31_paper3_independent_report.md](docs/31_paper3_independent_report.md) |
| Paper 3 sensitivity follow-up (`paper3-independent`) | Fixed-extrema and deeper-domain checks complete; wide/upper batches partial after environment disconnect; FEM still blocked | [docs/32_paper3_sensitivity_report.md](docs/32_paper3_sensitivity_report.md) |
| Paper 3 SEM completion (`paper3-completion`) | Upper-pair pilot and reciprocity-depth diagnostic complete; fourth-mode shares recomputed; new wide/depth disk batches unavailable after disconnect; independent FEM excluded/pending | [docs/33_paper3_completion_report.md](docs/33_paper3_completion_report.md), [docs/34_paper3_outline.md](docs/34_paper3_outline.md) |
| Paper 3 fairness (`paper3-fairness`) | Lower wide/depth batches recovered/resumed; upper equal-phase/area and common-width depth complete; 483-case search awaiting runtime approval; independent FEM excluded/pending | [docs/35_paper3_fairness_report.md](docs/35_paper3_fairness_report.md) |
| Paper 3 modified upper SEM scan (`paper3-fairness`) | Interrupted: 120/243 grid cases committed; 123 cases plus all refinements and best-width depth checks pending; independent FEM not run | [docs/36_paper3_upper_scan_report.md](docs/36_paper3_upper_scan_report.md) |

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
