# Paper 3 — proposed structure and evidence map (not manuscript text)

17 December 2026. Branch `paper3-completion`. See docs/33 for completion status. No abstract or introduction drafted.

## One-sentence claim

For the specified inclined-poled bonded piezoelectric/piezomagnetic guide (set A), SEM calculations of three finite interface profiles show that accumulated local modal phase partially aligns conversion extrema but does not determine partner power, while a full forward coupled-local-mode description gives a closer approximate explanation than the first-order integral, and the domain-dependent selection of trapped modes must be accounted for.

## Results supported by committed outputs

All paths below relative to `code/thermo_inclined/paper3/out/`; inherited results are explicitly distinguished from new SEM results, all dataset-specific. The following are evidence items, not manuscript paragraphs.

| Section / result | File and numerical evidence | Scope |
|---|---|---|
| 1. Geometry and inherited scheme | `baseline.json`: original vs general-parabola maximum matrix difference 7.55e-15; `pilot.csv`: partner power at common width 9.915 = 0.987556 (P), 0.847894 (T), 0.921116 (E). | Existing SEM regression, not independent code. |
| 2. Numerical sensitivity | `sensitivity_extra.csv`, `summary.json`: at width 4 the elliptic power range over tested settings is 1.01e-3. `sensitivity_followup/extrema_sensitivity_summary.json`: largest fixed-width changes P 4.13e-6, T 8.67e-6, E 2.80e-5. | Tests at sampled points, not mesh-independent accuracy. |
| 3. Lower-pair width dependence | `sweep.csv`, `independent_followup/refined_extrema.csv`: first local maxima (width, power) P (9.912954, 0.987556), T (12.595570, 0.943220), E (8.471469, 0.981303). | Fixed frequency, local numerical extrema. |
| 4. Phase and area controls | `matched.csv`, `summary.json`: at parabolic reference width 24, equal phase powers P 0.243560, T 0.021407, E 0.708167; equal area powers P 0.243560, T 0.062632, E 0.280778. `independent_followup/refined_extrema.csv`, docs/31: strong phase collapse fails. | Each control separately fixes one integral; does not isolate slope or hold both area and phase fixed. |
| 5. Reduced model and limitations | `independent_followup/integral_summary.json`: exact complete rank matches 3/4 at equal phase, 16/21 at equal width, 1/4 equal area, 1/3 pilot widths; median first-order equal-phase power-proxy error 0.252594 versus 0.001169 for parent full forward reduced model. H2 intermediate-width triangle edge-only median error 0.064871 vs edge+apex 0.072111. `jump_identity.csv`: maximum integration-by-parts residual 1.28e-11. | First-order integral partly explains ranks, not quantitative strength or universal ordering. Keep the historical H2 failure. |
| 6. Upper-pair pilot | **New** `completion/upper.csv` and `upper_summary.json`: at the exact stored x34 long-dip width/frequency powers P 0.9705731350, T 0.3548913237, E 0.0005154484. Predicted P>E>T fails, observed P>T>E. `upper_reciprocity_depth.csv`: additional P depth test maximum reciprocal power difference 2.16e-4 to 4.13e-7, partner change 0.000535607. | Local shared operating point chosen for parabola, not general upper-pair mechanism. Standard-depth reciprocity is a warning. |
| 7. Selected trapped-mode accounting | **New post-processing** `completion/recomputed_depth_9_915.json`, inherited `sensitivity_followup/depth_pilot.csv`: fourth-branch shares of 3h deficit P 0.571023, T 0.306916, E 0.542060 at width 9.915. | Single tested width; not a physical classification of entire residual. |
| 8. Selected wide rankings | Inherited `independent_followup/wide_ranking.csv`: rankings at 60 E>T>P, at 80 E>P>T, at 100 P>E>T; selected ranking comparison 3/3 in `wide_ranking_summary.json`. | Historical sampled comparisons only. New nine-case sensitivity files not accessible; do not claim rank invariance. |

## Claims not supported / excluded

- Independent FEM accuracy: not run in this task or the Paper 3 preceding numerical checks. Claude's separate check may later provide evidence; until then no claimed independent verification. No COMSOL or experimental claim.
- Wide elliptic rankings stable under **all** nine new variations: unverified; interrupted batch. Do not treat older console-only records as a completed new test.
- b3 share at widths 4 and 24: new depth output unavailable; unverified. The width 9.915 result does not extrapolate.
- Upper-pair general ordering or global shape superiority; only the single common stored point and parabolic deeper diagnostic are supported.
- Phase collapse, universal first-order accuracy, universal edge/apex accuracy, strong physical singular-edge sensitivity, or uniqueness of a causal mechanism.
- Assignment of power outside the trapped modes to any particular outgoing continuum process, exact half-space results, or a true energy-destination decomposition beyond selected modes.
- Other material families or angles, rigorous discretisation error bound/order, exact stress convergence at sharp edges, or global optima.
- Firstness, journal fit or novelty established by the existing literature audit.

## Planned figures (data-backed, to be prepared only after validation gates)

1. Geometry and boundary/mesh treatment: three profiles at common H0 and s, slopes, triangular apex and elliptic grading. Existing `mesh_profiles.svg` and `edge_refinement.svg`, based on `pilot.csv` and `sensitivity_extra.csv`; avoid implying identical areas.
2. Lower-pair conversion curves against reference width and accumulated phase: `sweep.csv`, `local_modes.csv`, `independent_followup/refined_extrema.csv`, existing `comparison.svg`. Mark local extrema, not global optima.
3. Controlled comparisons: equal area and equal phase as separate panels using `matched.csv`. Plot same units and distinguish widths actually used. Show differences in peak heights and interference features.
4. Mechanism/limitations: first-order, full forward reduced and SEM curves versus width, with signed edge/apex test and intermediate failure. Data `sweep.csv`, `jump_identity.csv`, `independent_followup/integral_cases.csv`, `wide_checks.csv`. Do not clip first-order proxy; clearly label it as not power probability.
5. Numerical checks: p and element-density difference versus width for all profiles using `sensitivity_followup/extrema_sensitivity.csv`; include wide ellipse variants only after retrieving/committing `completion/wide.csv`. Independent FEM comparison panel reserved for real check data, not placeholder fabricated data.
6. Upper-pair common-point comparison, three linked markers (not a sweep) plus reciprocity diagnostic using `completion/upper.csv`, `completion/upper_reciprocity_depth.csv`. Qualify the shared parabolic operating point; add curves only if new upper sweep done.
7. Depth and fourth-mode share: `sensitivity_followup/depth_pilot.csv`, `completion/recomputed_depth_9_915.json`; add width 4 and 24 only when `completion/depth.csv` is recovered and committed. Use separate curves/markers for partner, additional guided mode, and power outside selected trapped modes.

## Reviewer risks and response plan

- Shape comparison is a parametric study of one inherited model. More profiles alone do not establish novelty. The control comparisons and falsified reduced hypotheses help clarify scope but are not proof of novelty.
- A reviewer may argue that the first-order amplitude integral already explains the ranking. It partly explains rank at equal phase/width but fails other cohorts; near large transfer its squared magnitude can exceed unity. Full coupled-local-mode approximation is more accurate in the tested lower-pair dataset. Demonstrate the limitations rather than claiming a new perturbation mechanism.
- One material family/set A, one inclination, one SEM mesh family and one numerical implementation. Refinement checks do not substitute for the independent FEM. Lack of verification with an independent code is a substantive weakness.
- Shapes differ simultaneously in mean depth, slope jumps, apex and edge singularity. Equal area and equal phase separately control only one scalar; neither isolates a unique physical cause. If feasible, design a jointly area-and-phase matched smooth family or explicitly restrict the causal language.
- Mode b4 upper-pair sensitivity, and b3 admission at depth, require care in normalisation, modal selection and accounting. Reciprocity differences are diagnostic, not bounds.
- Known SH taper/geometry work and close smart-material literature limit the contribution; remaining unchecked DOI records are not manuscript references. Do not overstate novelty.

## Before writing

1. Reconnect to the numerical environment, use the durable journals and resume missing wide/depth cases only; commit actual disk-generated CSVs and summaries; classify every preregistered prediction.
2. Obtain the independent FEM parabolic gate and six shape checks from the separate authorised environment, with convergence/mesh details and actual data; stop other shape FEM computations if gate fails. Do not assume success.
3. Check upper-pair deeper-domain and mesh sensitivity for triangle and ellipse and, if scientific scope requires, upper pair shape controls and local-mode basis. If not performed, restrict to a short pilot or omit from main conclusions.
4. Resolve the two DOI candidates and examine close full text; narrow novelty in comparison with verified literature. No unverified citation or priority claim.
5. Review all verified figures and data with the author; decide whether a controlled additional geometry family or a second material set is needed. Only then begin manuscript drafting; no abstract or introduction at this stage.


## 17 December 2026 — fairness branch evidence update (append only)

See docs/35_paper3_fairness_report.md. Actual lower wide disk checkpoints recovered; all nine SEM variants meet the criterion and preserve rankings with the other profiles held at their stored values (out/completion/wide_summary.json). Depth batches resumed only missing keys; out/completion/depth_summary.json supports partner stability for all six pairs but refutes the universal fourth-mode material-share prediction: triangular width 24 gives 6.17%, not >10%. Use the new named CSVs out/fairness/lower_wide.csv and lower_depth.csv for figures and retain the prior result at 9.915.

Upper equal phase and equal area at the exact stored frequency and reference width: both comparisons give P>E>T, instead of common-width P>T>E (out/fairness/matched.csv, matched_summary.json). Equal phase powers P 0.970573, T 0.187169, E 0.642535; equal area P 0.970573, T 0.452095, E 0.857255. The equal-area prediction was refuted; do not interpret this as general shape superiority. Add the upper controls as a matched-point panel, not an upper width sweep. out/fairness/phase_rates.json and scaled_gap.csv define the scaled-flat phase. Common-width 3h/4.5h depth tests for T and E meet both criteria (upper_depth_common_summary.json). Historical Paper 1 reciprocity reproduced numerically with Ls4.5/Lp2/nS6/nP3, whereas newer Lp3/nP5 gives much smaller discrepancy (paper1_reconstruction_mesh.csv); do not infer a certified error bound.

Outstanding before writing: full 483 grid evaluations and best-three local brackets per shape (awaiting author runtime approval), then best-width depth checks; independent FEM not run; full-text/DOI and novelty review. Prior weak points and hypotheses remain, including failed H2. The comparison remains local to set A, frequency, and mesh. No manuscript text drafted.

## 17 December 2026 — modified upper-pair scan update (append only)

The author approved a 1.0-step upper SEM scan, replacing the superseded 0.5-step plan, with local 0.1 refinements and narrow-bracket 0.5 checks. See docs/35e and docs/36_paper3_upper_scan_report.md. After disconnect, actual disk checkpoints were recovered and committed: 120 of 243 cases, widths 20–59 for every shape. The sampled triangular and elliptic values at width 49 exceed both respective matched controls; the sampled parabolic maximum is at the interruption boundary 59. These are not finished best-in-range comparisons. All widths 60–100, refinements, narrow-peak assessments and four best-width depth checks remain NOT RUN. Figures may show the partial data only with the range explicitly labelled, or await completion; do not imply a complete curve. Independent FEM not run. No manuscript drafting or novelty claim.
