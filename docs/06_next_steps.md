# Next steps and decision log

## Historical next steps for the original flexomagnetic plan
- [x] Code the Liu 2008 flat model and check it on the classical Love limit (code/benchmark_liu2008).
- [x] Liu 2008 PDF checked; Figs. 2, 4, 5 reproduced (code/benchmark_liu2008/README.md).
- [ ] Benchmark 2: Nie et al. 2013 (imperfect bond); needs its PDF.
- [ ] Fix the extra boundary conditions for the 4th-order layer equation (double stress at x = −H; interface condition on u_{z,x}).
- [ ] Derive governing ODEs after Fourier transform; write β₁, β₂ (layer) and m₁, m₂ (substrate) explicitly.
- [ ] Write the O(1) and O(ε) linear systems (shorted case first, then open).
- [ ] Derive the frequency relation; check V1 analytically (symbolic limit to AMM eq. 54).
- [ ] Code: complex root finder for k₁ = k_r + i k_i (Python/MATLAB/Mathematica), reproduce AMM Fig. 3 for V1.
- [ ] Parameter study (section 7 of 05), ZGV search.
- [ ] COMSOL check (V4).
- [ ] Confirm DOIs of the two Springer 2026 papers in `02_literature.md` section B.
- [ ] Check Google Scholar for papers citing AMM 2026.
- [ ] Choose target journal; draft manuscript.

## Decision log
- 2026-12-13: Literature reviewed (7 checked 2025–26 papers). Four ideas proposed.
- 2026-12-13: Author wants a problem that validates the old model and looks new, for an SCI Q1 journal. Chosen: imperfect bond + strain gradient/micro-inertia (ideas 1 + 2).
- 2026-12-13: Noted that AMM 2026 already has substrate strain gradient and a group-velocity plot; novelty reworded accordingly.
- 2026-12-13: Work moved to this repository as the single working place.
- 2026-12-13: Author asked to first reproduce a data-rich Chinese paper in the same field. Chinese irregular-interface SH papers are rare, so the benchmark is a flat-interface paper (Liu et al. 2008 JSV recommended, Nie et al. 2013 for imperfect bond). See 07.
- 2026-12-13: Author chose Liu 2008 JSV as the first benchmark. Code written and checked on the classical Love limit; constants taken from Sun et al. 2011 (Ultrasonics), which quotes Liu 2008.
- 2026-12-13: Liu 2008 reproduced (Figs. 2, 4, 5) with Table 1 constants and B₂ = D₂ = 0 at the surface. Paper's Table 1 c̄44 for CoFe2O4 is inconsistent with its own inputs; Fig. 5 uses 48.33 GPa.
- 2026-12-13: Author: extend the reproduced Liu 2008 model, keep it rich, heat effect is a must, and claim nothing we cannot back. Found that heat conduction alone decouples from anti-plane SH waves in 6mm PE/PM; proposed thermal initial stress (uniform ΔT) as the main route. Outline in 08.
- 2026-12-13: Author: target is to extend Liu 2008; Liu must be recovered as a limiting case to show the work is validated.
- 2026-12-13: Author asked for a thermoelastic material with LS/DPL/MGT. A dynamic temperature cannot couple to a pure SH wave (θ always ties to in-plane strain). Options A/B/C in 08 section 6; recommended B (inclined poling, γ = 0 gives Liu exactly).
- 2026-12-13: Author left the route to us. No sound in-field thermal paper found to reproduce; chose route B (inclined poling + LS/DPL/MGT) with the validation ladder in 08 section 6.1.
- 2026-12-13: Route B solver built (code/thermo_inclined). Liu exact at gamma = 0. Heat effect is ppm-level; LS/DPL/MGT matter only at h <= ~100 nm. Proposed adding uniform Delta T (route A) on top; waiting for the author.

- 2026-12-13: Parabolic irregularity added with the local-mode method (author left the method to us).
  Liu exact at H0 = 0; checked against Liu at H/h = 1.1, 1.3. Next: finer k~ grid with mode tracking at
  gamma = 45 deg; reflection/mode conversion by coupled-mode theory; numerical comparison with AMM 2026.
- 2026-12-13: WP1 done on branch wp1-solver-validation (docs/10_WP1_report.md). Old results reproduce exactly; no wrong root found.
  At gamma = 45 deg the plotted k~-curves join different adiabatic branches (avoided crossing near k~ = 1.02); use per-branch
  maps with integrated SH fraction. Spatial attenuation is -omega_I/v_g; dip loss is the excess over the flat guide.
  Not merged into main; waiting for independent review and the author's approval before WP2.
- 2026-12-13: WP1 approved with conditions. Cleanup done (exactly-6 decay rule, unresolved links stop the run, kinetic-energy SH label,
  scope of error estimates, 45 deg WKB warning); all 32 WP1 outputs rerun byte-identical (docs/10 section 16).
- 2026-12-13: WP2 done (docs/11_WP2_report.md). materials.py unchanged. Open author decisions: PZT-4 in-plane stiffness (code set vs
  NASA CR-4350, about 2 % on gamma != 0 speeds, Liu limit unaffected), PZT-4 K and p3, CoFe2O4 C. MGT admissible only for tau K*/K <= 1;
  present MGT dimensionlessly. Waiting for review.
- 2026-12-13: PZT-4 provenance (docs/12). The code's PZT-4 in-plane stiffness is PZT-2 (match <= 0.26 %); c44, e, eps, rho are PZT-4.
  TP-226 not located. Consistent PZT-4 set (Clevite 1965 via NASA CR-4350 = Yang 2006) gives identical Liu limit, moves 45 deg roots
  by 0.6-3.6 % and the 45 deg avoided crossing from k~ 1.020 to 0.925. Recommended for gamma != 0; historical set kept for reproduction.
  Thermal constants and MGT K* assumed. materials.py unchanged. Waiting for the author's decision before WP3.
- 2026-12-13: WP3 done (docs/13_WP3_report.md), data set PZT4_CLEVITE added (historical PZT4 unchanged). Liu's mode: k~ 0.75 -> root 1,
  k~ 1.0 -> root 2 at 45 deg. Crossings 1-2 at k~ 0.927 (gap 0.0429 cL), 3-4 at 1.133 (0.0198). New 2D multimode dip solver
  (energy 1e-12, reciprocity 1e-12, refinement 3e-5). Near crossings the dip converts up to 92 % of a mode into its partner and
  single-mode WKB fails; away from them WKB holds. A mode-direction bug near cut-off was found and fixed; runs repeated.
  Thermal results are trends only. Waiting for independent review.
- 2026-12-14: WP4 done (docs/14_WP4_report.md). Fine width scans (s/lambda 2-100): conversion oscillates strongly; largest verified
  partner-mode conversion 0.884 (liu075, s/lambda 12). Derived coupled-mode model matches the 2D solution (x34 needs three modes).
  Wide-dip conversion is caused by the slope jumps of the truncated parabola (vanishes with rounded edges). Independent FEM agrees
  to <= 0.008 in power. Some WP3 statements corrected (section 7.5). No thermal coupling, no manuscript change. Waiting for GPT review
  and the author's approval.
- 2026-12-14: GPT review gave WP4 a CONDITIONAL PASS. Verification addendum done (docs/16_WP4_addendum.md). Sharp parabola stays the
  primary geometry. 0.884 is the maximum at the five chosen frequencies only; x12 reaches 0.987 at 0.90 of the crossing frequency.
  Edge estimate is asymptotic, not a bound. Thermal stage not started. Waiting for review.
- 2026-12-14: WP4 addendum conditionally approved; WP5 done (docs/17_WP5_report.md). Perturbative thermal sensitivity: prestress (+-100 K)
  moves conversion maxima by 0.4-0.8 % in width, maximum values by <= 0.0037, fixed-width power by <= 0.013; isentropic coupling and heat conduction are smaller. A complex-k
  correction alone is not enough. Full 2D thermal solver not judged necessary for these estimates. Temperature-dependent constants not
  included. Next step: wait for GPT review and author approval; no manuscript change.
- 2026-12-14: GPT review gave WP5 a CONDITIONAL PASS. Addendum done (docs/18_WP5_addendum.md). Curved-interface correction to the
  uniform prestress is small; the flat value is 80 or 102 MPa (dT +100 K) depending on the static electric condition. Temperature
  dependence of PZT-4 constants (published ratios, 20-120 C) changes partner power by up to 0.4, so WP5's "thermal corrections stay
  small" is withdrawn for real heating. No heat-law discrimination. No manuscript change. Waiting for review and author approval.
- 2026-12-15: GPT review gave the WP5 addendum a CONDITIONAL PASS. Closure done (docs/19_closure.md). Tang-Cao erratum
  (10.1063/1.4921128) swaps the eps11/eps33 labels: docs/18 temperature numbers are superseded. With a second PZT-4 set,
  large conversion survives re-optimisation (0.89-0.99) but values at fixed frequency/width do not; 98.76 % is specific to
  PZT4_CLEVITE. No thermal expansion of scope. Next: GPT review, then manuscript only after the author approves.
- 2026-12-15: GPT final review (CONDITIONAL PASS) authorised manuscript development. Done: paper/ (17-page LaTeX manuscript, 13 figures + geometry, programs, data, verification report; docs/20_manuscript_handoff.md). Scope note: the paper is the classical piezoelectric/piezomagnetic inclined-poling model, not the older nonlocal/flexomagnetic plan; AMM 2026 notation and the eq. (54) reduction chain do not apply. New result: x34 set A reaches 0.9706 at s/lambda0 58.6 (r 0.9206), a separate local maximum beyond the earlier window (0.887); independent FEM at that point converges (0.9327 -> 0.9675 vs SEM 0.9706) but is not converged to better than 3e-3. Waiting for GPT review and the author's approval; not submitted, not merged.

- 2026-12-15 (revision stage): Read the author's AMM 2026 and FEAD 2027 PDFs from Drive; comparison in paper/verification/comparison_with_published_papers.md sets target ~9.5-10.5k words, six sections + appendices, 11-13 figures, up to 60 verified refs. Fig. 8 x34 panels now plot the same quantity as the error panel. Finer independent FEM at the long x34 point (hx 0.115) exceeded 8 GB RAM and was killed; the intermediate-mesh value 0.9675 remains the finest independent result, so no full-convergence claim. Extended long-dip map (s/lambda0 20-100) running (figdata3.py). Manuscript rewrite still pending.

- 2026-12-15 (revision stage, completed): Manuscript rewritten in the author's style: 6 sections + 3 appendices, 31 pages, ~9.7k words of text (excluding equations and references), 13 figures (fig09 balance and fig12 asymptotics kept as supplementary files only), 57 cited references (all checked; unverifiable DOIs omitted). Decisions: (a) the finest independent-FEM mesh at the long x34 point is not retried (memory); the intermediate value 0.9675 is kept with a stated convergence limit of a few 1e-3; (b) the asymptotic 1/s^2 law is presented only as a leading-order envelope of interference maxima, with the edge amplitude formula |t| = (4 H0 |C| /(s |dk|)) |1 + exp(i dphi)|; maxima sit near odd multiples of pi with a slowly decreasing offset; (c) extended long map finished: highest sampled value 0.9586 (r 0.92, s/lambda0 58), local search 0.9706; branch absent at r 0.88, 0.89 and 0.96 (NaN/zero); (d) audit language removed from the manuscript; (e) old 17-page version kept as main_stage1.tex / *_stage1.pdf. Not submitted, not merged; author details/funding/declarations left as placeholders.

- 2026-12-15 (q1-manuscript-revision, final technical revision): long-dip FEM refined on five meshes via column-condensed solver (finest 0.9711, SEM 0.9706 / refined 0.9711); peak re-optimised under refined settings (shift 3e-4 in r, 0.1 in s/lambda0); direct radiation accounting extended to long-dip and near-cut-off cases (closure <= 5e-13); flat-guide/margin/complex SEM-vs-FEM checks; detuned-frequency mechanism comparison (pair, M2-M3-M4, all modes); edge-term vs interior remainder reconciled; 0.82/0.80 values traced; metallised-surface sensitivity run. 'Approximately 97 %' kept. Not merged, not submitted.

- 2026-12-15 (presentation review): prior interim FEM and compilation notes describe historical checkpoints. The final numerical baseline is commit `0ef39c6`. The figure and wording review uses that commit's raw evidence.

- 2026-12-15 (q1-presentation-polish, editorial release): introduction, abstract, conclusions rewritten; Section 4 condensed with supplementary Tables S1-S3; Section 5 reordered; figures regenerated (Figs. 1, 3, 7, 8, 13, 16); numbers rechecked against raw data. No new physical computations. Not merged, not submitted.

- 2026-12-15 (q1-audit-corrections, from a2b2cfa): independent numbers audit re-checked against raw data; 11 statements corrected (MAC bound 0.9999 to 0.99, model bounds 4e-3 and 0.005, radiated 0.07, cut-off 0.89, set A 0.8494, set B 0.50, grid 0.936 to 0.968, wavenumber 6.2635, Appendix B 11.6, map wording, scan ranges, Table S3 display floor); four values recomputed and stored in paper/data; no calculation or figure changed. Details in paper/verification/audit_corrections.md.

- 2026-12-15 (q1-amm-format): AD-001 resolved by the author: target journal is Applied Mathematical Modelling. Manuscript moved to the elsarticle review class with numbered references (elsarticle-num), five highlights (at most 85 characters each) in paper/submission/Highlights.txt, a generative-AI declaration (wording to be confirmed by the author), two over-wide displays split and one table set smaller. No calculation, number or figure changed. Open author items (corresponding e-mail and ORCID, CRediT statement, funding statement, reference 26 pages, reference ordering): paper/submission/AMM_author_items.md.

- 2026-12-15 (q1-amm-single-file): author asked for one file in Times, 11 pt, A4, normal margins, black text, no separate supplement. main.tex now uses elsarticle preprint, 11 pt, A4, 25.4 mm margins, single spacing, Times-compatible fonts (Nimbus Roman; Times New Roman itself is not available in the build environment); Tables S1-S3 moved to Appendix D of the manuscript. supplement.tex and its PDF stay in the repository as history but are no longer part of the submission package. No number, equation or figure changed.

- 2026-12-15 (q1-figures-v2): at the author's request Fig. 1 redrawn with a textured perspective rendering of the structure (render_geometry.py, to scale for H0/h = 0.3, s/h = 6), the shared palette changed to the MATLAB default colour order for all figures, zoom insets added where differences are small (Fig. 3 avoided-crossing gaps, Fig. 8a first maximum), Figs. 2, 8 and 17 moved next to their first mention, floats set to [!htbp] within sections. The inset gaps in Fig. 3 are the difference of two stored wavenumber branches. No data or calculation changed; verify_numbers.py still passes.

- 2026-12-15 (q1-figures-v3): Fig. 1 redesigned (exaggerated dip, stated in caption); Figs 7/8 recoloured; Fig. 8(a) inset retargeted to the visible-difference window. Figures only, no numbers changed. Not merged, not submitted.
- 2026-12-15: contour maps (paper Figs 7 and 16 files fig06_maps, fig16_longmap) recoloured to MATLAB jet; contour lines/box now black. Figure styling only.
- 2026-12-15: map colour map softened (jet pulled 35% towards white, SOFTJET in style.py). Styling only.
- 2026-12-15: map colour map made pastel on user request (SOFTJET, 58% towards white). Styling only.
- 2026-12-15: map colour map changed to light yellow-green-blue (YlGnBu) on user request. Styling only.
- 2026-12-15: figure export resolution raised to 400 dpi (save() in make_figs.py); regenerated maps only. Styling only.
- 2026-12-15: Fig. 1 replaced by the author's supplied 2D drawing (fig01_geometry.pdf; caption rewritten, dip depth stated as exaggerated). New single self-contained package paper/Gupta_multimode_reproducible_package.zip (LaTeX sources, refs.bib, PDF figures only, data, all programs, solver code; tested: compiles to 35 pp, verify_numbers 31/31 ok, all figures regenerate). Older Overleaf_submission_source.zip and Reproducibility_package.zip kept in the repo but superseded.
- 2026-12-15 (presentation pass): Fig. 1 redrawn by programs/make_fig01.py (modal radiation ports labelled at x1 = +-L, PML below Ls, STIX type, caption sentence on exaggerated dip); Section 4 radiation deficit written as R_n of Eq. (rad), 1 - sum_p(T_np + R_np) for incident mode n; optional 3D ridge saved separately as paper/extras/fig08_peak_3D.pdf. Kept earlier user-chosen colours (bright lines in Figs 7/8 of the paper, YlGnBu maps) rather than the restrained palette of the pasted brief. Package paper/Gupta_multimode_reproducible_package.zip refreshed.
- 2026-12-15 (review round): Fig. 8 (fig16_longmap) larger panels, own zoom colour scale stated, scan vs refined optimum shift in caption (+0.13, -0.0003); Figs 9-10 (fig07_local, fig08_reduced) use the Fig. 3 mode colours / SEM navy solid, all-trapped brick dashed, two-mode teal dash-dot; Fig. 12 (fig10_fields) row headings and operating points, row normalisation stated; Fig. 7 (fig06_maps) boxed optimum numbers removed (values in Table 4), caption fixed to black lines; Fig. 4 column/row headings; Fig. 3 larger insets. Styling only; verify_numbers 31/31 ok. Reverted the pure-RGB line colours of Figs 9-10 to the paper palette on the reviewer's advice.
- 2026-12-15 (second review round): Fig. 8 legend and optimum shift moved outside the zoom, zoom window narrowed around the optima; Fig. 12 column headers u1/u3 once, short row labels, operating points in the caption; larger inset ticks in Figs 3 and 10, Fig. 10 inset window tightened to s/lambda0 3.4-4.0. Styling only.

- 2026-12-15 (q1-language-pass, from d638b7c): author-style language pass and calculation exposition (cross-section eigenproblem derivation, port projection and flux normalisation Eq. (tmn), worked upper-pair example 0.0281/0.0201 from unrounded stored amplitudes, edge-estimate step with E=28.82, one worked radiation balance); duplicate 'Appendix Appendix' fixed. No numbers, figures or constants changed. Log: paper/verification/language_pass_log.md.
- 2026-12-15 (q1-language-pass, round 2): at the author's request section 5 shortened (fewer repeated numbers, shorter sentences), material names removed from the abstract, exact scaling k_n(d;Omega) and accumulated phase kappa*s added (Eq. scale, phase; checked against disp.npz and edge_decomp csv), power-balance argument for Eq. rad, conclusions shortened. No numerical result changed. Log: paper/verification/language_pass_log.md.
- 2026-12-15 (q1-language-pass, round 3): about 45 long sentences split in sections 1-4, 6 and appendices at the author's request; no content or number changed.
- 2026-12-15 (q1-language-pass, round 4): theory added at the author's request: two-level coupling estimate (Eqs. twolevel, Clor) and Appendix D (energy velocity P/E=dOmega/dk checked numerically, power conservation, reciprocity); supplementary tables are now Appendix E. No numerical result changed.
- 2026-12-15 (q1-language-pass, round 5): Fig. 1 labels and caption use generic 'piezoelectric layer' and 'piezomagnetic half-space' (make_fig01.py); materials are named in Section 2 and the conclusions.

- 2026-12-16 (paper3-shapes): Preregistered H1–H3 before code or scattering, commit `3abc67777aa83731a580484d2543df305e4a0d26`. Parabolic regression reproduced using the original and general-profile wrappers; pilot mesh and direct flux checks completed. Elliptic grade sensitivity is small at the tested widths; full width/phase and matched comparisons are in progress. Independent FEM not run (scikit-fem unavailable). Paper 2 and original research untouched. Not merged, not submitted.

- 2026-12-16 (paper3-shapes): Completed lower-pair shape sweep, matched area/phase runs, additional wide cases and separate quadrature check of signed edge/apex derivation. Strong H1 phase collapse fails; H2 boundary-plus-apex has limited wide-case support and fails in the intermediate-width subset; H3 strong mesh sensitivity is refuted at the tested widths. Independent scikit-fem adapter remains NOT RUN. Data, figures, reproducibility commands and open validation tasks are in docs/30_paper3_shapes_report.md (commit `ec2cf24dcdf4e8319d7c775c43a997a44924f2b9`). No merge or submission.

- 2026-12-16 (paper3-independent): Independent FEM preregistered, but package installation failed at DNS resolution; gate and all shape FEM cases NOT RUN. Primary first-order ranking partly supported at equal phase and equal width, fails at equal area and pilot widths; selected supplemental wide rankings agree without reversing the preregistered H2 failure. Exact stored optimum and local extrema refined; tracked mode convention and power outside the trapped modes clarified; literature audit added, novelty remains unverified. Report: docs/31_paper3_independent_report.md (commit `27199dff6431258fa2dacf5b3e945e116906a589`). Next: network-enabled independent FEM gate and deeper-domain/mesh checks. No merge or submission.

- 2026-12-17 (paper3-independent): Preregistered mesh and substrate/upper-pair sensitivity before code. Completed fixed-width refined-extrema and deeper-substrate SEM ladders; fourth-mode participation demonstrated locally. Wide elliptic and upper-pair batches interrupted by environment disconnect; observed console records preserved only. Independent FEM installation retry still DNS-blocked; gate and all shape FEM cases NOT RUN. Additional publisher-checked literature added; novelty unresolved. Report: docs/32_paper3_sensitivity_report.md (commit `46bfff1cd7e6ded8ca7a03bd9e6edda010410219`). Finish interrupted batches when environment returns. Not merged, not submitted.

- 2026-12-17 (paper3-completion, from 14d8efa): Preregistered SEM completion and extra upper reciprocity test before code; durable per-row fsync journals implemented. Actual upper three-shape SEM and deeper parabolic diagnostic files committed: predicted upper ordering failed, reciprocity improves with depth. Recomputed fourth-branch shares at width 9.915 from committed parent data. Wide and new lower-depth batches disconnected before disk files could be retrieved; no console numbers copied, resume missing journal keys only. Literature access levels audited, two DOI candidates remain unchecked. Independent FEM excluded/not run; no manuscript drafted. Reports docs/33_paper3_completion_report.md (`a5113be3f71bdff232f4e3592797c30dacfc07c1`) and docs/34_paper3_outline.md (`87755cfa63e976b3c590ffcb6da49ee79b9289ac`). Not merged or submitted.


- 2026-12-17 (paper3-fairness, from 151c659): Recovered actual nine-case wide SEM journal and resumed only four missing deeper lower cases; all partner stability checks pass, triangular width 24 fourth-mode share fails criterion. Preregistered and completed upper equal-phase/area controls and common-width depth checks; equal-area ranking prediction fails. Historical parabolic reciprocity reproduced numerically with nS6/Lp2/nP3; new PML setting reduces discrepancy. New column names and tracked-label map documented. Full 483-grid search plus refinements estimated >20 min; explicit approval requested, not started; best-width depth pending. Independent FEM excluded/not run. Report docs/35_paper3_fairness_report.md (`2b62ffc7dc474f90505e421d62b498927a499833`); appended outline update. Not merged or submitted.

- 2026-12-17 (paper3-fairness): Author approved modified upper SEM grid (step 1.0) and three peak refinements per shape. Preregistered before code in docs/35e. Environment disconnected; stopped new solves and recovered actual disk CSVs for the last completed batch. All 120 cases (20–59 for all shapes) committed; 123 grid cases (60–100), all refinements and four best-width depth checks NOT RUN. Partial non-parabolic values exceed earlier matched controls but best-in-range ordering unverified. Report docs/36_paper3_upper_scan_report.md (`cdcf7814bfe1bf6ecbadd338e13e2303f29fffba`). Independent FEM excluded/not run. No merge or submission.
