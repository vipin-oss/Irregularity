# Paper 3: shape of a single interfacial dip — numerical report

**Date:** 16 December 2026. **Branch:** `paper3-shapes`, from `64a897537b2dae5b944e5a51f413b108d9fa8b56` (q1-language-pass). **Status:** numerical exploratory study completed; independent FEM cross-check outstanding; not manuscript-ready, not merged, not submitted.

## 1. Provenance and scope

Predictions were recorded at 2026-12-16T17:33:51.746Z (UTC), and committed **before any new scattering code or computation** as `3abc67777aa83731a580484d2543df305e4a0d26` in `docs/30a_paper3_predictions.md`. That file remains unchanged. The GitHub connector created the branch from the exact supplied SHA and pushed subsequent files to that branch; local Git DNS resolution failed. All computations in this report were actually run in a local staged copy of the required parent-commit files using Python, NumPy and SciPy. No existing result or solver file was modified on GitHub. The source files of WP3 and WP4, the Paper 1 methodology and results, the original project instructions and the Paper 2 validation report and free-plate approach were read. Paper 2 was read-only, and its elastic benchmark does not independently validate this coupled-field geometry. No new literature DOI was checked or cited here.

The calculation uses the Paper 1 classical piezoelectric/piezomagnetic set A, heat off, unchanged material constants and boundary conditions. The historical AMM 2026 notation is respected for the dip geometry (H, H0, s, epsilon); the nonlocal parameters, flexomagnetic terms, source depth and porous model are not active variables of this classical inclined-poling problem. No reduction to the older AMM equation is claimed. The zero-depth switch restores the flat coupled-field problem. Upper pair and smooth Gaussian profile were not studied in this exploratory pass.

## 2. Code audit and method

- `wp4/core.py` already permits an arbitrary symmetric depth callable and explicit half-column edges; the column mapping is general. The parabolic profile is the default, whereas `wp3/fe2d.py` has the original parabolic geometry. A new driver reuses the existing WP4 blocks without any modifications. Triangle apex is a column boundary at the symmetry plane. Elliptic grading inserts successively smaller columns near the support boundary and mirrors them. See `out/mesh_profiles.svg` (actual interpolated element curves, cropped near the interface).
- **Mode label correction:** `run_scatter.trapped` sorts by increasing real k, but `paper/programs/pcommon.py` addresses b0 as largest k, hence M1 to M2 means descending positions b1 to b2, not increasing b indices. Baseline output labels are b2, b1, b0 in ascending k; indices are selected by the Paper 1 convention, preserving the intended incidence and partner.
- **Frequency correction:** the stored optimum in `paper/data/optima.json`, evaluated using Paper 1's reference frequency, gives Omega = 4.956294751610903 and s/lambda0 = 9.914454793701648 (actual `baseline.json` run). The request specified 4.956508 and 9.915; the remaining study explicitly uses that requested frequency, with fixed Paper 1 reference wavelength, not the wavelength at the operating frequency.
- The Paper 1 map is exactly representable by GLL polynomial geometry for the parabola (and each linear piece of triangle), not for the ellipse: the latter is interpolated through GLL nodes with finite element-end slopes. The infinite edge derivative is not inserted into the quadrature.
- The continuous scale law holds in the half-space with no other physical length. The local discrete half-space is truncated with fixed Ls and Lp. Therefore the scaled-flat gap and the direct local gap are not identical. Across sampled depths, the maximum difference was 2.4571e-5 (computed from `local_modes.csv`).
- For flux accounting, the full column chain is reconstructed without the mirror shortcut, with the same matrices, and interior unknowns recovered by elimination. The PML contribution uses the imaginary part of the PML-only stiffness quadratic form; the remaining end-plane flux uses full modal traces including cross terms. The reference-plane correction in core.solve uses complex k and slightly changes the modal power relative to raw port power. Thus compare the raw deficit for exact discrete closure and state the small raw/reference-plane difference.
- The positive overall sign of Paper 1's displayed edge term is phase-convention dependent. For the direct integral with exp(+i phi), integration by parts gives a negative sum of slope jumps. The relative signs of the three triangle contributions are not arbitrary (see Section 5).

## 3. Regression, sensitivity and radiation accounting

Source files for all numbers in this section: `out/baseline.json`, `out/pilot.csv`, `out/sensitivity_extra.csv`, `out/flat_check.json`, and `out/summary.json`.

At the stored parabolic operating point, the original solver returned **0.9875557998626934** and the new wrapper **0.9875557998626858**. Maximum difference of the entire transmission power matrices: 7.55e-15. At the requested rounded operating point the new parabolic run gave 0.9875556802573751. All three zero-depth geometry wrappers returned identical results: maximum off-diagonal power 3.57e-11; maximum transmission diagonal deviation from unity 1.98e-7; maximum reflected power 1.98e-7, absolute deficit 2.90e-12. These are numerical checks, not a new external benchmark.

At the representative widths the following table gives equal-width partner powers (baseline p=5, epu=2; four edge grades for ellipse).

| s/lambda0 | Parabolic | Triangular | Elliptic |
|---:|---:|---:|---:|
|4|0.342249|0.217742|0.441272|
|9.915|0.987556|0.847894|0.921116|
|24|0.243560|0.086815|0.802041|

Mesh sensitivity tests vary polynomial order from 5 to 6 and horizontal element density from 2 to 3 per h. At the central width they also vary substrate depth and margin; the PML thickness and strength remain at Paper 1 values. Elliptic grading uses geometric ratio 0.5. The **range** (max minus min) across the tested settings, including ungraded/graded ellipse, is:

|s/lambda0|Parabolic|Triangular|Elliptic|
|---:|---:|---:|---:|
|4|1.98e-5|1.34e-5|1.01e-3|
|9.915|3.17e-6|1.48e-5|2.58e-4|
|24|7.02e-5|4.08e-5|8.54e-5|

At s/lambda0=9.915, the p=6 results are 0.987553, 0.847908 and 0.921065 in shape order; the increased-density p=5 results are 0.987555, 0.847904 and 0.921109. These are observed changes, not rigorous error bounds or convergence orders. Further sensitivity at actual later extrema is needed.

Elliptic geometry error and edge sensitivity (see `out/edge_refinement.svg`):

|Width|Ungraded partner|Grade 6 partner|Grade 8 partner|Ungraded geometry error/h|Grade 8 geometry error/h|
|---:|---:|---:|---:|---:|---:|
|4|0.440426|0.441273|0.441261|0.011932|0.000745|
|9.915|0.921322|0.921123|0.921131|0.008040|0.000502|
|24|0.802012|0.802038|0.802036|0.005229|0.000327|

Geometry error is the sampled maximum of the interpolated interface minus exact profile; no pointwise rigorous bound or stress convergence is inferred. Grade 6 was used for elliptic sweep and matched comparisons. Power stabilises at the tested widths; the exact singular slope and local stress field remain unresolved. H3's strong mesh-sensitivity prediction is **refuted at the sampled widths** under its prospective tolerance. This does not make the finite-jump edge formula valid for the ellipse.

For the pilot and extra sensitivity rows, the maximum reciprocity difference in trapped transmission powers was 4.41e-9; for the width sweep it was 3.25e-9. For the six explicit flux cases, `pilot.csv` records the following independently evaluated PML contribution and non-guided end flux, normalised by incident power.

| Shape | Width | PML | Non-guided end flux | Absolute domain closure residual |
|---|---:|---:|---:|---:|
|Parabolic|4|0.000234059|0.021094911|3.03e-15|
|Parabolic|9.915|0.000075591|0.008085293|3.06e-15|
|Triangular|4|0.000170606|0.015976085|5.62e-15|
|Triangular|9.915|0.000241318|0.002593900|4.71e-15|
|Elliptic|4|0.000763569|0.020722362|8.23e-15|
|Elliptic|9.915|0.000520224|0.012268598|7.47e-15|

Maximum difference between direct radiation and reference-plane deficit was 3.87e-9. This is accounting closure, not proof that all omitted physical effects are absent. A residual close to a radiated fraction is not a causal attribution. **Independent scikit-fem checks were not done**: importing scikit-fem failed with ModuleNotFoundError. The independently implemented geometry adapter is supplied as NOT RUN; no COMSOL results exist.

## 4. Width sweep and H1

The lower-pair sweep was executed over widths 2 to 42 in steps of 2, giving 63 actual rows in `out/sweep.csv`. Selected wider cases are in `out/wide_checks.csv`. See `out/comparison.svg`, and the exact values in `out/extrema.csv`. The following are grid-resolved interior extrema, **not** continuous optimised/global extrema. The coarse width spacing limits their positional precision.

|Shape|First sampled max (width, power, phase)|Second sampled max|Sampled minima (width, power, phase)|
|---|---|---|---|
|Parabolic|(10, 0.987383, 3.77227)|(30, 0.660576, 11.31682)|(20, 0.001032, 7.54455); (40, 0.000113, 15.08909)|
|Triangular|(12, 0.938407, 4.22294)|(36, 0.106205, 12.66882)|(28, 0.000897, 9.85353)|
|Elliptic|(8, 0.974819, 3.13225)|(26, 0.860491, 10.17981)|(18, 0.022129, 7.04756); (34, 0.000415, 13.31206)|

From the scaled flat modes, phase per unit reference width is 0.377227 (parabolic), 0.351912 (triangle) and 0.391531 (ellipse). The preregistered position comparison uses the parabolic phase rate to express the width spread as a fraction of a period. Phase transformation reduces positional spread of the first maxima from 0.2402 to 0.1736 periods, second maxima from 0.6004 to 0.3961, and first minima from 0.6004 to 0.4466. The median phase spread of the corresponding extrema fails the 0.2-period requirement; the triangular second minimum is not present within the sampled window (it might occur beyond the window, not necessarily disappear physically). The first peak heights differ by 0.04898, the second by 0.75429. **H1 strong collapse is refuted**; phase partially aligns positions but does not determine power or the later interference nodes. No curve extrapolation was used.

## 5. H2: derived and checked edge/apex estimate

Use a continuously sign-aligned local basis, remove the diagonal phase coupling consistently, assume nonzero signed gap K=k_m-k_n and approximate the incident amplitude as undepleted. The first-order converted amplitude in the interaction picture is

```
I = integral d'(x) C_nm(d) exp(i phi(x)) dx,  phi'=K.
A(d)=C_nm(d)/(i K(d)).
I = -sum_j [d']_j A(d_j) exp(i phi_j)
    -integral_piecewise d/dx[d'(x) A(d)] exp(i phi) dx.
```

The exterior slope is zero. For the symmetric triangle, the slope jumps are +2H0/s at the left edge, -4H0/s at the apex and +2H0/s at the right. With Phi the total accumulated phase,

```
I_boundary,triangle = -(2H0/s) A(0) [1+exp(i Phi)]
                      +(4H0/s) A(H0) exp(i Phi/2)
                    = (4H0/s) exp(i Phi/2) [A(H0)-A(0) cos(Phi/2)].
I_boundary,parabola = -(4H0/s) A(0) [1+exp(i Phi)].
```

The mathematical identity is tested independently in `verify_jump.py`: the first-order integrand and derivative remainder are integrated separately using Simpson quadrature, using A' from the spline derivative. The largest residual in `out/jump_identity.csv` is 1.28e-11. For example at triangle width 36 the direct amplitude modulus is 0.337106, the boundary modulus 0.097542 and interior modulus 0.239564; at width 100 the corresponding values are 0.013197, 0.011869 and 0.001328. The interior contribution is not necessarily small even for finite, sharp slope jumps.

Numerical test H2 (unclipped first-order powers; source `out/sweep.csv`, `out/summary.json`):
- In the 30–42 subset, the median triangle edge-only power error compared with the first-order integral is 0.06487; adding the signed apex increases it to 0.07211. Thus the prospective prediction fails in this subset. Boundary-plus-apex median error versus SEM is 0.07002. Full forward coupled-mode median error there is 0.000110.
- For the three separate wide triangular checks (widths 60, 80, 100; `out/wide_checks.csv`), median error versus first-order falls from 0.0007954 (edge only) to 0.0005012 (edge and apex). At width 100 the SEM power is 0.00006854, first-order 0.00017415, edge only 0.00045596, and edge plus apex 0.00014086. This supports the **relative sign and asymptotic role** of the apex for selected weak-conversion cases, not a universal prediction or envelope.
- Parabolic width 60 has SEM power 0.008764 and first-order 0.000207, so even the first-order integral is unreliable at some widths despite small converted power. At width 100 SEM is 0.021243, first-order 0.019439, edge power 0.018726. The local detuning creates interior contributions and finite-width phase offsets.
- Over the sweep, the full trapped forward coupled-mode calculation's maximum absolute partner-power differences from SEM are 0.00798, 0.00322 and 0.01498 for parabolic, triangle and ellipse respectively. This model is approximate, omits backward/continuum and squared-slope terms, and is not independently validated. Elliptic slope is infinite; a finite-jump contribution cannot be assigned. Reduced model ellipse uses a regular angular parameter to integrate the profile; no singular finite-jump estimate is reported.

The perturbation estimate is valid only in a weak, wide, isolated-pair regime when the interior remainder is negligible; no rigorous error bound. Near-unity transfer violates undepleted incidence. The signed triangle formula follows from the coupled equation irrespective of whether the asymptotic approximation works.

## 6. Matched comparisons

Numbers from directly solved `out/matched.csv`, summarised in `out/summary.json`. Reference width is the width of the parabolic dip. H0 is held fixed; widths change to match area or scaled accumulated phase; the right columns are spreads, not error estimates.

|Comparison|Parabolic reference width|Parabolic|Triangle|Ellipse|Range|
|---|---:|---:|---:|---:|---:|
|Equal area|4|0.342249|0.364668|0.331748|0.032921|
|Equal area|9.915|0.987556|0.937971|0.981212|0.049584|
|Equal area|24|0.243560|0.062632|0.280778|0.218146|
|Equal area|40|0.000113|0.025724|0.000791|0.025611|
|Equal phase|4|0.342249|0.247272|0.414005|0.166733|
|Equal phase|9.915|0.987556|0.891247|0.947432|0.096308|
|Equal phase|24|0.243560|0.021407|0.708167|0.686760|
|Equal phase|40|0.000113|0.029318|0.401357|0.401244|

Equal area removes the integral of depth as the sole explanation (but not accumulated phase). Equal accumulated phase removes the integrated gap as the sole explanation (but does not fix area). Both comparisons retain differences substantially larger than the mesh sensitivities observed at the representative widths; they do not isolate a single causal parameter, especially the ellipse's singular slope. Jointly matched area and phase with an additional tunable shape/depth parameter could be a useful later controlled study. The equal-width comparison alone mixes geometry and size.

## 7. Claim boundaries and remaining work

The numerical evidence justifies **a dataset-specific distinction between phase alignment and shape-dependent conversion strength**, not a universal superiority of any shape. The triangle's apex enters with a sign opposite to the edges, but the leading jump sum alone can be inaccurate; direct coupled-mode and full scattering comparisons are required. Elliptic partner powers were stable under the tested edge refinement, despite the singular exact geometry; do not claim its conversion is caused by numerical edge sensitivity.

Before manuscript development:
- Independently run scikit-fem for each shape at short and representative widths, confirm Bloch mode identification and mesh/edge sensitivity. The provided adapter is NOT RUN. Send `out/independent.csv` plus runtime, errors and meshes, if any.
- Refine grid extrema by direct local width solves, check p/h/PML/edge sensitivity at those refined extrema and consider wider sweep for triangle's later nodes. No global optimisation claim.
- Check ellipse local fields and potentially alternative geometry parameterisation or mesh (not a claim of stress convergence).
- Validate the reduced-model diagonal gauge and mode tracking with independently refined local-mode depth/phase quadrature before claiming quantitative asymptotics.
- Extend to the upper pair only when the lower-pair verification is adequate; do not extrapolate the isolated-pair mechanism to upper-pair multimode conversion. Conduct a checked literature review before stating novelty or choosing a new journal.
- Historical Liu and Kubrusly validations were inspected, not rerun here; no independent experimental validation of the three profiles is claimed.

All delivered scientific results are local numerical values for set A and the stated discretisations. No convergence orders, guaranteed error bounds, experimental or state-of-the-art assertions are made.

## 8. Files and commits

Every new source/data file except the preregistration and this report is beneath `code/thermo_inclined/paper3/`. Individual GitHub connector commits (each successfully returned a SHA):

|File|Commit|
|---|---|
|docs/30a_paper3_predictions.md|3abc67777aa83731a580484d2543df305e4a0d26|
|shapes.py|52b93d8bba72fb520fd98e5c5918b5eec142f2fd|
|study.py|3ff43ffd897f7980b10fb4df83b2480920d52b44|
|independent_shapes.py (not run)|9966b688d175719f5a935098ecac55dc09f2aa49|
|out/baseline.json|683a6c4729219b56ba2ff92b893488fd6a1f29b7|
|out/pilot.csv|92f467a3252f4f246de81863a60a7eebc00c9cab|
|sensitivity_extra.py|9ec7a2c688ef2b96bffe684c64020572c35f9254|
|summarise.py|75550988eda4093cbe9768f4ffd0a658d175420c|
|flat_check.py|9bd06a7cc9b258fab6a7fcbf1486b93249c5bbd7|
|out/local_modes.csv|c4799c89428525bbe85f6422896ada073f4be5e4|
|out/sensitivity_extra.csv|1e47a2796bfbfb441169e69de923049b554b78a6|
|out/flat_check.json|126348f3b1abcaf35511da1e605777c4f768e6ab|
|wide_checks.py|3a8ecd6080b2d25cd5ffb241fae1db338145cbf0|
|verify_jump.py|ca75351fa648c45ce2ab2bb2432e93d65fdfaabd|
|out/jump_identity.csv|8f05cc7b42a5810da71945782cd80a2f76916194|
|mesh_figure.py|8345d29b9bdb70bd2895ac5468707f25b3407ce3|
|mesh_figure.py (compact)|9d2c2d97c05e565d2aabb00a4f58c38bdab2db7d|
|out/sweep.csv|8b93fcb3183c033a978de55b6dc0d1eec12f6d62|
|out/wide_checks.csv|22ed3285d851e51baa62b72eaca5afe98ea11383|
|out/mesh_profiles.svg|05057d8e69a605eaf209093d3514a086a44cc525|
|out/edge_refinement.svg|d8e1a93abaeead8234392e3c37b3d7ab3e8876c1|
|out/matched.csv|4d0f56b30c4115f177d5d3d55a85849bdc94508d|
|out/extrema.csv|5c6e56ae35b09fdd592f44e300fe1e4e25cc766d|
|out/summary.json|75ab7bcdb72cc5277a434bd32667a2b8e561f6ae|
|out/comparison.svg|338feac6a9c4a86d3bccd23653e7017551964209|
|README.md (Paper 3)|4a9fcab0e3b95cd37e263c2df2ddc5a755bd8947|
|Root README status update|359b3914d9a5139391b2f94cfdd19d5b620ebd6b|
|Decision log pilot update|d239aeb696a14e21032b5e298102fb7d78894e0f|

This report and final status/log entries follow in subsequent commits, whose identifiers are in the branch history. The report cannot contain its own immutable commit hash. The local PNG (width-phase figure) is regenerated by the sweep command; equivalent editable vector figures are committed. No earlier WP, Paper 1 or Paper 2 file was changed. See the Paper 3 README for reproducibility commands.
