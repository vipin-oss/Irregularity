# Paper 3 — SEM sensitivity and additional validation follow-up

17 December 2026 (IST). Branch `paper3-independent`, continued from commit `17fb1f1ed6d9e5a2d3cca369efd610a7972b6523`. Earlier reports and results are preserved. All reported new numerical values are local set A results from the inherited SEM, not experimental or independently validated results.

## Execution and preregistration

- Fixed-width extrema and wide-ellipse mesh checks: `docs/32a_paper3_sensitivity_predictions.md`, commit `a70f98f24566a805aadaf34e7ff40e10371592ba`, before code `mesh_followup.py`, commit `b1a57d31f9a7db6e3e03977e61ae3e63d37f40f3`.
- Deeper substrate and upper-pair pilot: `docs/32b_paper3_depth_upper_predictions.md`, commit `190a00f75acc5e306a88f11800247b93e765021d`, before code `depth_upper_followup.py`, commit `1e40ca18f41cc923fbc3c60293a3ee35f022efa6`.

Preregistration commit messages identify the times. Both complete batches (extrema and depth) were run locally on staged source copies, with numerical-library threads limited to one, and actual files uploaded through the GitHub contents API. The local execution environment disconnected during the wide and upper-pair batches; only the observed console records from those batches were recoverable. No missing results have been inferred. This does not imply the remaining solves failed numerically.

Output paths below are relative to `code/thermo_inclined/paper3/out/sensitivity_followup/`.

## Independent FEM

A fresh attempt to install scikit-fem again failed at DNS resolution of pypi.org. See the actual command and error in `fem_install_retry.txt` (commit `08f7db9b820d03aae0e37d6e26a53bae2c0a5952`). Consequently the independent parabolic gate and all six shape FEM comparisons remain NOT RUN. No independent verification or COMSOL result is claimed.

## Fixed refined extrema: completed

At every one of the inherited refined widths, run p=6 separately from epu=3 (other settings unchanged) and compare partner power with the fixed-width reference. The preregistered absolute tolerance is 0.005. All 22 variations pass; each profile's maximum absolute difference is:

| Profile | Maximum absolute difference |
|---|---:|
| Parabolic | 4.1311799606e-6 |
| Triangular | 8.6711830063e-6 |
| Elliptic | 2.8034596766e-5 |

Output `extrema_sensitivity.csv` (commit `599cd3f301dd5c3afdd9bf2d8720bbb9e9a28603`), `extrema_sensitivity_summary.json` (commit `f6704bc719ea5a7de017f2e9f52b4871d65777aa`).

The powers at the previously refined widths are stable under these discrete changes. The widths themselves were not reoptimised. This does not resolve exact zeros, give a mathematical error bound or demonstrate global optimality.

## Wide ellipse: partial results only

The planned nine variations address grade sensitivity and p=6 at widths 60, 80 and 100. The following five records were observed in the console before the environment disconnected. The full CSV and summary could not be retrieved. The partial CSV is transcribed from the actual console, not presented as the complete program-generated file.

| Width | Variation | Partner power | Absolute difference | Ranking unchanged? |
|---:|---|---:|---:|---|
| 60 | grade 4 | 0.5539105428 | 2.04473625e-5 | Yes |
| 60 | grade 8 | 0.5539510911 | 2.01008932e-5 | Yes |
| 60 | p=6, grade 6 | 0.5538352654 | 9.57248421e-5 | Yes |
| 80 | grade 4 | 0.1986378327 | 1.35977734e-5 | Yes |
| 80 | grade 8 | 0.1986650988 | 1.36684124e-5 | Yes |

Source `wide_sensitivity_partial_console.csv` (commit `0d6a0723f12183c29e8d39d0be46a2c8452bfe7a`). The observed records pass; only width 60 has the full preregistered variations. Width 80 p=6 and all width 100 variations are unverified. No overall wide sensitivity claim. The comparison uses the previously stored parabolic and triangular SEM results; their wide mesh sensitivity has not been tested here.

## Deeper substrate: completed

At the common lower-pair point Omega=4.956508, s/lambda0=9.915, set A, run all three depths (3h, 6h, 12h) for all three shapes; scale the PML thickness and number of vertical elements as preregistered. The tracked labels b1 and b2 remain available at every tested depth. In all three cases the fourth mode b3 is selected at both deeper depths, and not at 3h. The b3 wavenumber at 12h is 4.3217158587 - 7.1522e-7 i. The code's reciprocity check is also recorded for every case. All partner power, b3 contribution and remaining-power stability checks satisfy the specified tolerances.

| Shape | Partner at 3h | Partner at 12h | Maximum absolute partner change | Power outside selected trapped modes (3h) | b3 T+R (12h) | Power outside selected trapped modes (12h) |
|---|---:|---:|---:|---:|---:|---:|
| Parabolic | 0.9875556803 | 0.9875554140 | 2.662645e-7 | 0.0081608800 | 0.0046600470 | 0.0035008332 |
| Triangular | 0.8478940878 | 0.8478886910 | 5.396797e-6 | 0.0028352146 | 0.0008701722 | 0.0019649801 |
| Elliptic | 0.9211155145 | 0.9211209690 | 5.454532e-6 | 0.0127888191 | 0.0069323101 | 0.0058565454 |

The 6h-to-12h changes in b3 power are -1.7686403e-5 (parabolic), -3.3380519e-6 (triangular), -2.9278971e-5 (elliptic); the corresponding changes in power outside the selected modes are +1.7686894e-5, +3.3107010e-6, +2.9341092e-5. These are small relative to the preregistered 0.005 tolerance. Sources: `depth_pilot.csv` (commit `e0a1f61093616341ffdc933a97fbb0b814f56860`), `depth_pilot_summary.json` (commit `153a73cb93f9a5a229bb75b7fd9d3552aa60ec48`).

The additional guided branch is material by the preregistered threshold for each shape; its calculated contribution is profile-dependent. The tested lower-pair partner power is stable even when the number of trapped branches changes. These are results at a single common width and frequency, not a general result across the sweep. The residual is power outside the selected trapped modes; its physical destination has not been established, and no new direct flux closure test was conducted for the deeper domains.

## Upper-pair pilot: gate passed, other shape outputs unavailable

The stored set A upper-pair operating point from `paper/data/optima.json` (`x34_CLEVITE_long`) was used. The actual console run at Omega=6.9898826868350925, s/lambda0=58.59023385770698 gives parabolic b3-to-b4 partner power 0.970573135032595, difference -3.4029445928e-12 from the historical reference. The preregistered gate passes, and the distinct tracked branch labels are b4,b3,b2,b1,b0 in ascending Re k. The full upper-pair reciprocity discrepancy in this run is 0.0002161916494; this is not an independent validation. The run began the remaining cases but there is no retrievable output for either after disconnect. No shape ranking can be inferred.

Source: `upper_pilot_partial_console.json` (commit `423b780f7917f073227d520757abe60262c4e0a5`), transcribed from the observed console record.

## Literature

Additional checked publisher records in `docs/02_literature.md`, commit `bb2b9a4d6ae3128d13d315ad3d678eb8e2e385f7`: DOI 10.12989/sem.2017.62.3.325 (irregular common interface in a piezoelectric/reinforced composite and Love-wave phase velocity) and DOI 10.1061/JENMDT.EMENG-8598 (wave scattering at thermally conducting PE/PM interfaces with different boundary conditions). These further rule out broad novelty based merely on smart-material interface irregularity. They do not establish priority for a controlled finite-dip power comparison. Crossref and publisher confirmation of the close Negi–Singh candidate remains blocked; the full text remains unexamined.

## Claims table

| Claim | Status | Source |
|---|---|---|
| Refined-width partner powers are stable under two tested SEM mesh variations | Supported at fixed sampled points | `extrema_sensitivity.csv` |
| All wide ellipse cases stable under tested p and grading | Partly supported; batch incomplete | `wide_sensitivity_partial_console.csv` |
| A fourth guided branch is material at the lower-pair test point for all shapes | Supported for these depth calculations | `depth_pilot.csv` |
| Partner power insensitive to tested domain changes at common width | Supported locally | `depth_pilot_summary.json` |
| Upper-pair historical parabolic value reproduced | Supported for SEM gate | `upper_pilot_partial_console.json` |
| Shape ranking for upper pair | Unverified | Remaining outputs unavailable |
| Independent FEM verifies the profiles | Not supported by new evidence; not run | `fem_install_retry.txt` |
| Prior H2 intermediate triangular edge/apex test | Not supported; unchanged | `docs/31_paper3_independent_report.md`, `out/independent_followup/integral_summary.json` |
| Primary first-order ranking at equal phase/width | Partly supported; unchanged | Same |
| Novelty of shape effects in smart guides | Not established | `docs/02_literature.md` |

## Reproduction and outstanding work

From the repository root, in a fresh checkout (the scripts use exclusive creation of new CSVs and will refuse to overwrite existing generated data; for completed stages choose a separate worktree/output location if repeating):

```sh
python code/thermo_inclined/paper3/mesh_followup.py wide
python code/thermo_inclined/paper3/depth_upper_followup.py upper
```

The full outputs for the interrupted stages are not committed; their distinct console-partial files are preserved. The original local files might be recoverable when the environment reconnects. If unavailable, repeat those batches, preserving the partial records. Independent FEM gate and cases require scikit-fem (an official package wheel or functioning package-index network); use the instructions in docs/31. The remaining unverified tasks are: independent FEM, remaining wide/upper numerical results, independent mesh sensitivity, deep-domain flux accounting across more widths, shifted extrema locations under mesh refinement, broader upper-pair matched comparisons, and close literature full-text and DOI verification.

No merge, force push, old-data overwrite, material change, manuscript editing or submission.
