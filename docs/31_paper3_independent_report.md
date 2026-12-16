# Paper 3 — independent-check follow-up and reduced-model assessment

Date: 16 December 2026 (IST). Branch: `paper3-independent`, based on `paper3-shapes` at `9d73edd32e215ce6eee2abb83aa4e1f57b60b30b`. Set A, inclined poling, original materials, no alterations to WP3/WP4 or the manuscript. All newly reported scattering values are local numerical results of the inherited discretisation, not experimental data or global optima.

## 1. Preregistrations and execution

| File | Commit (before corresponding code) |
|---|---|
| `docs/31a_independent_predictions.md` | `e6d03830301815f843ce8b44f254e4d6d1b67119` |
| `docs/31b_integral_predictions.md` | `799190cafae2f31453149b6608b10ba3d497d078` |
| `docs/31c_wide_ranking_predictions.md` | `ca8a5fca16c7a4a8a9c1e2d08f3a39f3248e1fc1` |

The timestamp is in each preregistration commit message. The third registration is supplemental and was written after the primary ranking assessment, before the supplemental code and elliptic solves. It is not a replacement for the first ranking test. Executable numerical work used staged copies of the repository sources locally; direct Git network access was unavailable. New code and outputs were committed through the GitHub contents API to the named branch. No earlier data were replaced.

Throughout this report, output paths are relative to `code/thermo_inclined/paper3/out/independent_followup/` unless otherwise indicated.

## 2. Independent FEM: blocked before numerical gate

A real attempt to run `python -m pip install scikit-fem` failed because the Python package index could not be resolved. An import check failed with ModuleNotFoundError; no suitable cached wheel or alternative local Python environment was found. Thus there are **no new independent FEM results**, including no parabolic gate result. The original adapter has not been verified or repaired by execution. Under the specified stop rule, none of the other shape cases was run.

The preregistered gate is a parabolic Paper 1 reproduction to within 0.0006 in partner power; the six follow-up cases have tolerance 0.005. The following are **historical expected values, not new FEM predictions or observations**, copied from the parent Paper 3 outputs as specified in the preregistration:

| Shape | s/lambda0 = 4 | s/lambda0 = 9.915 |
|---|---:|---:|
| Parabolic | 0.34224936894 | 0.98755568026 |
| Triangular | 0.21774189868 | 0.84789408785 |
| Elliptic | 0.44127223965 | 0.92111551450 |

No difference or pass/fail can be calculated until the independent values exist. A gated driver `code/thermo_inclined/paper3/fem_followup_not_run.py` is supplied **not run**, using the independent triangular FEM mesh construction rather than deriving it from the SEM mesh. Historical Paper 1 gate settings and the Paper 3 domain settings are distinguished in the driver. A new independent numerical check must also assess FEM mesh sensitivity; no convergence order or error bound is asserted for non-self-similar meshes.

Run on a network-enabled checkout of this branch, from the repository root:

```sh
python -m pip install scikit-fem
python code/thermo_inclined/paper3/fem_followup_not_run.py gate
# Only if the gate succeeds:
python code/thermo_inclined/paper3/fem_followup_not_run.py cases
```

Return the installation/import log, gate output, and (only if passed) all case outputs and mesh details. Stop if the gate fails. See `fem_status.md`. Driver commit `839604f1c0f9a8e3a9c1bcb3e946f78524635c28`; status commit `96ae54ce98f178f64d159b2f65dd2a3ef5747af4`.

## 3. First-order integral: test against the SEM rankings

For the incident/partner branches, use the same signed local-mode coupling C_nm(d) and local wavenumber difference as the inherited coupled-mode calculation. With x increasing across the dip, define phi(x) = integral from -s/2 to x of Delta k(d(z)) dz, and I_nm = integral from -s/2 to s/2 of d'(x) C_nm(d(x)) exp(i phi(x)) dx. A common overall sign/phase is immaterial to |I_nm| squared. This is the first-order term obtained by holding the incident amplitude fixed and discarding back-action and other channels in the coupled-local-mode equations. It is not a unitary conversion model, nor an error-bounded approximation; the use of the inherited modal basis is not independent validation. For the elliptic profile the end-point singularity is removed in quadrature by an angular parameter, retaining the physical slope contribution. Signed coupling and coherent phase must be retained, rather than integrating absolute contributions. Accumulated phase alone does not specify this integral.

Preregistration: a cohort supports the ranking explanation only if complete rankings match in at least 80% of groups AND pairwise rankings in at least 90%; failure if complete rankings match in less than 50% OR pairwise agreement is less than 75%; otherwise partly supported. Ties within 1e-6 do not count as successes. Equal-phase is primary; other cohorts must be retained even if unfavourable.

Actual `integral_ranking.py` run (commit `a90ccf2c526fa31966a3513ba80028bf49f3fe62`):

| Cohort | Exact ranking | Pairwise agreement | Median absolute power-proxy error | Classification |
|---|---:|---:|---:|---|
| Equal accumulated phase | 3/4 (75%) | 11/12 (91.67%) | 0.252594 | Partly supported |
| Equal width, full stored sweep | 16/21 (76.19%) | 57/63 (90.48%) | 0.297991 | Partly supported |
| Equal area | 1/4 (25%) | 6/12 (50%) | 0.189571 | Not supported |
| Pilot widths | 1/3 (33.33%) | 7/9 (77.78%) | 0.426406 | Not supported |

Files: `integral_cases.csv` (commit `5e57c2dea4b85856802b6e9f0df82468ce014a4e`), `integral_ranks.csv` (`8ed6e3273faa4922461f6311340784648c67f01e`), `integral_summary.json` (`269bdcde25b9c315ec87e2882d219e3461e48eb3`). SEM comparisons here use stored parent results and new integral evaluations; no claim of a new independent SEM implementation. The maximum change in complex amplitude on doubling the quadrature resolution was 9.48e-13 for the primary cohorts, which assesses quadrature only.

The principal failure at equal phase is near the reference width 9.915: SEM orders parabolic > elliptic > triangular, whereas the first-order integral gives elliptic > parabolic > triangular. At equal area with reference width 4 the SEM ordering triangular > parabolic > elliptic is reversed by the integral. The first-order squared amplitude reaches 2.4147375 in the primary equal-phase cohort and 2.4201631 across the four primary-test cohorts; it is a proxy, not a probability, and was not clipped. The already stored full forward coupled-mode comparison, as collated by the current run, has median absolute differences of 0.001169 (equal phase), 0.001402 (equal width) and 0.001094 (equal area). It is a much more credible quantitative approximate description than the first-order integral near strong conversion. This remains a model based on the same local modes, not a proof of causality or independent validation.

### Supplemental wide-width test

Separate preregistration 31c covers widths 60, 80 and 100. The new `wide_ranking_followup.py` run agrees with the stored parabolic/triangular SEM and new elliptic SEM at all three rankings (3/3 exact, 9/9 pairwise). An initial slow start was stopped before producing data; the successful rerun used limited numerical-library threads.

| s/lambda0 | New elliptic SEM | Elliptic first-order | Complete ordering (both) |
|---:|---:|---:|---|
| 60 | 0.5539309902 | 0.7943629716 | elliptic > triangular > parabolic |
| 80 | 0.1986514304 | 0.3510124725 | elliptic > parabolic > triangular |
| 100 | 0.0004216619 | 0.0141246355 | parabolic > elliptic > triangular |

Files `wide_ranking.csv` (`0c83b1bdfa7ec9ad1af8f7d3c15aa214c9a0943f`), `wide_ranking_summary.json` (`688103e651106b9ca127f49c461d8c1992768c29`); code commit `8e6c79383f8410dbe1ab6f975c64ee1df576212f`. The elliptic wide cases extend beyond the previously investigated mesh sensitivity range. They are selected supplemental widths and do not overturn the partly supported primary ranking or establish power accuracy.

### H2 remains a failed preregistered numerical test

The parent triangular interval 30–42 did not support the preregistered edge/apex numerical hypothesis: historical edge-only median difference 0.06487114724, versus apex-plus-edge median difference 0.07211052993 (relative to the first-order model, not a rigorous error bound). The wide selected points do not rescue this hypothesis. The slope-jump derivation is a useful asymptotic mechanism but does not show universal prediction accuracy. The inherited strong H3 mesh sensitivity prediction was not supported at its tested widths; no mesh ladder was repeated for these new extrema and supplemental wide points.

## 4. Exact stored optimum and local extrema

New run `followup_extrema.py` (commit `7b7f0f9479de84be4395aab1395c270fb64448aa`) produces `optimum_check.json` (`d85edec73b9371efe201bf0edb8f8c43eb5ef11f`). At Omega = 4.956295, s/lambda0 = 9.9145, partner power is 0.9875558004392548. Against the rounded parent run at Omega = 4.956508 and s/lambda0 = 9.915 (0.9875556802573751), the difference is +1.201818797e-7. Against the earlier full-precision parent result the difference is +5.7656901475e-10. This checks reproducibility of the stored operating point, not a global optimum, and is not independent FEM.

Local bounded searches around each sampled interior extremum of the stored sweep were successful. Search windows extend two width units either side of the sampled extremum; width termination tolerance 0.002. Results from `refined_extrema.csv` (commit `abe40f206df5e8d23bca6d8a850ae20a5cfefa3a`):

| Shape | Type | Sampled width | Refined width | Refined partner power |
|---|---|---:|---:|---:|
| Parabolic | maximum | 10 | 9.912954 | 0.987555797 |
| Parabolic | maximum | 30 | 29.599610 | 0.663293071 |
| Parabolic | minimum | 20 | 20.223398 | 1.23501e-10 |
| Parabolic | minimum | 40 | 39.905448 | 7.65569e-9 |
| Triangular | maximum | 12 | 12.595570 | 0.943220323 |
| Triangular | maximum | 36 | 36.076873 | 0.106221832 |
| Triangular | minimum | 28 | 27.584968 | 7.00728e-8 |
| Elliptic | maximum | 8 | 8.471469 | 0.981303125 |
| Elliptic | maximum | 26 | 25.503743 | 0.867753771 |
| Elliptic | minimum | 18 | 17.154425 | 2.07651e-6 |
| Elliptic | minimum | 34 | 34.122630 | 2.73187e-6 |

The largest absolute changes in position (0.845575309) and power (0.022127355) both occur for the first elliptic minimum; its old sampled value was 0.0221294314. Deep minima should not be quoted as resolved physical zeros. There was no new mesh sensitivity test around these refined extrema. For comparable peaks/minima, spread in accumulated-phase periods versus a common-reference width measured in periods is 0.17757 versus 0.24760 (first maximum), 0.43137 versus 0.63479 (second maximum) and 0.47603 versus 0.62622 (first minimum). Phase alignment improves the positions but does not demonstrate a strong collapse. Equal-width mixes shape and mean depth; equal-area controls integrated depth; equal-phase controls the integrated local modal gap. These address different physical questions.

## 5. Mode convention and accounting

Use the manuscript M_j = tracked branch b_j (M1=b1, M2=b2, M3=b3, M4=b4). There is a correction to the requested description of Paper 2: in the read-only `docs/23_paper2_followup_report.md` evidence on its array-pilot branch, the b0,b1,b2 wavenumbers are reported in descending order, not ascending. The actual new exact-optimum run gives sorted ascending Re k = 4.854234946, 5.232341777, 6.570407291 with labels b2,b1,b0 respectively. The array returned by the trapped-mode routine can be ascending while tracked b labels run in the reverse order. Do not identify a mode merely by array index. In this three-mode guide, zero-based ascending indices 0,1,2 correspond to b2,b1,b0; in an n-mode contiguous reverse-labelled list index j maps to b_(n-1-j), but do not dynamically relabel physical branches when the domain admits additional modes. Adopt tracked labels throughout the paper.

Define power outside the trapped modes as P_out = 1 - sum over the selected trapped modes of (T+R) for a unit-power incident mode. This is an accounting deficit and is not a causal attribution. Paper 2's deeper-substrate evidence (historical, not reproduced here) found a fourth guided branch obscured by the 3h substrate truncation; at the single parabolic optimum approximately 0.0047 of 0.0082 outside the three selected modes was associated with that branch, while partner power was stable to six digits. Refer to power outside the trapped modes instead of assigning its physical destination. This study has not repeated deep-domain accounting for the three shape families.

## 6. Literature and novelty

See the appended literature audit in `docs/02_literature.md` (commit `e569ccc310708a8549604f7fee20f7c9ef8c531f`). Kubrusly et al. (2019), DOI 10.1016/j.ndteint.2018.10.007, and Kubrusly and Dixon (2021), DOI 10.1016/j.ultras.2021.106544, address elastic SH guided-wave interaction with thickness changes and mode conversion. Publisher-indexed DOI records and independent bibliographic sources were found; full publisher pages could not be opened. Pau and Achillopoulou (2017), DOI 10.3390/ma10070841, was checked at the publisher. Earlier guided-wave work already addresses nonuniform geometry, step/taper effects and scattering. In particular, Negi and Singh (2019) is a close Love-wave/piezoelectric irregularity lead that includes rectangular, parabolic and triangular shapes; candidate DOI 10.1121/1.5102165 is corroborated by PubMed but remains unchecked at Crossref/publisher, with conflicting secondary metadata requiring resolution. The literature log records other checked and unchecked leads; unchecked sources must not be presented as verified DOI references.

Geometry-dependent guided-wave scattering and comparing geometric profiles are not by themselves novel. The controlled equal-area/equal-phase analysis in the specific bonded inclined-poled PE/PM coupled guide, including limitations of phase-only and first-order descriptions, may be useful, but a distinct novelty claim cannot yet be established. Neither the strain-gradient term nor a phase/group-velocity plot is claimed as new. No journal suitability is asserted.

## 7. Claims table

| Claim | Status | Evidence |
|---|---|---|
| The stored rounded and exact operating points give effectively the same partner power in the present SEM | Supported for these runs | `optimum_check.json` |
| Local extrema are better located than on the coarse width grid | Supported for this discretisation | `refined_extrema.csv` |
| Strong phase collapse of all shapes | Not supported; partial positional alignment only | `refined_extrema.csv`, parent `docs/30_paper3_shapes_report.md` |
| First-order integral explains ranking at equal phase | Partly supported by preregistered criteria | `integral_ranks.csv`, `integral_summary.json` |
| First-order integral explains ranking at equal width | Partly supported | Same |
| First-order integral explains ranking at equal area or pilot widths | Not supported | Same |
| Selected supplemental wide-width rankings agree | Supported for those selected points only | `wide_ranking.csv` |
| First-order squared amplitude quantitatively predicts power near conversion maxima | Not supported | `integral_cases.csv` |
| Edge/apex estimate improves triangular test over 30–42 (H2) | Not supported; historical preregistered failure retained | parent report; `integral_summary.json` |
| Strong elliptic edge mesh sensitivity (H3) | Not supported at the inherited tested widths; unresolved at refined extrema and supplemental wide points | parent report; `wide_ranking_summary.json` |
| Independent FEM validates the new shapes | Not supported by new evidence (not run; gate blocked) | `fem_status.md`, `docs/31a_independent_predictions.md` |
| Missing power is exclusively an outgoing continuum contribution | Not supported | Paper 2 deeper-domain evidence, no new deep-domain run |
| Specific unambiguous novelty established | Not supported yet | `docs/02_literature.md` |

## 8. What remains unverified

- Installation and numerical execution of the independent scikit-fem adapter; Paper 1 reproduction gate; all six shape comparisons, independent mesh sensitivity and any quantitative differences.
- Further SEM mesh/p sensitivity at refined extrema and wide elliptic cases; local search is not a proof of global extrema.
- Mode-basis and interpolation sensitivity of the integral ranking beyond the quadrature check; upper pair comparison.
- Deeper-substrate accounting and fourth-mode participation for triangular and elliptic shapes.
- Full-text assessment of close prior work, publisher/Crossref confirmation of all marked unchecked DOIs (especially the Negi–Singh record), and a defensible distinct novelty statement.
- No COMSOL, experiment, independent verification or new global optimum was performed or claimed.

No earlier results, material constants, manuscript or Paper 2 branches were modified; no merge, force-push or submission.
