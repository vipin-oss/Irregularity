# Final scientific verification report (manuscript stage)
Date 2026-12-15 (updated for the final revision, 30-page manuscript, 57 references, 13 figures). Branch `wp1-solver-validation`. Heat off. All values numerical, for the stated data sets; nothing is experimentally validated.
"EXECUTED" = run in this session; "STORED" = taken from earlier stored outputs (WP1-WP5), not re-run now.

## 1. Targeted checks requested by the GPT review
| item | result | status |
|---|---|---|
| Tang-Cao Table I against the erratum (10.1063/1.4921128) | Erratum page re-read at the publisher: corrected Table I columns and the switched eps11^T/eps33^T labels confirmed; sample values c11 13.910, c12 7.544, c33 12.644 at 20 C match our table. The full 20-120 C table was read in the closure session (docs/19); **this session re-confirmed only the 20 C sample values**. | partly EXECUTED, rest STORED |
| Mode identity, 120/20 scenario (4 -> 3 trapped modes) | Lost mode is b3 (lowest k, disappears at continuation lambda 0.775, near cut-off). b0,b1,b2 keep identity, min MAC 0.99998. `data/mode_identity_TC120.json` | EXECUTED |
| TC20 x34 (0.954) independent check | Independent FEM 0.9505 (coarse) -> 0.9537 (fine); SEM 0.9538 | EXECUTED |
| x34 set A continuation beyond s/lambda0 = 40 | Sampled r = 0.895-0.930, s/lambda0 2-120 (step 2): best sampled 0.9370@66 (r .905), 0.9547@64 (.910), 0.9553@62 (.915), 0.9586@58 (.920), 0.9585@56 (.925), 0.9471@54 (.930). Nelder-Mead refinement: **0.9706 at r 0.9206, s/lambda0 58.6** (radiated 0.020). The earlier 0.887 (s=39.4) is a different local maximum. No global-optimality claim. | EXECUTED |
| Independent FEM at that point | coarse 0.9327, intermediate 0.9675 (SEM 0.9706, difference 3e-3); finer mesh exceeds 7 GB RAM, not run. For s/lambda0 = 39.4: coarse 0.8814, intermediate 0.8883 (SEM 0.8869). | EXECUTED (not converged to better than 3e-3) |
| SEM sensitivity at the long point | order 5/6/7: 0.97057/0.97051/0.97051; Ls 4.5: 0.9711; PML beta 6: 0.9719; 3 el/unit: 0.9705. Reciprocity defect 2e-4 (larger than short dips). Sensitivity: 6e-4 to substrate truncation (Ls 4.5), 1.4e-3 to absorbing-layer strength (beta 6); this and the independent-program agreement (3e-3) are observed differences, not a rigorous error estimate. `data/sem_conv_long.json` | EXECUTED |
| Optimiser bounds and termination | All Nelder-Mead runs "terminated successfully", optima interior (r in [0.8,1.5], s in [2,40] or [2,120]). `data/optima.json` | EXECUTED |
| Historical results and superseded temperature numbers | WP1-WP5 files untouched (only new files under `paper/`); docs/19 lists docs/18 temperature numbers as superseded; the manuscript uses no thermal result. | EXECUTED (git status) |

## 2. Model checks
| check | evidence | status |
|---|---|---|
| Constitutive, balance, surface and interface conditions (Eqs. 2-6) | match the solver (`wp3/fe2d.py`: Q blocks, J2=0 at surface, conforming interface) by reading; sign conventions of D, B and the power expression (Eq. 8) agree with `Modes.P` | EXECUTED (read) |
| Flat-guide benchmark gamma = 0 vs Liu et al. closed determinant (own 9x9 code, itself checked against classical Love limit) | 55 points, max relative difference of c: 8e-5 | EXECUTED |
| Liu 2008 published figures 2, 4, 5 | reproduced to figure-reading accuracy; three inconsistencies in the paper noted (code/benchmark_liu2008/README.md) | STORED |
| Energy conservation | passive; radiated = 1 - guided, minimum over 1400 scan points -6.4e-6 (truncation artefact of a near-cut-off incident mode, docs/16); manuscript says non-negative within numerical accuracy and quotes this residual | STORED |
| Reciprocity |T_mn - T_nm| | <= 1e-7 in the scans used for Fig. 10; 7.8e-6 maximum over all WP4 scans (manuscript Section 4.3 states both: 8e-6 for short-dip scans, <1e-7 for the Fig. 10 scans; 2e-4 for the long dip with the standard substrate depth, 1.2e-5 with Ls=4.5h) | EXECUTED / STORED |
| Order convergence at two optima | p 5 -> 7 changes partner power by <= 5e-5 | EXECUTED |
| Coupled-mode model vs 2D | x12: <= 1e-2 (narrowest dips), 3e-3 for s/lambda0 > 14; x34: two modes fail (up to 0.7), all trapped modes <= 0.004 for s/lambda0 >= 14; conclusions now state this split; no rigorous bound | STORED |
| Edge asymptotics | ratio computed/estimate 1.00-1.03 at s/lambda0 = 1600 (x34 H0 0.3 needs ~1600). Observed maxima lie near odd multiples of pi in the phase difference, while the plus-sign boundary term alone gives 2 pi N; Appendix B now states that the interior integral is not negligible at the computed widths (C and dk vary strongly with depth), so only the amplitude is claimed | STORED |
| Mode tracking | MAC continuation in material and depth; min MAC 0.99998 (this session), earlier WP4/WP5 values | EXECUTED / STORED |

## 3. Manuscript claims against sources
Every number in the abstract, Sections 4.1-4.6 and the conclusions was compared with the stored data (tables in `data/`, wp4, wp4_addendum, wp5_closure). One text error found and corrected (order-convergence statement quoted 4 -> 7; the data support 5 -> 7). The 98.8 % value is stated as a local numerical optimum for set A only.

## 4. Not done / limits
- No experimental validation; no commercial-code comparison; independent FEM shares the model equations.
- Independent FEM at the long x34 point: five meshes (214 200 to 627 000 DOF), 0.9327 / 0.9675 / 0.9686 / 0.9709 / 0.9711, non-monotone; agreement with SEM 5e-4 (not an error bound). See q1_revision_checks.md.
- Radiation: direct flux accounting for 8 cases only (closure <= 5e-13, internal consistency); all other radiated values inferred from the deficit.
- Surface condition D2 = B2 = 0 is idealised; metallised (phi = 0) test moves the optimum strongly (T at open optimum 0.15 / 0.12); exterior field not modelled.
- Inverse-square envelope only for the isolated lower pair at Omega0; detuned upper pair interior remainder 3.6-5.6 x edge term.
- Maps are limited to s/lambda0 <= 40 except the extended x34 set-A map (20-100, r 0.88-0.96, finished; branch absent at r 0.88, 0.89, 0.96).
- Corner singularity exponent at the dip edges not derived.
- Reduced-model remainder not attributed to radiation alone.
- (Superseded) earlier draft had 34 entries; the final manuscript cites 57 entries. All DOIs were checked at Crossref or the publisher/DOAJ listing (Akshaya 2025 confirmed at DOAJ and the journal page); entries without DOI (Rose 2014, Ezzin, Zhang, Jin, Liu 2010, Cho-Rose 1996, Marical, Snyder-Love, Komatitsch 1998/1999) are listed with journal data only. Obsolete:  (the Research-Skills plan asks ~50-60); only entries with metadata checked in Crossref or the publisher are used. The focused literature search was limited to the sources below; no claim that nothing similar exists.
- Fonts: STIXGeneral/Nimbus Roman instead of Times New Roman (not installed).
- The journal class (elsarticle) is not installed; the manuscript uses `article`. No target journal was invented. Author name/affiliation were taken from the repository's CLAUDE.md; affiliation wording needs the author's confirmation.

## 5. Literature and novelty (what was searched)
Searched (2026-12): guided-wave mode conversion in thickness-varying plates (Pagneux-Maurel 2002/2006, Folguera-Harris 1999, El-Kettani 2004, Charau et al. 2025/2026; a 2026 Ultrasonics paper by Yu et al. on arbitrarily varying thickness was seen in listings but not read, so not cited), magneto-electro-elastic layered waves (Liu 2008, Chen 2007, Kong 2018, Nie 2012, Akshaya 2025), irregular-interface SH studies (Chattopadhyay 2008 and the author's papers), veering/coupled-mode/Landau-Zener references. In this material none computes a full two-dimensional multimode scattering matrix for an inclined-poled PE/PM layer with a dipped interface, with edge asymptotics and dataset re-optimisation. That is a statement about the sources read, not about all literature. A high conversion percentage is not itself claimed as novelty.

## 6. Final-revision checks (GPT remaining issues)
- Short-dip reciprocity, radiated-power sign, reduced-model qualification, PML sensitivity, Appendix B phase offsets, 'compact' qualification, duplicate title/author/date: corrected in the manuscript (see change_log.md).
- All 30 pages inspected individually at 80 dpi (two per image); one overfull equation (Q-matrix entries) split into two lines. Fig. 1(a) axis labels are slightly crowded but legible.
- Figure-by-figure consistency: numbers in captions and text compared with data (Table 3, Fig. 7 map maxima 0.9586 sampled / 0.9706 search).

## 7. Final technical revision (q1-manuscript-revision)
See `q1_revision_checks.md`, section 'Second pass', for the item-by-item result, evidence path and remaining limitation. Manuscript now 37 pages; no undefined references; no overfull boxes; every page inspected at 80 dpi (pairs) with enlarged views of Figs. 6, 16, 17.
