# Paper 2: outline (structure only, no manuscript text)

Branch `paper2-robustness`, made from `paper2-independent-check` at b29e459. Not merged. Date 2026-12-17.

Note on the number: docs/25 is also used on branch `paper1-wording-todo` (`docs/25_paper1_radiated_wording_todo.md` there records
the postponed paper-1 wording change). The two files have different names, but the number is shared; whoever merges both branches
should renumber one of them.

This file is a plan for paper 2. It holds no introduction text and no abstract. Every number below is copied from a
committed output file of this repository; the file is named next to it. All values are local numerical results for the
paper-1 structure (inclined-poled PZT-4 layer at 45° on CoFe2O4, parabolic dip H0/h = 0.3). No COMSOL run and no
experiment exists for paper 2.

## 1. Claim in one sentence

For two identical smooth dips on the paper-1 piezoelectric-on-piezomagnetic waveguide, the gap at which the partner
mode is fully suppressed or enhanced can be predicted from the one-dip transmission matrix alone (two-path rule for the
lower pair, forward multimode rule over all trapped modes for the upper pair), because reflection between the dips is
negligible.

## 2. Results supported by committed outputs (five)

| # | result | number | file |
|---|---|---|---|
| R1 | Lower pair (b1 → b2): the two-path rule M0, written from one-dip data before the sweep, places the extrema of the full-trace SEM cascade | 0–50 λ0: minima within 0.03–0.15 λ0, maxima within 0.13–0.49 λ0; fresh range 50–80 λ0: within 0.09 λ0 (maxima) and 0.012 λ0 (minima); r = 0.95: within 0.10 λ0 and 0.06 λ0 | `code/thermo_inclined/paper2/out/array/sweep_compare.txt`, `out/followup/B_compare.txt` |
| R2 | A half-converting dip (one-dip partner 0.50) makes the pair a gap-controlled switch | two dips give 0.94–0.96 at the predicted enhancement gaps and about 1e-5 at the predicted suppression gaps (low_half); r = 0.95: maxima 0.944 and 0.932, minima ≤ 1.5e-4 | `out/array/sweep_low_half.csv`, `out/followup/B_compare.txt` |
| R3 | The same rule holds for the second constant set of paper 1 (set B, Tang and Cao, 20 °C), prediction committed before the run | M0 criteria: minima positions 0.042 λ0 (limit 0.5), maxima positions 0.186 λ0 (limit 1.5), maximum values 0.013 (limit 0.06), largest minimum 2.6e-4 (limit 1e-2); all pass | `out/robustness/prediction_setB.txt`, `out/robustness/B_setB_compare.txt` |
| R4 | Upper pair (b3 → b4): the two-path rule fails, the forward multimode rule over the five trapped modes holds | all 6 maxima and 5 minima in 100–140 λ0 within 0.002 λ0 and 1.5e-4 in power | `out/followup/prediction_B.txt`, `out/followup/B_compare.txt` |
| R5 | Reflection between the dips is negligible, so the effect is inter-dip interference, not a Fabry–Perot effect | R ≤ 4e-6 (upper pair), ≤ 7e-7 (lower pair); set B 1.2e-6 | `out/array/sweep_up.csv`, `out/followup/B_sweep_up.csv`, `out/robustness/B_setB_compare.txt` |

Supporting check (not a result of its own): a second implementation (paper-1 scikit-fem FEM, own mesh and constants)
agrees with the SEM cascade for the lower pair at 8 extrema within 4.8e-4 (`out/independent/indep_twodip.txt`) and
at 4 slope points within 1.0e-3 on the fine mesh (`out/robustness/A_slope.txt`); see docs/26 for the coarse-mesh
exceedance (5.44e-3) and the upper pair.

## 3. Claims that are NOT supported and must not be made

1. **True half-space radiation.** All runs use a finite substrate (Ls = 3 h in the sweeps, up to 12 h in the depth
   studies) with a PML. The lower-pair power outside the trapped modes is a beat with the guided branch b3 near
   cut-off (docs/23), and the upper-pair remainder leaves through the PML and the end plane (docs/24). The word
   "radiation" is not justified.
2. **Upper pair checked by an independent code at all meshes.** The independent FEM agrees within 5e-3 at both upper-pair
   gaps only on the finest paper-1 mesh (−2.0e-3 and −7.5e-4); coarse, fine and finer miss the maximum (−6.4e-2,
   −7.2e-3, −6.2e-3). The difference falls as the independent port wavenumbers approach the converged SEM values, but
   the cause is not proven (docs/26 section 2). The prediction for the finer and finest meshes was written after the
   coarse and fine runs, so it is not blind.
3. **Other materials.** Set B is the same PZT-4 on the same CoFe2O4 substrate with a second measured constant set; it
   is not another material family. Nothing is claimed for other layers, substrates or poling angles.
4. **Temperature.** Set B is a 20 °C measurement. No temperature dependence was computed for paper 2.
5. **Convergence order, and frequencies beyond the tested ones.** Each set was tested at one or two frequencies; the
   SEM sweeps use one mesh family (scan mesh p = 5).
6. **More than two dips, other dip shapes, experiments, COMSOL.** None was run.

## 4. Figures needed

| figure | content | data file |
|---|---|---|
| F1 | geometry: layer, substrate, two dips, gap g, ports; mode labels b0 … b4 | none (schematic, drawn as in paper 1) |
| F2 | one-dip width scan: partner power against s/λ0, with the half-conversion width marked (r = 0.95 and set B) | `out/followup/B_width_scan_r095.csv`, `out/robustness/B_width_scan_setB.csv` |
| F3 | lower pair P(g), 0–50 λ0: M3 (SEM) with M0 and M2f, predicted extrema marked; set A low_half and set B | `out/array/sweep_low_half.csv`, `out/robustness/B_setB_sweep.csv` |
| F4 | upper pair P(g), 100–140 λ0: M3, forward multimode prediction, failing two-path M0 | `out/followup/B_sweep_up.csv` |
| F5 | independent FEM points on the SEM curves (extrema and slope points, lower pair; upper pair on four meshes) | `out/independent/indep_twodip.json`, `out/robustness/A_slope.json`, `out/robustness/A_up_coarse.json` … `A_up_finest.json` |
| F6 | power outside the trapped modes against g for Ls = 3–12 h (to show it is not radiation) | `out/followup/A_Ls.csv`, `out/followup/A_power.json` |

## 5. Weak points a reviewer will raise

1. **The interference idea has precedents.** Two transmissive couplers with a phase between them are a Mach–Zehnder
   interferometer; in quantum mechanics this is Ramsey's separated fields and Landau–Zener–Stückelberg interferometry
   (paper 1 already cites Shevchenko 2010). A direct optical precedent is the cascaded-mode interferometer
   (Lu et al., arXiv 2410.03081). Paper 2 has to state what is new: the elastic/piezoelectric setting, the
   smooth-dip mode converter from paper 1, and the multimode rule for the upper pair.
2. **The formula is simple.** M0 is |t_mn|²(|t_mm| + |t_nn|)² at the maxima; a reviewer may call it textbook. The value
   of the paper lies in showing where it works and where it fails (R4), not in the formula.
3. **Single material family.** Set B is a second constant set of the same PZT-4/CoFe2O4 pair (section 3, item 3).
4. **One mesh family for the sweeps.** All P(g) curves come from the SEM scan mesh; the independent FEM checks only
   points, and its upper-pair agreement needs the finest mesh.
5. **Shared one-dip S-matrix.** The predictions M0 and M2f are built from the same SEM one-dip block as the reference
   M3, so prediction and reference are not independent; only the independent FEM points break this, and only at the
   tested gaps.
6. **Finite substrate.** Ls = 3 h in the sweeps; the depth studies (docs/23, docs/24) show small changes, but no
   half-space result exists.
7. **Coarse-mesh slope exceedance.** On the coarse independent mesh one slope point differs by 5.44e-3 (tolerance
   5e-3); it is within 1.04e-3 on the fine mesh.

## 6. Literature to search and check before writing (do not cite from memory)

Status "unchecked" means the DOI was not checked at the publisher or an official listing in this task. Entries
already in `paper/manuscript/refs.bib` were checked for paper 1 by its own process; their status is not re-checked
here.

| topic | item | status |
|---|---|---|
| LZS interferometry | Shevchenko, Ashhab, Nori, Phys. Rep. 492 (2010) 1–30, doi:10.1016/j.physrep.2010.03.002 | in paper-1 refs.bib (Shevchenko2010); DOI also shown on arXiv 0911.1917 |
| LZS interferometry, review | Ivakhnenko, Shevchenko, Nori, "Nonadiabatic Landau–Zener–Stückelberg–Majorana transitions, dynamics, and interference", Phys. Rep., doi:10.1016/j.physrep.2022.10.002 | unchecked (DOI as shown on arXiv 2203.16348 only) |
| optical precedent | Lu, Benea-Chelmus, Ginis, Ossiander, Capasso, "Cascaded-mode interferometers: spectral shape and linewidth engineering", arXiv 2410.03081 | unchecked (no journal or DOI on the arXiv record seen) |
| Ramsey method | Ramsey, separated oscillatory fields (Phys. Rev. 1950) | not yet searched |
| Mach–Zehnder with two 3 dB couplers, directional couplers | textbook and integrated-optics sources | not yet searched |
| guided waves, two or more notches or thinning regions, interference against spacing | Lamb and SH wave scattering by multiple defects | not yet searched |
| periodic / Bragg mode conversion in plates | grating-assisted mode conversion of Lamb or SH waves | not yet searched |
| coupled-mode theory | Haus and Huang 1991, doi:10.1109/5.104225; Yariv 1973, doi:10.1109/JQE.1973.1077767 | in paper-1 refs.bib |
| SH mode conversion at thinning | Kubrusly et al. 2019 NDT&E doi:10.1016/j.ndteint.2018.10.007; Data in Brief doi:10.1016/j.dib.2018.11.053; Kubrusly and Dixon 2021 Ultrasonics doi:10.1016/j.ultras.2021.106544 | checked on Crossref in docs/21; the 2021 paper not read |
| Pau 2017 (mode conversion, in paper-1 refs.bib) | as in refs.bib (Pau2017) | in paper-1 refs.bib |
| set B constants | Tang and Cao 2015 and its erratum (paper 1, section 2) | in paper 1; not re-checked here |

## 7. Evidence table and figure list, 2026-12-17 (branch `paper2-closure`, from 8a41ce8)

Added after docs/27 (`docs/27_paper2_closure_report.md`). Sections 1 to 6 above are left as they were; where this section
differs from them, this section is the newer state. No manuscript text. Paths are under `code/thermo_inclined/paper2/`
unless stated. "SEM" is the spectral-element code with the full-trace cascade M3 (scan mesh p = 5, Ls = 3 h, unless a
refined setting is named); "independent FEM" is the paper-1 scikit-fem code `wp4/indep.py` through `indep_twodip.py`.
Set A is the paper-1 main constant set; set B is Tang and Cao (20 °C) as in paper 1, Table "mat". All values are local
numerical results; no COMSOL run and no experiment exists.

### 7.1 Evidence table

| # | claim | material set | pair | frequency (Ω/Ω0) | SEM result (value, file) | independent-FEM result (value, file, mesh) | status | what a referee would still ask |
|---|---|---|---|---|---|---|---|---|
| E1 | Two-path rule M0, written from one-dip data, places the lower-pair extrema of P(g) | A | b1 → b2 | 0.9096 (low_half), 0.95 | minima within 0.03–0.15 λ0, maxima within 0.13–0.49 λ0 (0–50 λ0); fresh range 50–80 λ0 within 0.09 / 0.012 λ0; r 0.95 within 0.10 / 0.06 λ0 (`out/array/sweep_compare.txt`, `out/followup/B_compare.txt`) | extrema: 8 of 8 within 4.8e-4 in P (`out/independent/indep_twodip.txt`, coarse and fine) | supported | convergence of the SEM sweep mesh itself (only point checks by the independent code) |
| E2 | A half-converting dip makes the pair a gap-controlled switch | A | b1 → b2 | 0.9096, 0.95 | maxima 0.94–0.96, minima about 1e-5 (low_half); r 0.95: 0.944, 0.932 and ≤ 1.5e-4 (`out/array/sweep_low_half.csv`, `out/followup/B_compare.txt`) | slope points: 3 of 4 within 5e-3; fine mesh ≤ 1.04e-3, coarse low_half +5.44e-3 (`out/robustness/A_slope.txt`, coarse, fine) | supported (SEM); partly supported (independent, slope points) | why the coarse low_r095 slope point is ten times its beat estimate |
| E3 | The same rule holds for set B | B | b1 → b2 | 1.0847 (r_B) | C1–C4 pass: 0.042 λ0, 0.186 λ0, 0.013, 2.6e-4 (`out/robustness/B_setB_compare.txt`) | max −1.92e-3 (coarse), −7.8e-4 (fine); slope −3.49e-3 (coarse), −6.7e-4 (fine); 4 of 4 within 5e-3 (`out/closure/Bb_indep_coarse.txt`, `Bb_indep_fine.txt`) | supported | the coarse maximum differs by about four times the expected few 1e-4 (the dips, not the gap phase) |
| E4 | Set B at a second frequency, prediction committed first | B | b1 → b2 | 1.0305 (0.95 r_B) | C1–C4 pass for M0: 0.012 λ0, 0.061 λ0, 0.007, 4.8e-5; M2f also passes (`out/closure/prediction_B2.txt`, `B2_compare.txt`) | none (not run at this frequency) | supported (SEM only) | an independent point at this frequency; a third frequency |
| E5 | Upper pair: M0 fails, forward multimode rule M2f over the five trapped modes holds | A | b3 → b4 | 1.3934 | 6 maxima and 5 minima in 100–140 λ0 within 0.002 λ0 and 1.5e-4 (`out/followup/prediction_B.txt`, `B_compare.txt`) | see E6 | supported (SEM) | the same rule on a converged second code |
| E6 | An independent code reproduces the upper-pair P(g) | A | b3 → b4 | 1.3934 | refined SEM (p7e2, p6e3; Ls 4.5 h, Lp 3 h): 0.137702 and 0.025596 at 100.648 and 104.527 λ0, the two settings within 2.4e-6, 1.41e-3 and 2.9e-4 above the docs/26 scan reference (`out/closure/A_sem_p7e2.txt`, `A_sem_p6e3.txt`) | finest mesh (0.085, 7/10/5): −3.44e-3 and −1.04e-3 against the refined SEM (`out/robustness/A_up_finest.txt`); two finer meshes (8/12/6, 9/14/6) not usable: one-dip check off by 1.6e-2 and 5.8e-2, port step at the limit of double precision (`out/closure/A_xmesh_diag.txt`) | partly supported | agreement below 1e-3 by a second code; needs a port condition that does not invert the full Floquet eigenvector matrix |
| E7 | Reflection between the dips is negligible (interference of forward paths, not a Fabry–Perot effect) | A, B | both | all tested | R ≤ 4e-6 (upper), ≤ 7e-7 (lower), set B 1.2e-6 (r_B) and 1.5e-6 (0.95 r_B) (`out/array/sweep_up.csv`, `out/followup/B_sweep_up.csv`, `out/robustness/B_setB_compare.txt`, `out/closure/B2_compare.txt`) | R ≤ 5e-7 for set B (`out/closure/Bb_indep_*.json`) | supported | none beyond E6 |
| E8 | The two-dip result does not depend on the substrate depth where all guided branches are already trapped at Ls = 3 h | A, B | b3 → b4 (A), b1 → b2 (B) | 1.3934 (A), r_B (B) | set A upper pair, Ls 3–12 h: partner change 1.6e-5, power outside the trapped modes 3.8e-4, no further trapped mode (`out/independent/B_upLs.txt`, docs/24); set B, Ls 3, 6, 12 h: b0–b3 trapped at every depth, partner change ≤ 4.0e-6, no fifth trapped mode (`out/closure/Bc_Ls.txt`). Not so for the set-A lower pair: there the guided branch b3 is cut off by the 3 h substrate and trapped from Ls = 6 h (`out/followup/A_Ls.txt`, docs/23) | none | supported (SEM) for the depths and pairs tested | a half-space (unbounded substrate) result; the set-A lower pair with Ls ≥ 6 h in the sweep |
| E9 | Power outside the trapped modes is lost to an unbounded substrate | – | – | – | not computed; all runs use a finite substrate with a PML | – | not supported | do not claim it |
| E10 | Other materials, temperature, other dip shapes, more than two dips, COMSOL or experiment | – | – | – | none run | none | not supported | do not claim them |

### 7.2 Figures and their data files

| figure | content | data file(s) | can be drawn now from committed outputs |
|---|---|---|---|
| F1 | geometry: layer, substrate, two dips, gap g, ports, branch labels | none (schematic) | yes (schematic, as in paper 1) |
| F2 | one-dip width scans with the half-conversion width marked: set A r 0.95, set B r_B, set B 0.95 r_B | `out/followup/B_width_scan_r095.csv`, `out/robustness/B_width_scan_setB.csv`, `out/closure/B2_width_scan.csv` | yes |
| F3 | lower pair P(g), 0–50 λ0: M3 with M0 and M2f, predicted extrema marked; set A low_half, set B r_B and 0.95 r_B | `out/array/sweep_low_half.csv`, `out/robustness/B_setB_sweep.csv`, `out/closure/B2_sweep.csv` | yes |
| F4 | upper pair P(g), 100–140 λ0: M3, M2f prediction, failing M0 | `out/followup/B_sweep_up.csv` | yes |
| F5 | independent FEM points on the SEM curves: lower-pair extrema and slope points (set A), set B maximum and slope point, upper pair on the docs/26 meshes with the refined SEM values | `out/independent/indep_twodip.json`, `out/robustness/A_slope.json`, `out/closure/Bb_indep_coarse.json`, `Bb_indep_fine.json`, `out/robustness/A_up_coarse.json` … `A_up_finest.json`, `out/closure/A_sem_p7e2.json` | yes (the upper-pair panel would show agreement only to 3.4e-3) |
| F6 | power outside the trapped modes against Ls (3–12 h): set A lower pair (b3 trapped from 6 h), set A upper pair, set B at one gap | `out/followup/A_Ls.csv`, `out/followup/A_power.json`, `out/independent/B_upLs.json`, `out/closure/Bc_Ls.json` | yes |

### 7.3 Literature correction

The candidate reference listed in section 6 as "Lu et al., arXiv 2410.03081" is published as Lu, Benea-Chelmus,
Ginis, Ossiander, Capasso, "Cascaded-mode interferometers: spectral shape and linewidth
engineering", Science Advances 11(12), eadt4154 (2025), doi:10.1126/sciadv.adt4154. Cite the journal version, not the
arXiv identifier. The three candidate DOIs of section 6 (Shevchenko et al. 2010, 10.1016/j.physrep.2010.03.002;
Ivakhnenko et al., Phys. Rep. 995 (2023) 1–89, 10.1016/j.physrep.2022.10.002; Lu et al. 2025, 10.1126/sciadv.adt4154)
were checked at Crossref on branch `paper2-lit-check` (`docs/02_literature.md` there, commit 3e5d356). That check covered
metadata only; the papers were not read in full, so the interference-precedent statements of section 5, item 1, are not
read-checked. The other rows of section 6 keep their status.
