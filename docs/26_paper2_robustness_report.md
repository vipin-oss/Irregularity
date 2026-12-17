# Paper 2: robustness of the two-dip results, and the structure of paper 2

Branch `paper2-robustness`, made from `paper2-independent-check` at b29e459. Not merged. Date 2026-12-17.

All values are local numerical results for the paper-1 structure (inclined-poled PZT-4 layer at 45° on CoFe2O4,
parabolic dip H0/h = 0.3). They are not experimental results. No COMSOL run was made. No material constant was
changed: set B is built from the paper-1 code path for set B (`wp5_closure/common6.tang_cao(20)`, `qm()`), with the
constants exactly as in paper 1, Table "mat". Paper 1 (`paper/`) is not touched. The independent FEM is
`wp4/indep.py` with the driver `paper2/indep_twodip.py`, both unchanged; the new driver `paper2/indep_robust.py`
imports them.

Notation as in docs/22 to docs/24: s the dip width, g the edge-to-edge gap, λ0 the reference wavelength (1.078167 h
for the lower pair, 0.883002 h for the upper pair, the same scale for set B), b0, b1, … the guided branches,
P(g) the two-dip partner power, M3 the SEM full-trace cascade (reference), M0 the two-path rule, M2f the forward
multimode rule.

Note on numbering: docs/25 is also used on branch `paper1-wording-todo` (`docs/25_paper1_radiated_wording_todo.md`).
This branch adds `docs/25_paper2_outline.md`. The names differ; the number is shared.

## 0. Summary

1. **Task A(a), slope points (lower pair): 3 of 4 within the written 5e-3.** The coarse independent mesh for low_half
   differs by **+5.44e-3, above the tolerance**; the fine mesh gives +1.04e-3. low_r095 gives −2.77e-3 (coarse) and
   −1.73e-4 (fine). At slope points P depends on the beat phase to first order, so these differences are 10 times
   those at the extrema (docs/24: at most 4.8e-4), as expected beforehand.
2. **Task A(b), upper pair (b3 → b4): ran without difficulty, agreement only on the finest mesh.** Peak memory
   0.16–0.20 GB and 60–188 s in total per mesh, single thread, so the run was not too heavy and was not shrunk.
   Coarse and fine miss the written 5e-3 at the first maximum (−6.35e-2, −7.16e-3) and coarse also at the minimum
   (−1.07e-2). An addendum prediction for the two finest paper-1 meshes was written after these runs (so not blind):
   the finer mesh **fails** it at the maximum (−6.23e-3; minimum −1.92e-3), the finest mesh **passes** it at both gaps
   (−2.04e-3, −7.50e-4). The independent mode labels map one to one to b4, b3, b2, b1, b0 by nearest wavenumber.
3. **Task A(c), why the one-dip coarse difference (2.3e-3) shrinks at the two-dip maxima (≤ 4.8e-4):** one explanation
   was tested and not refuted. The two-path maximum is stationary in the one-dip conversion T at T = 1/2, so the
   first-order effect of the T error cancels against the change of the through amplitudes. The remaining few 1e-4
   are not explained by M0.
4. **Task B, set B: the two-dip rule holds at the one frequency tested.** Prediction committed before any two-dip run;
   all four criteria pass for M0 (0.042 λ0, 0.186 λ0, 0.013, 2.6e-4) and for M2f. SEM only, one discretisation.
5. **Task C: `docs/25_paper2_outline.md` written** (claim, five supported results with files and numbers, unsupported
   claims, figures with data files, weak points, literature to check). No introduction text and no abstract.

## 1. Predictions written before the runs

| file | content | written (UTC) | commit (UTC) |
|---|---|---|---|
| `code/thermo_inclined/paper2/out/robustness/prediction_A.txt`, `.json`, driver `indep_robust.py` | A(a) slope gaps and expected P (SEM M3), A(b) two upper gaps and expected P, A(c) hypothesis H-c and its failing test; tolerance 5e-3; stop rule 7 GB or 60 min per gap | 2026-12-17 03:18:35 | e58904c, 03:18:54 |
| `out/robustness/prediction_setB.txt`, `.json`, `B_width_scan_setB.csv`, `predict_setB.py` | set B one-dip width scan and the M0 and M2f extrema over 0–50 λ0; criteria C1–C4 | 2026-12-17 03:19:47 | 17650c0, 03:20:46 |
| `out/robustness/prediction_A_addendum.txt` | A(b) on the paper-1 finer and finest meshes; written after the coarse and fine results (stated in the file) | 2026-12-17 03:29:19 | 7f75415, 03:29:19 |

Outputs: 82f1a00 (A(a), A(c), A(b) coarse and fine, set-B sweep, `sweep_setB.py`); cab166a (A(b) finer and finest,
port-wavenumber diagnostic `sem_k_up.py`, `A_up_k_convergence.txt`). Every prediction commit precedes the runs it
tests. One wording slip in the outputs: the header of `A_up_finer.txt` and `A_up_finest.txt` names
`prediction_A.txt`; the expected values are the same there, but the pass mark for these two meshes is the addendum.

## 2. Task A: independent FEM at slope points, upper pair

### 2.1 A(a) slope points

Slope gap = first predicted M0 minimum + one quarter of the beat period 2π/|k_b1 − k_b2|, as asked:
low_half 52.5704 + 15.4147/4 = 56.4240 λ0, expected P 0.467465 (0.492 of the M0 maximum); low_r095
6.9546 + 17.3720/4 = 11.2976 λ0, expected 0.461212 (0.499). Same meshes as docs/24.

| case | mesh | P indep | P SEM (M3) | difference | within 5e-3 | beat Δk error (/h) |
|---|---|---|---|---|---|---|
| low_half | coarse | 0.472905 | 0.467465 | +5.44e-3 | **no** | +1.85e-4 |
| low_r095 | coarse | 0.458442 | 0.461212 | −2.77e-3 | yes | +4.75e-5 |
| low_half | fine | 0.468505 | 0.467465 | +1.04e-3 | yes | +1.73e-5 |
| low_r095 | fine | 0.461039 | 0.461212 | −1.73e-4 | yes | +3.46e-6 |

File: `out/robustness/A_slope.txt`, `.json`. The written estimate for the coarse low_half point was "about 5e-3, at or
just above the tolerance, P_indep higher"; sign and size match. For coarse low_r095 the difference (−2.8e-3) is about
ten times the estimate from the beat error alone (3e-4); the phase error inside the dips was not estimated
beforehand and is the likely remainder (not tested). The tolerance was not changed.

### 2.2 A(b) upper pair, gaps 100.648 λ0 (first maximum) and 104.527 λ0 (first minimum)

Ω = 7.592830, s = 5.960265 h. Expected P (SEM M3): 0.136294 and 0.025304.

Mode labels. Each SEM label is matched to the right-going quasi-guided independent port mode with the nearest real
wavenumber (`indep.pick`, unchanged). On the coarse mesh: b4 6.942747 → 6.935605, b3 7.115619 → 7.110186,
b2 7.915833 → 7.913632, b1 8.884886 → 8.876352, b0 10.117696 → 10.097964 (k h). The five picks are distinct, the
independent port has exactly five forward quasi-guided modes, and the nearest other mode is at least 0.167 /h away,
more than 20 times the largest wavenumber difference. So b3 and b4 are the independent modes 2 and 1 in order of
increasing k (b4 the smallest), and the map is one to one on all four meshes.

| mesh (hx, layer/substrate/PML rows) | columns | peak RSS | total time | one-dip T b3→b4 (SEM 0.817422) | max: P indep, diff | min: P indep, diff |
|---|---|---|---|---|---|---|
| coarse (0.17, 4/7/4) | 607–627 | 0.16 GB | 60 s | 0.836343 | 0.072788, **−6.35e-2** | 0.014558, **−1.07e-2** |
| fine (0.12, 6/10/6) | 859–888 | 0.19 GB | 135 s | 0.819829 | 0.129136, **−7.16e-3** | 0.023345, −1.96e-3 |
| finer (0.10, 6/9/5) | 1029–1063 | 0.18 GB | 139 s | 0.819234 | 0.130068, **−6.23e-3** | 0.023382, −1.92e-3 |
| finest (0.085, 7/10/5) | 1212–1252 | 0.20 GB | 188 s | 0.817964 | 0.134257, −2.04e-3 | 0.024555, −7.50e-4 |

Files: `out/robustness/A_up_coarse.txt` … `A_up_finest.txt` (and `.json`). The power outside the trapped modes agrees
within 1e-3 on fine and finer meshes and better on finest (0.0800 / 0.1034 against 0.0801 / 0.1031).

Size of the run. The task allowed 2 CPUs and about 8 GB. The machine had 4 cores and 15 GB; all runs used one thread.
Peak memory never passed 0.20 GB and no gap took more than 55 s, so the stop rule (7 GB or 60 min per gap) was never
reached and the problem was not reduced.

Verdict against the written predictions: `prediction_A.txt` (coarse and fine): **fails** at the maximum on both meshes
and at the minimum on coarse. Addendum (finer and finest, not blind): **fails** on finer at the maximum, **passes** on
finest at both gaps. The addendum's expectation (beat error falling as hx⁶) was wrong: from fine to finer the beat
errors hardly changed. The fine mesh of `indep_twodip.py` (hx 0.12, 6/10/6 rows) already has as many layer rows
as finer (hx 0.10, 6/9/5), and only finest has more (7). The port wavenumbers depend mainly on the element rows across
the cross-section, not on hx, so finer is not a refinement of fine in that sense. The coarse and fine meshes are those
of docs/24; finer and finest are paper 1, Table "longfem", used as they are.

Diagnostic, added after the runs, no pass mark (`sem_k_up.py`, `out/robustness/A_up_k_convergence.txt`). The SEM
port wavenumbers at this frequency change by at most 1e-6 between the p = 7 and p = 8 cross-sections; the SEM scan
mesh used for the reference differs from them by 9.6e-6 (b3 − b4) and 9.0e-5 (b2 − b4) /h. The independent beat
errors against the same values are: coarse 1.7e-3 / 5.0e-3, fine 1.7e-4 / 5.7e-4, finer 1.5e-4 / 5.2e-4, finest
6.2e-5 / 2.3e-4 /h. The P difference falls in the same order (−6.4e-2, −7.2e-3, −6.2e-3, −2.0e-3), which points to
the cross-section resolution of the independent ports as the main source. This is a correlation, not a proof: at a
maximum P is insensitive to a small phase error in a two-path picture, and the upper pair is multimode, so the
mechanism by which these phase errors change P at 100.648 λ0 was not tested.

### 2.3 A(c) note on the one-dip coarse difference

docs/24 section 6, item 3: on the coarse mesh the one-dip partner differs from the SEM by 2.3e-3, but the two-dip maxima
differ by at most 4.8e-4. Explanation tested (H-c, written in `prediction_A.txt`): the two-path maximum
T(|t_mm| + |t_nn|)² behaves like 4T(1 − T), which is stationary at T = 1/2; when T falls, the through amplitudes rise,
and the first-order change cancels. Failing test: the M0 maximum built from the independent one-dip matrix must lie
within 1e-3 of the M0 maximum built from the SEM one-dip matrix. Result (`out/robustness/A_onedip.txt`): low_half
−3.30e-4, low_r095 −3.74e-4, so H-c passes; the T error alone would give −4.43e-3 and −4.06e-3. H-c is not refuted.
It does not explain everything: for low_r095 M0 gives −3.7e-4 while the observed two-dip difference is +3.4e-4
(opposite sign), so the remaining few 1e-4 come from something M0 leaves out (not explained).

## 3. Task B: set B

What set B is (paper 1, section 2 and Table "mat"). Paper 1 uses two constant sets for the PZT-4 layer. Set A combines
the Clevite compliances (inverted) with the Liu 2008 shear, piezoelectric and dielectric constants. Set B is the
complete matrix measured at 20 °C by Tang and Cao (2015), with the two dielectric labels corrected as in their
erratum. The CoFe2O4 substrate and the nominal layer permeability are common to both sets, and set B is scaled with
the set-A shear velocity c_L and density, so λ0 is the same. As built here: c11 139.10, c12 75.44, c13 77.61,
c33 126.44, c44 27.84, c66 31.83 GPa; e31 −5.496, e33 15.082, e15 11.328 C/m²; ε11 7.712, ε33 6.623 nF/m;
μ11 = μ33 5.0 µN/A²; ρ 7609.2 kg/m³. These match Table "mat" set B; no constant was changed.

Pair and frequency. The pair is M1 → M2 (b1 → b2), as paper 1 gives for set B (Table "opt"), at Ω = 5.910818
(Ω/Ω0 = 1.084731, the set-B level-C frequency from `wp5_closure/out/ds2_x12.csv`). Four modes are trapped:
b3 5.488175, b2 6.148622, b1 6.599655, b0 7.791413 (k h). The set-A label map gives wrong labels for set B, so the
labels were set by order of wavenumber (b0 the largest); this is recorded in `predict_setB.py`.

Half-conversion width (width scan as in docs/23, `predict_B.py`): one-dip partner power rises from 0.088 to 0.909 for
s/λ0 = 2–12; the first 0.5 crossing is at s/λ0 = 5.137 (one dip: b1 → b2 0.500009, radiated 0.0107). So set B has a
usable half-conversion width.

Prediction (`prediction_setB.txt`, committed at 17650c0 before any set-B two-dip run): M0 period 12.92 λ0, maxima
0.940 at 10.64, 23.56, 36.48, 49.40 λ0, minima 5e-5 at 4.18, 17.10, 30.02, 42.94 λ0.

Sweep (`sweep_setB.py`, 0–50 λ0, step 0.02, extrema refined; `B_setB_compare.txt`, `B_setB_sweep.csv`,
`B_setB_sweep.png`): M3 maxima 0.9348, 0.9532, 0.9385, 0.9325 at 10.452, 23.424, 36.412, 49.415 λ0; minima
2.6e-4, 7.5e-5, 5.0e-5, 1.7e-5 at 4.220, 17.118, 30.049, 42.930 λ0. Largest reflection 1.21e-6.

| criterion (docs/23 section 7) | limit | M0 | M2f | result |
|---|---|---|---|---|
| C1 positions of minima | 0.5 λ0 | 0.042 λ0 | 0.039 λ0 | pass |
| C2 positions of maxima | 1.5 λ0 | 0.186 λ0 | 0.157 λ0 | pass |
| C3 maximum values | 0.06 | 0.013 | 0.010 | pass |
| C4 computed minima | 1e-2 | 2.6e-4 | 2.6e-4 | pass |

Limits: one frequency, SEM scan mesh only, no independent FEM for set B in this task.

## 4. Task C

`docs/25_paper2_outline.md`: one-sentence claim; five supported results (R1–R5) each with its file and number; six
claims that are not supported (true half-space radiation, the upper pair by an independent code on all meshes, other
materials, temperature, convergence order and other frequencies, N > 2 / other shapes / experiment / COMSOL); six
figures with their data files; seven weak points; a literature list with check status. Three new candidates were
found by web search (Shevchenko et al. 2010, already in paper 1; Ivakhnenko et al., Phys. Rep.; Lu et al., arXiv 2024, cascaded-mode
interferometers); their DOIs are marked as not checked at the publisher. Crossref could not be reached from this
machine.

## 5. Claims table

| claim | status | files |
|---|---|---|
| The two-path rule predicts the lower-pair extrema from one-dip data (set A) | supported | `out/array/sweep_compare.txt`, `out/followup/B_compare.txt` |
| The same rule holds for set B | supported at one frequency, SEM only | `out/robustness/prediction_setB.txt`, `B_setB_compare.txt` |
| The upper pair needs the forward multimode rule; two-path fails | supported (SEM) | `out/followup/B_compare.txt` |
| Reflection between the dips is negligible | supported | `out/array/sweep_up.csv`, `out/followup/B_sweep_up.csv`, `out/robustness/B_setB_compare.txt` |
| An independent code reproduces the lower-pair P(g) at extrema | supported (8 of 8, ≤ 4.8e-4) | `out/independent/indep_twodip.txt` |
| An independent code reproduces the lower-pair P(g) at slope points | partly supported (fine mesh ≤ 1.04e-3; coarse low_half 5.44e-3 above 5e-3) | `out/robustness/A_slope.txt` |
| An independent code reproduces the upper-pair P(g) | partly supported (finest mesh only, −2.0e-3 and −7.5e-4; addendum not blind; cause of the mesh dependence not proven) | `out/robustness/A_up_*.txt`, `A_up_k_convergence.txt` |
| The one-dip coarse difference cancels at the maximum (H-c) | partly supported (not refuted; r095 sign not explained) | `out/robustness/A_onedip.txt` |
| Power outside the trapped modes is half-space radiation | not supported | docs/23, docs/24 |
| Results hold for other materials or temperatures | not supported | none |
| COMSOL or experimental confirmation | not supported (not run) | none |

## 6. Still unverified

1. Upper pair by an independent code below the finest mesh, and why the maximum is mesh sensitive.
2. The −2.8e-3 coarse slope difference for low_r095 (phase error inside the dips, not tested).
3. Set B at other frequencies, with an independent code, and with a deeper substrate.
4. Any half-space (unbounded substrate) result; any convergence order.
5. All literature in docs/25 section 6 marked unchecked or not yet searched.
