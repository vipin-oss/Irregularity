# Temperature pilot: frequency re-tuning test (set B layer, one dip)

Branch `temp-freq-retune`, made from `temp-sweep-pilot` at 9c1f5dd. Not merged. Date 2026-12-17.

Note on numbering: docs/27 is used twice already, on branch `temp-sweep-pilot` (`docs/27_temperature_pilot.md`,
the temperature pilot this report continues) and on branch `paper2-closure` (`docs/27_paper2_closure_report.md`).
This report takes the next free number, 28, on this branch.

All numbers below are dataset-specific local numerical results for the paper-1 structure (inclined-poled PZT-4
layer at 45° on CoFe2O4, parabolic dip H0/h = 0.3, heat off in the solver), copied from the output files named in
each section. They are not experimental results and not global optima: every maximum is the best point of the
scanned window (r = 1.00–1.25, s/λ0 = 5–15) for this structure and data set.

## 1. Question and set-up

Previous result (docs/27 on `temp-sweep-pilot`): at the paper-1 operating point of set B (r = Ω/Ω0 = 1.0847,
s/λ0 = 9.707) the b1 → b2 partner power falls from 0.909 (20 °C) to 0.870 (70 °C) and 0.789 (120 °C); the best
width at that fixed r gives 0.883 (70 °C) and 0.828 (120 °C). Question here: can a change of frequency alone, with
the width re-tuned, bring the partner power back towards its 20 °C value at 70 and 120 °C?

Unchanged from docs/27: table `tang_cao_tableI_full_corrected.csv` (same file, sha256 7d4577db…), layer built by
`wp5_closure/common6.tang_cao` through `temp_pilot/common_t.py`, solver `wp4/core.solve` with the scan mesh,
labels b0, b1, … counted from the largest wavenumber. **Fixed, no temperature data:** substrate CoFe2O4 (all
constants), layer density 7609.2 kg/m³ and permeability, the reference speed c_L and density ρ0 of set A used for
the scaling, Ω0 and λ0 (set A, x12; λ0 = 1.078167 h). No material constant was changed; `paper/` is not touched.

Scan (`code/thermo_inclined/temp_pilot/step3_freq_retune.py`): for T = 20 (control), 70 and 120 °C,
r = 1.00–1.25 (step 0.01) × s/λ0 = 5–15 (step 0.5), 26 × 21 = 546 points per temperature, 1638 SEM solves in all.
At every r the flat-guide SAFE step came first (trapped-mode count, k_b1, k_b2, gap, MAC of b1 and b2 against the
previous r); an r would have been skipped if the count was not 4 or the MAC fell below 0.9. Then the global grid
maximum and any second interior local maximum (8-neighbour test) were refined by a local scan, step 0.002 in r and
0.1 in s/λ0, window ±0.01 × ±0.5 (moved if the best point lay on the window edge; this did not happen). Run time
about 25 min on 4 cores; partial results were written to disk as the run went.

## 2. Flat-guide step: no r skipped

| T (°C) | trapped modes over r = 1.00–1.25 | smallest MAC b1, b2 (neighbouring r) | gap (k_b1 − k_b2) h |
|---|---|---|---|
| 20 | 4 at every r | 0.9997, 0.9997 | 0.382–0.556 |
| 70 | 4 at every r | 0.9997, 0.9997 | 0.383–0.585 |
| 120 | 4 at every r | 0.9998, 0.9998 | 0.388–0.616 |

Skipped r values: none at any temperature. The refinement r values passed the same checks (count 4, MAC > 0.9
against the grid r at the window centre). Source: `out/step3_flat.csv`, `out/step3_refine_flat.csv`.

## 3. Best points

| T (°C) | point | r | s/λ0 | partner power T_b1→b2 | left in b1 | reflected | power outside the trapped modes | trapped modes |
|---|---|---|---|---|---|---|---|---|
| 20 | paper-1 point (control) | 1.0847 | 9.7072 | 0.908915 | 0.086266 | 6.8e-8 | 0.002239 | 4 |
| 20 | grid maximum | 1.0900 | 9.5 | 0.908501 | 0.086781 | 8.6e-8 | 0.002289 | 4 |
| 20 | refined maximum | 1.0840 | 9.7 | 0.908891 | 0.086291 | 6.9e-8 | 0.002234 | 4 |
| 70 | grid maximum | 1.1100 | 10.0 | 0.893101 | 0.101849 | 1.1e-7 | 0.002351 | 4 |
| 70 | refined maximum | 1.1140 | 9.8 | 0.893558 | 0.101508 | 1.5e-7 | 0.002349 | 4 |
| 120 | grid maximum | 1.1500 | 10.0 | 0.873018 | 0.121852 | 5.9e-8 | 0.002593 | 4 |
| 120 | refined maximum | 1.1500 | 9.8 | 0.873763 | 0.121276 | 5.0e-8 | 0.002542 | 4 |

Second best local maximum: none. On each grid there is one interior local maximum. The only other grid points not
below their neighbours are the corner r = 1.25, s/λ0 = 15 at 20 °C (0.083) and 70 °C (0.009); they lie on the edge
of the scanned window and were not refined. Source: `out/step3_report.txt`, `out/step3_best.csv`,
`out/step3_grid.csv`, `out/step3_refine.csv`.

**Control (item 5).** The solve at the paper-1 point gives 0.9089145782; the stored paper-1 value is 0.9089145782
(difference −6.7e-13). The refined 20 °C maximum of this scan, 0.908891 at (1.084, 9.7), is 2.3e-5 below the
paper-1 point, which lies between the points of the refinement lattice; the 20 °C grid maximum is 0.908501 at
(1.09, 9.5).

## 4. Effect of re-tuning the frequency

Reference for the 20 °C best: the refined 20 °C maximum, 0.908891 at r = 1.084 (the paper-1 point, 0.908915, gives
the same outcome to the shown digits).

| T (°C) | best r | shift of best r vs 20 °C | best s/λ0 | best partner power | difference to 20 °C best | ratio | fixed-r best (docs/27) | outcome |
|---|---|---|---|---|---|---|---|---|
| 70 | 1.114 | +0.030 | 9.8 | 0.893558 | −0.0153 | 0.983 | 0.883375 | (b) partly recovered |
| 120 | 1.150 | +0.066 | 9.8 | 0.873763 | −0.0351 | 0.961 | 0.827551 | (b) partly recovered |

Outcome rule used: (a) best partner power within 0.01 of the 20 °C best; (b) not (a), but higher than the best
width at the fixed paper-1 r (docs/27, step 2 (c)) by more than 0.001; (c) otherwise.

So, in plain numbers: raising the frequency (by 0.030 Ω0 at 70 °C and 0.066 Ω0 at 120 °C) and keeping the width
near 9.8 λ0 raises the partner power from 0.883 to 0.894 at 70 °C and from 0.828 to 0.874 at 120 °C. It stays
0.015 (70 °C) and 0.035 (120 °C) below the 20 °C best. Within the scanned window no point at 70 or 120 °C reaches
0.90.

## 5. Checks at the best points (item 8)

Reciprocity defect |T − Tᵀ| (`wp4/core.solve`, scan mesh): 4.4e-10 (20 °C paper-1 point), 4.6e-10, 4.9e-10,
3.1e-10 at the 20, 70 and 120 °C refined maxima; largest over all 2001 solves of the grid and the refinement 2.9e-6.

Energy balance: the same dip was solved again as one global system (WP3 `fe2d.Dip2D` and `fe2d.scatter`, same scan
mesh and layer, incident b1), and the power outside the trapped modes was computed directly from the field, as in
`wp4/radiation.py`: power absorbed in the PML plus non-guided flux through the two end planes.

| T (°C) | point | partner, core.solve | partner, global solve | outside, 1 − guided | PML absorbed | non-guided end flux | direct sum | in − out − absorbed |
|---|---|---|---|---|---|---|---|---|
| 20 | paper-1 point | 0.90891458 | 0.90890733 | 0.002239 | 0.000163 | 0.002076 | 0.002239 | 4.1e-15 |
| 20 | refined max | 0.90889135 | 0.90888374 | 0.002234 | 0.000163 | 0.002071 | 0.002234 | 3.1e-15 |
| 70 | refined max | 0.89355789 | 0.89355789 | 0.002349 | 0.000163 | 0.002186 | 0.002349 | −1.8e-15 |
| 120 | refined max | 0.87376310 | 0.87376310 | 0.002542 | 0.000167 | 0.002375 | 0.002542 | 7.1e-15 |

The direct sum equals 1 − guided to the digits shown and the flux balance closes to 1e-14. The 7e-6 difference in
the partner power at the two 20 °C points is a mesh difference, not a solver difference: there the global solve
puts 21 elements across the dip and `core.solve` 22 (it meshes each half separately); at s/λ0 = 9.8 both use 22
and agree to 8 digits. This is a check of the bookkeeping within one discretisation, not an independent check.
Source: `out/step3_checks.txt`.

## 6. Independent FEM (item 7): run, because the 120 °C best is 0.874 ≥ 0.85

`code/thermo_inclined/temp_pilot/step3_indep.py` runs the paper-1 scikit-fem solver `wp4/indep.py` (not edited)
at the 120 °C best point and at the 20 °C reference point (the paper-1 point). `indep.py` types in its own set-A
layer; for this check its layer entry is replaced in memory by the set-B layer at T, built from the same table
file with `indep.py`'s own functions (same conventions as `common6.tang_cao`: c66 = (c11 − c12)/2, ε times ε0,
density 7609.2, permeability as set A). Substrate and scaling of `indep.py` unchanged. Meshes: those of
`paper2/indep_twodip.py` (docs/24), coarse hx 0.17 h and fine hx 0.12 h.

| point | mesh | SEM | independent FEM | difference | port k relative difference |
|---|---|---|---|---|---|
| 20 °C, r 1.0847, s/λ0 9.7072 | coarse | 0.908915 | 0.910068 | +1.15e-3 | 6.0e-4 |
| 20 °C, r 1.0847, s/λ0 9.7072 | fine | 0.908915 | 0.909462 | +5.47e-4 | 6.8e-5 |
| 120 °C, r 1.150, s/λ0 9.8 | coarse | 0.873763 | 0.875376 | +1.61e-3 | 6.9e-4 |
| 120 °C, r 1.150, s/λ0 9.8 | fine | 0.873763 | 0.874027 | +2.64e-4 | 7.9e-5 |

On the fine mesh the two codes agree within 6e-4 at both points; the difference falls from coarse to fine (no
convergence order is claimed from two meshes). The partner-power drop from the 20 °C reference to the 120 °C best
point is 0.0352 in the SEM and 0.0354 (fine) in the independent FEM. Peak memory of the run 2.5 GB. Source:
`out/step3_indep.txt`, `out/step3_indep.csv`.

## 7. What is and is not established

* Established (within this structure, data set and scanned window): at 70 and 120 °C the best partner power over
  r = 1.00–1.25 and s/λ0 = 5–15 is 0.8936 and 0.8738, at r = 1.114 and 1.150, s/λ0 = 9.8. This is higher than the
  best width at the fixed paper-1 frequency (0.8834, 0.8276) and lower than the 20 °C best (0.9089): outcome (b),
  partly recovered, at both temperatures. The best r moves up with temperature; the best width stays near 9.8 λ0.
  At both points the independent FEM agrees with the SEM within 6e-4 (fine mesh).
* Not established: anything outside the scanned window, any rule linking the shift of r to the temperature, the
  effect of temperature on the substrate, layer density, permeability or geometry (no data), thermal stress, and
  other operating points or meshes beyond those named.

## 8. Files

`code/thermo_inclined/temp_pilot/` (new files only): `step3_freq_retune.py`, `step3_indep.py`; outputs in `out/`:
`step3_flat.csv`, `step3_grid.csv`, `step3_refine.csv`, `step3_refine_flat.csv`, `step3_refine_log.json`,
`step3_checks.txt`, `step3_report.txt`, `step3_best.csv`, `step3_indep.txt`, `step3_indep.csv`. Run from that
folder: `python3 step3_freq_retune.py` (stages flat, grid, refine, checks, report; a stage that finds its rows on
disk does not redo them), then `python3 step3_indep.py 1.15 9.8`. Python 3.13, numpy 2.5.3, scipy 1.18.1,
pandas 3.0.5, scikit-fem 12.0.2 (the pinned versions of `wp4/requirements.txt`). No earlier file was overwritten
or deleted; no PDF is committed.
