# Temperature pilot: retune curve r_best(T) at 11 temperatures and a second mode pair

Branch `temp-retune-curve`, made from `temp-freq-retune` at 2b343d3. Not merged. Date 2026-12-17.

Note on numbering: docs/27 and docs/28 are used already (docs/27 twice, on `temp-sweep-pilot` and `paper2-closure`;
docs/28 on `temp-freq-retune`). This report takes 29 on this branch; the number 29 may also be used on another
branch.

All numbers below are dataset-specific local numerical results for the paper-1 structure (inclined-poled PZT-4
layer at 45° on CoFe2O4, parabolic dip H0/h = 0.3, heat off in the solver), copied from the output files named in
each section. They are not experimental results and not global optima: each best point is the best point of a local
window around a start value. No convergence order or error bound is given (the meshes are not self-similar). No
independent FEM was run in this task, so nothing here is independently verified.

## 1. Question and set-up

Previous result (docs/28): with the set-B layer from the full corrected Tang and Cao table, the best frequency
ratio r = Ω/Ω0 for the b1 → b2 partner power is 1.084 (20 °C), 1.114 (70 °C) and 1.150 (120 °C), with
s/λ0 near 9.7–9.8, and the best partner power is 0.9089, 0.8936, 0.8738.

- **Question A:** how does r_best(T) behave at all 11 temperatures (20, 30, …, 120 °C), and does a flat-guide
  quantity track it?
- **Question B:** does the same shift appear for a second mode pair?

Unchanged from docs/27 and docs/28: table `temp_pilot/tang_cao_tableI_full_corrected.csv`, layer built by
`wp5_closure/common6.tang_cao` through `temp_pilot/common_t.py`, solver `wp4/core.solve` with the scan mesh,
labels b0, b1, … counted from the largest wavenumber. **Fixed, no temperature data:** substrate CoFe2O4 (all
constants), layer density 7609.2 kg/m³ and permeability, the dip geometry (H0/h = 0.3), the reference speed c_L and
density ρ0 of set A used for the scaling, Ω0 and λ0. No material constant was changed. `paper/` is not touched.
`common_t.py` and `step3_freq_retune.py` are imported unchanged; the new code is
`code/thermo_inclined/temp_pilot/step4_retune_curve.py`, outputs `temp_pilot/out/step4_*`.

## 2. Method

**Local search (both pairs).** r on multiples of 0.002, s/λ0 on multiples of 0.1. Window ±0.01 in r and ±0.5 in
s/λ0 (11 × 11 points), centred on the start point rounded to these steps. If the best point of the window lies on
its edge, the window is centred again on that point and scanned again (points already solved are read from disk);
at most 8 moves. An r is used only if the flat-guide step gives the same trapped-mode count as at the reference
point of the pair (4 lower, 5 upper) and keeps the incident and partner labels against the window-centre r
(MAC > 0.9 and best match).

**Start values.** A new temperature starts from the best (r, s) of the nearest finished temperature (tie: the
colder one). Lower pair: 30 ← 20, 40 ← 30, 50 ← 40, 60 ← 50, 80 ← 70, 90 ← 80, 100 ← 90, 110 ← 100. The 20, 70 and
120 °C points are those of docs/28 (`out/step3_best.csv`) and were not searched again; they were only re-solved as
a check (section 5).

**Solves.** 1023 SEM solves for the lower pair and 907 for the upper pair (`out/step4_refine.csv`), 11 direct
global solves for the energy balance, and the flat-guide steps. The estimate given before the run was 1100–1800
solves and 25–35 min; the run took 1592 s (4 processes).

## 3. Part A: retune curve, lower pair b1 → b2 (`out/step4_best.csv`, `out/step4_report.txt`)

| T (°C) | start from | window moves | r_best | s/λ0 | partner power | power left in b1 | reflected | power outside the trapped modes | trapped modes |
|---|---|---|---|---|---|---|---|---|---|
| 20 | docs/28 | – | 1.084 | 9.7 | 0.908891 | 0.086291 | 6.9e-8 | 0.002234 | 4 |
| 30 | 20 | 0 | 1.088 | 9.7 | 0.908274 | 0.086898 | 6.8e-8 | 0.002233 | 4 |
| 40 | 30 | 0 | 1.092 | 9.7 | 0.906554 | 0.088606 | 6.9e-8 | 0.002240 | 4 |
| 50 | 40 | 0 | 1.098 | 9.7 | 0.903928 | 0.091224 | 7.5e-8 | 0.002267 | 4 |
| 60 | 50 | 0 | 1.104 | 9.8 | 0.898784 | 0.096300 | 1.3e-7 | 0.002306 | 4 |
| 70 | docs/28 | – | 1.114 | 9.8 | 0.893558 | 0.101508 | 1.5e-7 | 0.002349 | 4 |
| 80 | 70 | 1 | 1.124 | 9.8 | 0.888127 | 0.106930 | 1.5e-7 | 0.002415 | 4 |
| 90 | 80 | 0 | 1.132 | 9.8 | 0.883366 | 0.111685 | 1.2e-7 | 0.002461 | 4 |
| 100 | 90 | 0 | 1.140 | 9.8 | 0.879317 | 0.115729 | 8.6e-8 | 0.002505 | 4 |
| 110 | 100 | 0 | 1.146 | 9.8 | 0.876029 | 0.119013 | 6.1e-8 | 0.002531 | 4 |
| 120 | docs/28 | – | 1.150 | 9.8 | 0.873763 | 0.121276 | 5.0e-8 | 0.002542 | 4 |

- r_best rises at every step of 10 °C (by 0.004–0.010); s/λ0 stays at 9.7 (20–50 °C) or 9.8 (60–120 °C).
- The partner power falls at every step, from 0.9089 to 0.8738.
- No r was excluded by the flat check (4 trapped modes, smallest MAC 0.99981). 80 °C needed one window move (first
  best on the r edge, 1.124); every final best point is inside its last window. No point was skipped.
- The resolution of r_best is the r step 0.002.

## 4. Part A: flat-guide quantities (`out/step4_flatq.csv`, `out/step4_compare.csv`)

All from the flat-guide SAFE step of the same scan mesh at the same temperature; k in units of 1/h.

**(a)** k_b1 h, k_b2 h and the gap at r_best(T). The gap stays between 0.4454 and 0.4518 along the retune curve,
while k_b1 h rises from 6.595 to 6.865. To compare with a frequency ratio, each quantity q was turned into a
frequency: r_q(T) is the r at which q at temperature T equals q at (20 °C, r_best(20)) (0.01 scan, then a root
search).

**(b)** r_x(T): the frequency of the smallest b1–b2 gap in r = 1.0–1.3 (0.01 scan, then a bounded minimisation in
the two neighbouring intervals). The minimum is inside the range at all 11 temperatures (r_x = 1.2084 at 20 °C to
1.2794 at 120 °C; smallest gap 0.381–0.385). It lies well above r_best; it is compared here only as a frequency that
moves with T.

**(c)** Cut-offs: the lowest r at which b2 is trapped (trapped count rises from 2 to 3), and the same for b3 (count
from 3 to 4), by a 0.02 scan from r = 0.6 and bisection to 1e-5 (`out/step4_cutoff_log.csv`). Why: the substrate is
fixed, so a cut-off shift shows how much the layer alone moves one mode. b3 is included because docs/23 links the
power outside the trapped modes of the lower pair to b3 near its cut-off. These cut-offs use the solver's trapped-mode
test (|Im k| and PML-fraction tolerances, substrate truncated at 3 h), so they belong to this discretisation.

Comparison: ρ_best(T) = r_best(T)/r_best(20) against ρ_q(T) = q(T)/q(20). 20 °C gives zero difference by
construction; the mean without 20 °C is also given.

| candidate | max \|diff\| | mean \|diff\| (11 T) | mean \|diff\| (10 T, no 20 °C) |
|---|---|---|---|
| (b) r_x, nearest approach of b1 and b2 | **0.0024** | **0.0012** | 0.0014 |
| (c) b3 cut-off | 0.0044 | 0.0024 | 0.0027 |
| (a) r with the b1–b2 gap kept at its 20 °C value | 0.0066 | 0.0036 | 0.0039 |
| (c) b2 cut-off | 0.0134 | 0.0078 | 0.0086 |
| (a) r with k_b2 h kept | 0.0346 | 0.0160 | 0.0176 |
| (a) r with k_b1 h kept | 0.0390 | 0.0180 | 0.0198 |

ρ_best at 30 … 120 °C: 1.0037, 1.0074, 1.0129, 1.0185, 1.0277, 1.0369, 1.0443, 1.0517, 1.0572, 1.0609;
ρ_x: 1.0022, 1.0057, 1.0105, 1.0188, 1.0276, 1.0361, 1.0435, 1.0499, 1.0551, 1.0587.

On these 11 temperatures and this data set the closest quantity is r_x, with a largest difference of 0.0024 and a
mean of 0.0012. That largest difference is about 1.3 times the resolution of ρ_best (0.0018). This is a numerical
observation only; no law or bound is claimed.

## 5. Checks (`out/step4_checks.txt`)

- The docs/28 best points at 20, 70 and 120 °C, re-solved: difference 0 (all three). The paper-1 set-B point:
  +3.1e-11. The paper-1 upper-pair point (section 6): +4.3e-11.
- Reciprocity defect |T − Tᵀ| at the 11 best points: 3.1e-10 to 5.2e-10.
- Energy balance at the 11 best points, from a direct global solve (fe2d.Dip2D + fe2d.scatter, same scan mesh,
  incident b1; `step3_freq_retune.energy_direct` unchanged): the closure in − out − absorbed is at most 1.3e-14 of the
  incident power. The power outside the trapped modes from the direct solve equals the SEM value to six digits
  (0.002233–0.002542). Of it, 1.62e-4 to 1.67e-4 is absorbed in the PML and the rest leaves through the end planes
  as non-guided flux.
- Partner power, direct solve minus SEM: −7.3e-6 to −7.8e-6 at s/λ0 = 9.7 (20–50 °C) and at most 2.6e-11 at
  s/λ0 = 9.8. The 9.7 difference is the one explained in docs/28 (21 against 22 dip elements in the two meshes).

## 6. Part B: second pair b3 → b4 (paper-1 M3 → M4, set B)

**Operating point used.** `code/thermo_inclined/wp5_closure/out/ds2_x34.csv`, row `x34,TC20,C` (r = 1.0294128559,
s/λ0 = 17.8751516, partner power 0.9538099478). This is paper-1 Table opt, row 5 (M3 → M4, set B: 1.029, 17.9,
0.9538). Ω0 and λ0 are those of set-A case x34, as in that row. Re-solved here: +4.3e-11.

Same local search as Part A; 20 °C starts from this point, 70 °C from 20 °C, 120 °C from 70 °C. No new 2D grid was
needed. Trapped count 5 at every r used, smallest MAC 0.99942.

| T (°C) | window moves | r_best | s/λ0 | partner power | power left in b3 | reflected | power outside the trapped modes | trapped modes | recip. defect |
|---|---|---|---|---|---|---|---|---|---|
| 20 | 0 | 1.030 | 17.8 | 0.953779 | 0.000700 | 3.1e-7 | 0.027140 | 5 | 4.3e-9 |
| 70 | 3 | 1.060 | 18.5 | 0.954057 | 0.000413 | 1.1e-7 | 0.030396 | 5 | 6.8e-9 |
| 120 | 4 | 1.096 | 19.2 | 0.955183 | 0.000177 | 2.6e-7 | 0.031014 | 5 | 3.2e-9 |

- The 20 °C value 0.953779 is the best on the 0.002 × 0.1 lattice. It is 3.1e-5 below the paper-1 point, which was
  found by a continuous search.
- 70 and 120 °C needed 3 and 4 window moves; both final best points are inside their last window. No point was
  skipped. No energy balance by direct solve was run for this pair.

Flat-guide quantities (r in units of the x34 Ω0):

| T (°C) | k_b3 h | k_b4 h | gap | r_x (min gap, 1.0–1.3) | b4 cut-off | b5 cut-off |
|---|---|---|---|---|---|---|
| 20 | 7.7260 | 7.1715 | 0.5545 | 1.2363 | 0.9185 | 1.1344 |
| 70 | 7.9012 | 7.3470 | 0.5543 | 1.2748 | 0.9528 | 1.1733 |
| 120 | 8.1434 | 7.5898 | 0.5535 | 1.3000 (range end, not a minimum inside the range) | 0.9855 | 1.2068 |

Against ρ_best = 1.0291 (70 °C) and 1.0641 (120 °C), the largest differences are 0.0006 for the r with the b3–b4
gap kept at its 20 °C value (ρ = 1.0290, 1.0635), 0.0052 for the b5 cut-off, 0.0088 for the b4 cut-off,
0.040–0.046 for k_b3 or k_b4 kept, and 0.0125 for r_x. The r_x value at 120 °C is not valid: it is at the end of the
range, not a minimum. So for this pair the closest quantity is the gap-matched frequency, not r_x. That is different
from the lower pair, where the gap-matched frequency is third (max difference 0.0066). Only three temperatures are
used here.

**Shift compared with the lower pair, numbers only:**

| T (°C) | r shift from 20 °C, lower pair | r shift from 20 °C, upper pair |
|---|---|---|
| 70 | +2.77 % | +2.91 % |
| 120 | +6.09 % | +6.41 % |

The direction is the same (r_best rises with T), and the size differs by 0.14 and 0.32 percentage points. One
difference between the pairs: the best upper-pair partner power does not fall with T (0.9538, 0.9541, 0.9552),
while the lower pair falls from 0.9089 to 0.8738. Also, the upper-pair best width grows (17.8 to 19.2 λ0) while the
lower-pair width stays at 9.7–9.8 λ0.

## 7. Limits

- Every value is a local numerical result for this data set (one PZT-4 table, the substrate fixed), on the scan
  mesh. None is a global optimum or an experimental value.
- Substrate constants, layer density and permeability, and the dip geometry have no temperature data and stay
  fixed.
- r_best has a resolution of 0.002 in r and 0.1 in s/λ0.
- No independent FEM was run in this task. No convergence order or error bound is claimed.
- The cut-offs depend on the solver's trapped-mode tolerances and the substrate truncation.
- Part B has 3 temperatures and no direct-solve energy balance.
