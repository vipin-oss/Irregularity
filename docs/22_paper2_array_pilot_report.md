# Paper 2 array pilot: cascade checks and two identical dips (N = 2)

Branch `paper2-array-pilot`, created from `paper2-validation` (tip 9854df2). Date: 16 December 2026.
Nothing was merged. No existing file in `wp3`, `wp4`, `paper/manuscript` or any earlier result was edited; all new code
and output is under `code/thermo_inclined/paper2/`. Material set A (PZT-4 layer, CoFe2O4 half-space, inclined poling
45°), constants unchanged, parabolic dip d(x1) = H0(1 − 4x1²/s²) with H0/h = 0.3, notation as in AMM 2026.

All numbers below are dataset-specific (set A) local numerical results of one discretisation. They are not global optima
and not experimental. The two-path and trapped-mode models are approximate and have no rigorous error bound. The
meshes are not self-similar, so no convergence order or error bound is claimed. A residual that is close to the
radiated fraction is not a causal attribution.

## 0. Answer in short

* **Step 1 (free plate, shplate.py).** The full-trace cascade of two single-edge S-matrices reproduces the direct
  trapezoid solve to 1e-6 or better at every gap and frequency tested. The trapped-mode-only cascade needs a flat gap
  of 0.2–1.3 h (κ1 g ≈ 2.4–5.2) for 1e-3 accuracy. Power balance holds to 1e-14 in all three methods, so power
  balance cannot detect the truncation error.
* **Step 2 (paper-1 structure, wp4/core.py block unchanged).** Direct full-domain SEM, nodal Schur cascade and modal
  full-trace cascade agree to 5e-11 (Schur) and 5e-4 or better (modal) for all nine runs, after one mesh fault in my
  direct solver was removed (section 3.3). The trapped-mode cascade is off by 4e-3 to 5e-2 in amplitude and power.
* **Step 3 (prediction first).** For the lower pair the two-path prediction, written and pushed before the sweep,
  places the partner-power minima within 0.03–0.15 λ0 and the maxima within 0.13–0.49 λ0 of the full-trace sweep
  over 0–50 λ0. With a half-converting dip (added case, one dip 0.50) two dips give 0.94–0.96 at the predicted
  enhancement gaps and 1e-5 at the predicted suppression gaps. For the upper pair (M3 → M4) the two-path prediction
  fails: the computed curve has a 7–8 λ0 structure caused by the third trapped mode b2, which the two-path formula
  leaves out. Reflection never matters (|r|² ≤ 2e-6), so this is inter-dip interference, not a Fabry–Perot effect.
* **Step 4.** Conditional go: a useful suppression or enhancement gap can be predicted from one-dip data, the power
  destination can be explained for trapped modes, and the place where the reduced model breaks down can be named.
  What is not yet explained is the gap dependence of the power that leaves the trapped modes (section 5.3).

## 1. Reference planes, ports and phases

### 1.1 Free plate (step 1)

* Scalar SH in a free plate of thickness h, solved by `shplate.py` (GLL spectral elements, modal ports, unchanged).
* Thick sections on both sides, thin section of thickness h − d in the middle, linear tapers at 45° (taper length
  equal to the depth d). The trapezoid has a total length 2ℓ + g, where ℓ = d is the taper length and g is the length
  of the flat thin section.
* **Outer ports** (both methods): thick plate at x1 = a − 1.5 h and b + 1.5 h, where a and b are the outer kinks.
* **Junction planes** of the cascade: at the two inner kinks, where the taper meets the flat thin section. Each edge
  block is a `shplate.Plate` of kind 'edge' with a 1.5 h thick margin on its outer side and no margin on the thin side.
  The flat thin section between the planes is represented exactly by diag(e^{ik_j g}) for every thin-plate mode
  (propagating and evanescent).
* **Mode basis and phase**: eigenvectors of the real symmetric cross-section problem, propagating modes first. The
  sign of each mode is fixed so that its displacement at the top surface is positive; backward modes use the same
  profile. Amplitudes are flux-normalised: t_mn·(|P_n|/|P_m|)^{1/2}. All phases are referred to the plane at which the
  amplitude is read.
* S-matrix convention: S = [[S_LL, S_LR], [S_RL, S_RR]], S_XY = outgoing at X per incoming at Y. Composition is the
  Redheffer star product (`smat.star`), with no growing exponentials.

### 1.2 Paper-1 structure (step 2 onwards)

* PZT-4 layer on CoFe2O4 half-space with substrate depth Ls = 3 h and PML Lp = 2 h, scan mesh `core.SCAN`
  (p = 5, epu = 2) of paper 1. Modal Dirichlet-to-Neumann ports (`wp3/fe2d`).
* **One-dip block**: nodal Schur matrix built exactly as in `wp4/core.solve` (half chain on [−s/2, 0] with
  `core.column_schur`, then `core.mirror`). The ports sit **at the dip edges** x1 = ±s/2, with no flat margin. With the
  phase factor exp(−i(k_m + k_n)·s/2) applied, the block reproduces `core.solve` to 3.1e-5; the difference is the
  x1-discretisation of the 1 h margin that `core.solve` adds.
* **Two dips**: dip 1 on [0, s], flat gap [s, s + g], dip 2 on [s + g, 2s + g]. The edge-to-edge gap is g and the
  centre spacing is L = s + g. **Outer ports** are the outer dip edges x1 = 0 and x1 = 2s + g. The incident mode is
  given unit flux at x1 = 0; the transmitted amplitudes are read at x1 = 2s + g. A flat guide of the same total length
  would add exp(i k_n (2s + g)) to mode n; this factor is not removed.
* λ0 = h/kt_ref, the paper-1 reference wavelength of each pair (lower pair λ0 = 1.0782 h, upper pair λ0 = 0.8830 h).
* Mode labels: in the code the trapped modes are sorted by Re k and named b0, b1, … in the order of paper 1, so the
  paper's M1 → M2 conversion is b1 → b2 and M3 → M4 is b3 → b4.
* Radiation: "rad" = 1 − Σ T − Σ R over trapped modes for the given incident mode. It contains everything that leaves
  the trapped modes (substrate continuum and PML-discretised modes).

### 1.3 Operating points

| case | Ω | s/λ0 | s/h | incident → partner | one dip T_mn | one dip rad | note |
|---|---|---|---|---|---|---|---|
| low | 4.956508 (r = 0.9096 of x12) | 9.915 | 10.690 | b1 → b2 (M1 → M2) | 0.987555 | 0.008161 | WP5 local optimum, paper 1 |
| low_half | 4.956508 | 5.0 | 5.391 | b1 → b2 | 0.500625 | 0.014390 | **added case**, see below |
| up | 7.592830 (x34, r = 1) | 6.75 | 5.960 | b3 → b4 (M3 → M4) | 0.817422 | 0.048633 | paper 1 Fig. 13 value |

The added case low_half was not in the brief. With a near-complete converter (0.988) the second dip almost always
converts the light back, so the two-dip partner power stays below 0.015 for every gap; an enhancement cannot be seen
there. A dip with about half conversion at the same frequency is the natural test of enhancement and suppression. Its
width s/λ0 = 5.0 was chosen from a one-dip width scan at r = 0.9096 (T12 = 0.5006) before any two-dip run. The
58.6 λ0 dip was not used.

## 2. Step 1: plate cascade consistency (`plate_cascade.py`)

Mesh p = 8, hx = 0.4 h, ny = 3, corner refinement (3, 0.3). Depths 25 % and 75 % of h, f = 270, 367 and 450 kHz
(Ω = 4.3625, 5.9297, 7.2708 for the 3.2 mm plate of docs/21). g from 0 to 20 h (23 values) and a fine grid of 0.005 h
on [0, 4 h] for the thresholds. Output: `paper2/out/plate_cascade.txt` and `.csv`.

### 2.1 Full-trace cascade against the direct trapezoid solve

Largest absolute difference of complex t and r over all g and all propagating mode pairs:

| depth | 270 kHz | 367 kHz | 450 kHz |
|---|---|---|---|
| 25 % | 8.9e-7 (g = 0), ≤ 3.1e-7 for g > 0 | 9.2e-7 (g = 0), ≤ 3.8e-7 | 1.1e-6 (g = 0), ≤ 4e-7 |
| 75 % | 4e-13 (g = 0), ≤ 5e-7 | 4e-13 (g = 0), ≤ 5e-7 | 4e-13 (g = 0), ≤ 5e-7 |

For g > 0 the floor of about 1e-7 to 5e-7 comes from the x1-discretisation of the flat section in the direct mesh
(the cascade uses the exact exponential). At g = 0 the 25 % case shows about 9e-7 while the 75 % case shows 4e-13 on
the same meshes; this has not been explained (open question 1).

Power balance |1 − ΣT − ΣR| is below 1e-14 in the direct solve, the full cascade and the trapped-mode cascade.

### 2.2 Trapped-mode-only cascade

At g = 0 the trapped-only cascade differs from the direct solve by 1.3e-2 (75 %, 270 kHz) up to 1.7e-1 (25 %, 450 kHz,
where the first evanescent thin-plate mode decays slowest, κ1 h = 4.16). The error then falls roughly like e^{−κ1 g}.
Smallest g beyond which the trapped-only cascade stays within the tolerance of the full cascade (max |Δt|, |Δr|):

| depth, f | κ1 h | 1e-2 | 1e-3 | 1e-4 | 1e-5 |
|---|---|---|---|---|---|
| 25 %, 270 kHz | 7.15 | 0.070 h | 0.355 h (0.246 λ0) | 0.655 h | 0.940 h |
| 25 %, 367 kHz | 5.92 | 0.290 h | 0.605 h (0.571 λ0) | 1.080 h | 1.405 h |
| 25 %, 450 kHz | 4.16 | 0.695 h | 1.255 h (1.452 λ0) | 1.805 h | 2.360 h |
| 75 %, 270 kHz | 11.79 | 0.015 h | 0.205 h (0.142 λ0) | 0.420 h | 0.595 h |
| 75 %, 367 kHz | 11.08 | 0.075 h | 0.290 h (0.274 λ0) | 0.485 h | 0.710 h |
| 75 %, 450 kHz | 10.25 | 0.140 h | 0.340 h (0.393 λ0) | 0.590 h | 0.785 h |

Expressed as κ1 g the 1e-3 threshold lies between 2.4 and 5.2 and the 1e-4 threshold between 4.7 and 7.5. A
trapped-only cascade is therefore safe at the 1e-3 level only for g ≳ 5/κ1. Because the truncated S-matrix stays
unitary (power balance 1e-14), the error cannot be seen from power conservation.

## 3. Step 2: N = 2 in the paper-1 structure (`array2.py`, `array_compare.py`)

### 3.1 Single-dip checks

* `core.solve` at the low point gives T12 = 0.987556 and rad 0.00816 (paper 1 value 0.987556).
* `core.solve` at the upper point gives T34 = 0.817422, T to b2 0.1097, rad 0.0486 (paper 1 Fig. 13: 0.82).
* The dip block with ports at the dip edges agrees with `core.solve` within 3.1e-5 after the phase shift (section 1.2).

### 3.2 Three-way comparison

(i) direct: one global sparse system of dip 1, gap and dip 2, every element column assembled separately (no mirror,
no Schur), SuperLU with COLAMD ordering. (ii) Schur: `fe2d.cascade` of the nodal Schur blocks [dip, flat(g), dip], the
same elements as (i). (ii') modal full trace: Redheffer product of the one-dip modal S-matrix with diag(e^{ik g}) for
all 225 flat-guide modes (trapped, evanescent and PML-discretised). (iii) trapped: (ii') with only the trapped modes
kept at the two junction planes (forward and backward).

Absolute differences against (i), incident mode only, max over outgoing trapped modes. Output:
`out/array/compare3.txt` and `.json`.

| case | g/λ0 | DOF (i) | Schur − direct, abs. diff. in t | modal − direct, abs. diff. in t | trapped − direct, abs. diff. in t | trapped − direct, abs. diff. in T | trapped − direct, abs. diff. in rad |
|---|---|---|---|---|---|---|---|
| low | 0.1 | 50850 | 1.4e-12 | 6.5e-10 | 6.9e-03 | 1.1e-02 | 1.1e-02 |
| low | 1 | 53100 | 4.7e-12 | 1.6e-07 | 7.3e-03 | 6.0e-03 | 5.2e-03 |
| low | 10 | 74475 | 7.9e-12 | 9.6e-06 | 5.6e-03 | 1.1e-02 | 1.1e-02 |
| up | 0.1 | 28350 | 2.7e-12 | 2.8e-10 | 3.0e-02 | 1.5e-02 | 1.0e-02 |
| up | 1 | 29475 | 3.1e-12 | 3.7e-05 | 2.8e-02 | 4.6e-02 | 4.2e-02 |
| up | 10 | 47475 | 5.4e-11 | 5.1e-04 | 4.5e-03 | 1.6e-03 | 1.4e-03 |
| low_half | 0.1 | 28350 | 1.4e-12 | 1.3e-09 | 1.1e-02 | 1.8e-02 | 2.2e-02 |
| low_half | 1 | 30600 | 4.2e-12 | 3.5e-07 | 8.1e-03 | 1.1e-02 | 1.8e-02 |
| low_half | 10 | 51975 | 6.1e-12 | 1.1e-05 | 9.3e-03 | 1.0e-02 | 7.1e-04 |

Every direct solve has an LU relative residual below 1e-13. The Schur cascade uses the same elements and agrees to
5e-11. The modal cascade uses the exact exponential across the gap instead of elements, and its difference grows with
g (up to 5e-4 for the upper pair at 10 λ0, a gap of 8.8 h); this is the x1-discretisation of the gap in the direct
mesh. Reflection is between 1e-9 and 3e-6 in every run. The trapped-mode cascade misses about 1e-2 of power for the
lower pair at every gap (it reports radiation 0.016 where the full solution gives 0.005 for low at 0.1 λ0), and the
error does not decrease from 1 λ0 to 10 λ0, which is unlike the free plate of step 1 (section 5.3). For the upper
pair it falls from 3e-2 to 4.5e-3 between 1 and 10 λ0.

Selected values, low at g = 0.1 λ0, power fractions per outgoing trapped mode [b2, b1, b0]: direct T = [0.002085,
0.987449, 0.005198], rad 0.005268, which is less than the single-dip 0.00816; trapped cascade T = [0.002595,
0.976232, 0.005149], rad 0.016023. Low at 1 λ0: direct T = [0.003857, 0.983967, 0.001575], rad 0.010600.

### 3.3 A fault found and removed in the direct solver

In the first run, up at g = 10 λ0 differed from Schur and modal by 0.1 in t and showed R = 0.024. The LU relative
residual of that solve was 1.7 (other runs: 1e-13). The cause was in my own assembly, not in paper-1 code: the element
faces of the gap and of dip 2 were joined with `np.unique`, which kept two faces 1.8e-15 h apart and so created a
sliver element with entries up to 1.5e17. Faces closer than 1e-9 h are now merged, the residual and the smallest
element width are printed for every direct solve, and all nine runs were repeated. No other run had a sliver element.

## 4. Step 3: prediction first, then the sweep

### 4.1 The prediction (`predict2.py`, `out/array/prediction.txt`)

Written at 2026-12-16 15:32:43 UTC from one-dip data only and committed and pushed (b61b0fe) before `sweep2.py` was
written or run. Two-path model with D the flux-normalised one-dip transmission matrix (phases at the dip edges) and
P = diag(e^{ik_j g}):

A_nm(g) = (D P D)_nm = D_nm [D_mm e^{ik_m g} + D_nn e^{ik_n g}],
|A_nm|² = |D_nm|² (|D_mm|² + |D_nn|² + 2|D_mm||D_nn| cos φ), φ = arg D_nn − arg D_mm + (k_n − k_m) g.

Maxima at φ = 2πq, minima at φ = π + 2πq, period 2π/|k_n − k_m|, extreme values |D_nm|²(|D_mm| ± |D_nn|)².
Deep cancellation needs |D_mm| = |D_nn|.

| case | abs(D_mm) | abs(D_nn) | period | predicted max | predicted min | maxima g/λ0 | minima g/λ0 |
|---|---|---|---|---|---|---|---|
| low | 0.05426 | 0.06207 | 15.4147 λ0 | 0.013363 | 6.0e-5 | 5.5799, 20.9946, 36.4092 | 13.2873, 28.7019, 44.1166 |
| low_half | 0.69276 | 0.68430 | 15.4147 λ0 | 0.949334 | 3.6e-5 | 14.0338, 29.4484, 44.8631 | 6.3264, 21.7411, 37.1557 |
| up | 0.09938 | 0.18498 | 41.1617 λ0 | 0.066097 | 0.005991 | 17.7890, 58.9507 | 38.3698, 79.5316 |

For the upper pair the prediction file already said that only a shallow modulation (depth ratio 0.09) was expected and
that the case is multimode (one dip sends 0.11 into b2).

### 4.2 The sweep (`sweep2.py`, `out/array/sweep_compare.txt`, `sweep_<case>.csv`, `sweep.png`)

Full-trace modal cascade (M3), g from 0 to 50 λ0 (low cases) and 0 to 100 λ0 (up) in steps of 0.02 λ0, extrema refined
by a bounded scalar search. The same run evaluates the reduced models, all built from the same one-dip S-matrix:

* M0: two-path, forward only, modes m and n only (the prediction).
* M1: M0 plus reflection: modes m and n forward and backward at the junction (Redheffer product).
* M2f: forward only, all trapped modes, (D P D) over all trapped modes.
* M2: all trapped modes forward and backward at the junction (= trapped cascade (iii)).
* M3: all 225 junction modes (= full trace (ii'); checked against (i) in section 3).

**Lower pair, near-complete converter (low).** Computed against predicted:

| extremum | computed g/λ0 | predicted g/λ0 | Δg/λ0 | computed P | predicted P |
|---|---|---|---|---|---|
| max 1 | 5.3977 | 5.5799 | −0.182 | 0.014370 | 0.013363 |
| max 2 | 20.5075 | 20.9946 | −0.487 | 0.012408 | 0.013363 |
| max 3 | 36.7634 | 36.4092 | +0.354 | 0.014507 | 0.013363 |
| min 1 | 13.4239 | 13.2873 | +0.137 | 0.000128 | 0.000060 |
| min 2 | 28.5621 | 28.7019 | −0.140 | 0.000061 | 0.000060 |
| min 3 | 44.2831 | 44.1166 | +0.167 | 0.000037 | 0.000060 |

**Lower pair, half converter (low_half, added case).**

| extremum | computed g/λ0 | predicted g/λ0 | Δg/λ0 | computed P | predicted P |
|---|---|---|---|---|---|
| max 1 | 14.3274 | 14.0338 | +0.294 | 0.939558 | 0.949334 |
| max 2 | 29.2660 | 29.4484 | −0.182 | 0.963897 | 0.949334 |
| max 3 | 44.9984 | 44.8631 | +0.135 | 0.942204 | 0.949334 |
| min 1 | 6.3766 | 6.3264 | +0.050 | 0.000015 | 0.000036 |
| min 2 | 21.6971 | 21.7411 | −0.044 | 0.000008 | 0.000036 |
| min 3 | 37.1875 | 37.1557 | +0.032 | 0.000175 | 0.000036 |

Two dips that each convert half the incident power convert 0.94–0.96 when the gap is chosen at a predicted maximum,
and 1e-5 to 2e-4 at a predicted minimum. The maximum value is not predicted better than ±0.015 and varies from one
period to the next, which the two-path model cannot do (section 5.3).

**Upper pair (up).** The two-path prediction fails. The computed partner power runs from 2e-6 to 0.134 with 13 maxima
in 0–100 λ0 (spacing about 7–8 λ0), against two predicted maxima of 0.066. One predicted minimum (38.3698 λ0) falls
0.007 λ0 from a computed minimum (P = 7e-5), but the agreement of a single extremum in a curve with 14 minima is not
evidence for the model. The forward multimode model M2f, which uses the same one-dip data but keeps all five trapped
modes, follows M3 within 1.3e-3 in amplitude for g > 20 λ0 (table below). M2f was evaluated after the sweep, so it is
not a prediction in the sense of step 3.

### 4.3 Adding the channels one at a time

Largest absolute difference of the partner amplitude t_mn against M3 (first number) and of the partner power
(second number) in windows of g/λ0:

| case | model | 0–0.5 | 0.5–1 | 1–2 | 2–5 | 5–10 | 10–20 | 20–end |
|---|---|---|---|---|---|---|---|---|
| low | M0 = M1 | 6.7e-3 / 7.5e-4 | 7.1e-3 / 9.1e-4 | 7.1e-3 / 9.2e-4 | 7.4e-3 / 1.1e-3 | 6.9e-3 / 1.1e-3 | 6.0e-3 / 8.6e-4 | 5.7e-3 / 1.3e-3 |
| low | M2f = M2 | 5.8e-3 / 6.4e-4 | 5.9e-3 / 7.4e-4 | 6.1e-3 / 7.5e-4 | 6.2e-3 / 1.4e-3 | 5.9e-3 / 1.3e-3 | 4.8e-3 / 8.4e-4 | 4.5e-3 / 1.0e-3 |
| low_half | M0 = M1 | 1.6e-2 / 2.7e-2 | 1.2e-2 / 2.1e-2 | 6.3e-3 / 9.4e-3 | 1.1e-2 / 6.6e-3 | 1.6e-2 / 7.6e-3 | 1.4e-2 / 2.3e-2 | 1.3e-2 / 2.0e-2 |
| low_half | M2f = M2 | 1.1e-2 / 1.8e-2 | 8.6e-3 / 1.5e-2 | 6.9e-3 / 1.1e-2 | 9.7e-3 / 5.8e-3 | 1.1e-2 / 1.1e-2 | 9.3e-3 / 1.3e-2 | 7.6e-3 / 1.2e-2 |
| up | M0 = M1 | 9.5e-2 / 9.1e-3 | 1.1e-1 / 1.1e-2 | 1.1e-1 / 1.1e-2 | 1.2e-1 / 5.2e-2 | 1.2e-1 / 5.2e-2 | 1.1e-1 / 6.8e-2 | 1.1e-1 / 7.0e-2 |
| up | M2f = M2 | 3.0e-2 / 4.3e-3 | 2.9e-2 / 2.2e-3 | 2.7e-2 / 2.2e-3 | 2.3e-2 / 4.9e-3 | 8.3e-3 / 4.5e-3 | 2.4e-3 / 1.2e-3 | 1.3e-3 / 8.2e-4 |

What each step adds:

1. **Reflection (M0 → M1, M2f → M2)** changes nothing at the printed precision in any case; the two-dip reflection is
   between 1e-9 and 2e-6. A backward round trip between the dips does not matter here, so the effect is called
   **inter-dip interference**. "Fabry–Perot" is not used.
2. **Further trapped modes (M1 → M2)** matter little for the lower pair (b0 takes at most 0.007) and are the
   dominant correction for the upper pair, where b2 takes 0.11 from one dip. With them the upper-pair error drops from
   0.11 to 1e-3 at large g.
3. **Non-trapped junction modes (M2 → M3)**: near the dips (g ≲ 5 λ0) the evanescent near field matters, as in the free
   plate. For the lower pair the M2 error does **not** decay with g; it stays at 5e-3 to 1e-2 in amplitude out to
   50 λ0 (section 5.3).

`junction_modes.py` (`out/array/junction_modes.txt`) adds non-trapped modes to the trapped set in order of increasing
decay. For low_half the slowest one, k h = 4.321 + 0.0028i (decay length 333 λ0), alone reduces the error at
g = 30 λ0 from 6.3e-3 to 6.0e-4; 8 modes give 5e-6 and 16 modes 2e-14. At g = 0.1 λ0, 32–64 modes are needed for
5e-5. For the upper pair 8 modes give 1e-7 at 60 λ0 and 64 modes give 2e-5 at 0.1 λ0.

### 4.4 Substrate and PML check (`pmlcheck.py`, `out/array/pmlcheck.txt`)

Because the M2 → M3 difference is carried by non-trapped modes, the low_half sweep (0–20 λ0, step 0.05) was repeated
with a deeper substrate and PML (Ls = 6 h, Lp = 4 h, same element size; and the same with PML strength β = 6). The
scan mesh was replaced in memory only; `wp4/core.py` was not edited.

| quantity | change scan → deep (max over 0–20 λ0) | change scan → deep, β = 6 |
|---|---|---|
| partner power, full trace (M3) | 3.7e-6 | 3.7e-6 |
| power not in b0, b1, b2 (1 − T − R over these three) | 4.4e-6 | 4.4e-6 |
| partner power, trapped cascade (M2) | 1.3e-2 | 1.2e-2 |
| "rad" as defined in 1.2 | 4.0e-2 | 3.7e-2 |

In the deep model the slow mode k h ≈ 4.32 becomes a trapped mode (4.3218 + 0.0001i, labelled b3 there), so the
split between "trapped" and "radiated" depends on the substrate truncation, while the full-trace results do not. The
partner power and the total power leaving the three paper-1 modes are therefore properties of the structure at the
1e-5 level in this check; the reduced-model error and the label "radiation" are not. This is one deeper substrate and
one PML change, not a convergence study.

## 5. Where the power goes

### 5.1 Suppression point, lower pair (low_half, first computed minimum g = 6.3766 λ0)

| | b2 (partner) | b1 (incident) | b0 | reflection | rest (1 − T − R) |
|---|---|---|---|---|---|
| M3 full trace | 0.000015 | 0.978682 | 0.006970 | 2e-8 | 0.014333 |
| M2 trapped cascade | 0.000185 | 0.964536 | 0.006834 | 2e-8 | 0.028445 |
| M0 two-path | 0.000135 | 0.961332 | – | – | – |
| one dip | 0.500625 | 0.479916 | 0.005068 | 5e-8 | 0.014390 |

At the suppression gap the converted half is converted back by the second dip: 0.979 of the power leaves in the
incident mode b1. The power that leaves the trapped modes (0.0143) is the same as for **one** dip and half of what two
independent dips would lose (0.0286). The trapped cascade and the two-path model put about 0.014 too little into b1;
the full trace puts it back. I do not attribute the missing 0.014 to a mechanism (see 5.3).

### 5.2 Other points

* low_half, first maximum (g = 14.3274 λ0): b2 0.939558, b1 0.001520, b0 0.008854, rest 0.050068 (M2: 0.947721,
  rest 0.041579). Here the loss is larger than for two independent dips.
* low, first minimum (13.4239 λ0): b1 0.972690, b2 0.000128, b0 0.005292, rest 0.021889; first maximum (5.3977 λ0):
  b2 0.014370, b1 0.963268, rest 0.021781.
* up, first minimum (0.8649 λ0): b4 0.000013, b3 0.815476, b2 0.043617, b1 0.010598, rest 0.130220. Most of the
  converted power returns to b3; 0.044 stays in b2 and the loss is 0.13, larger than for two independent dips
  (0.095). The two-path model gives b3 0.684 here, so it is not usable at this point.

### 5.3 What is not explained

The power that leaves the trapped modes depends on g in the full trace and hardly at all in the trapped cascade
(`sweep.png`, right column): for low it runs from 0.0048 to 0.0267 (M2: 0.0147–0.0162); for low_half from 0.014 to
0.071; for up from 0.047 to 0.142. For low the maxima of this curve are spaced 11.1, 11.5, 10.9 and 10.5 λ0 apart,
close to 2π/(k_b2 − k_slow) = 10.92 λ0 for the slow mode of section 4.3. This is a match of periods only. It is
consistent with interference between the field that dip 1 sends into the substrate and the field that dip 2 sends there,
but it has not been shown, and section 4.4 shows that the slow mode itself is a feature of the truncated substrate.
Section 4.4 also shows that the total is independent of the truncation, so the effect is in the model and needs a
physical explanation before it is used in a paper.

## 6. Step 4: go or no-go

1. **Can a useful suppression or enhancement point be predicted?** Yes for the lower pair, where the third trapped
   mode is weak. One-dip data predict the suppression gaps within 0.03–0.15 λ0 and the enhancement gaps within
   0.13–0.49 λ0 before the two-dip computation. For two half-converters the prediction gives 0.95 at an enhancement
   gap (computed 0.94–0.96) and below 1e-4 at a suppression gap (computed 1e-5 to 2e-4). **No for the upper pair**
   with the two-path formula; a forward product over all trapped modes is needed there, and that was only checked
   afterwards.
2. **Can the destination of the redistributed power be explained?** For trapped modes, yes: at a suppression gap the
   converted power returns to the incident mode, and the trapped cascade gets the trapped-mode split within about
   0.015. The power that leaves the trapped modes, and how it depends on g, is not explained (5.3).
3. **Can the place where the reduced model breaks down be identified?** Yes: reflection never matters; other trapped
   modes matter when one dip already sends ≳ 0.1 into them (upper pair); the evanescent near field matters for
   g ≲ 5/κ1 (step 1, and g ≲ 5 λ0 in step 3); and a few slowly decaying non-trapped modes keep a 5e-3 to 1e-2 error
   at every gap for the lower pair.

**Verdict: conditional go** for an N = 2 paper section on inter-dip interference of identical dips, built on the
full-trace cascade (fast: 0.04 s per gap value) with the two-path formula as the explanation and the step-1 and
section-4.3 thresholds as its stated limits. The pilot shows more than beat fringes: a predicted switch between 0.96
and 1e-5 for the lower pair, with the power destination accounted for in the trapped modes. Before N = 3, the
g-dependent loss of section 5.3 needs an explanation, and the upper pair needs a multimode prediction written before
its sweep.

## 7. Open questions

1. Step 1, 25 % depth, g = 0: the full cascade differs from the direct solve by 9e-7, while at 75 % it is 4e-13 on the
   same type of mesh and the junction conditioning is about 1.2. Not investigated.
2. The g-dependent loss in section 5.3 and its period. A check with a substrate model that has no PML (or a larger
   change of Ls) and a look at the substrate field between the dips would be needed.
3. The added case low_half is not a paper-1 optimum; its width 5.0 λ0 was picked for T12 ≈ 0.5.
4. Upper pair: the multimode forward model M2f agrees for g > 20 λ0 but was not written down before the sweep. A
   proper prediction for M3 → M4 should be written first, then checked on a fresh range of g.
5. Only the scan mesh of paper 1 (p = 5, epu = 2) was used. The modal-against-direct difference at 10 λ0 (1e-5 for
   the lower pair, 5e-4 for the upper pair) is the x1-discretisation of the gap in the direct mesh, not a
   mesh-convergence statement.
6. No COMSOL or other independent code was run. All three methods of step 2 share the same element matrices, so their
   agreement checks the cascade algebra, not the discretisation.

## 8. Files and commits

New code (all in `code/thermo_inclined/paper2/`):

| file | purpose |
|---|---|
| `smat.py` | S-matrix blocks, Redheffer star product, flat section, mirror, restriction |
| `plate_cascade.py`, `plate_cascade_report.py` | step 1 |
| `array2.py` | operating points, dip and flat blocks, direct / Schur / modal / trapped solvers |
| `array_compare.py` | step 2 three-way comparison |
| `predict2.py` | step 3 two-path prediction (written and committed before the sweep) |
| `sweep2.py` | step 3 gap sweep and reduced-model hierarchy |
| `junction_modes.py` | which junction modes the trapped cascade misses |
| `pmlcheck.py` | substrate and PML sensitivity |
| `plot_sweep.py` | figure `out/array/sweep.png` |

Output: `out/plate_cascade.txt`, `out/plate_cascade.csv`, `out/array/compare3.txt`, `compare3.json`,
`prediction.txt`, `prediction.json`, `sweep_compare.txt`, `sweep.json`, `sweep_low.csv`, `sweep_low_half.csv`,
`sweep_up.csv`, `junction_modes.txt`, `pmlcheck.txt`, `pmlcheck.csv`, `sweep.png`. The pickle `out/plate_cascade.pkl`
is a local cache and is not committed.

Run times on the scan mesh: one direct two-dip solve 3–170 s; one full-trace cascade 0.04 s per gap value; the whole
sweep of section 4.2 about 16 minutes on one core.

Commits on `paper2-array-pilot`:

| commit | content |
|---|---|
| e8d5133 | step 1: `smat.py`, `plate_cascade.py`, `plate_cascade_report.py`, `out/plate_cascade.txt`, `.csv` |
| b61b0fe | `array2.py`, `predict2.py`, `out/array/prediction.txt`, `.json` (prediction before the sweep) |
| ad96e9d | steps 2 and 3: `array_compare.py`, `sweep2.py`, `junction_modes.py`, `pmlcheck.py`, `plot_sweep.py`, the sliver-element fix in `array2.py`, all `out/array` results |
| 615aafe | this report, README status row, Decision log line in docs/06_next_steps.md |

References used: Kubrusly, Freitas, von der Weid, Dixon, Data in Brief 21 (2018) 2179–2191,
doi:10.1016/j.dib.2018.11.053 (checked at Crossref, used in docs/21 only). Kubrusly and Dixon, Ultrasonics 117
(2021) 106544, doi:10.1016/j.ultras.2021.106544 (checked at Crossref; not read, content not described). No new
references.
