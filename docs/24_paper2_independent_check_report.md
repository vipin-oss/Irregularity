# Paper 2: independent check of the two-dip results, upper-pair depth study, docs/22 open question 1

Branch `paper2-independent-check`, made from `paper2-array-pilot2` at ce36ce8. Not merged. Date 2026-12-16.

All values are local numerical results for dataset set A (PZT-4, Clevite constants, on CoFe2O4), poling at 45°,
parabolic dip H0/h = 0.3. They are not experimental results. No COMSOL run was made. No material constant was
changed. The independent FEM below is a second implementation of the same field equations (paper 1, Table "indep"),
so its agreement checks the discretisation and the implementation, not the physical model. The meshes are not
self-similar, so no convergence order is claimed.

Notation as in docs/22 and docs/23: s the dip width, g the edge-to-edge gap, λ0 the reference wavelength (1.078167 h
for the lower pair, 0.883002 h for the upper pair), b0, b1, … the guided branches of the layered half-space,
P(g) = |t_b1→b2|² the two-dip partner power, P_out the power outside the trapped modes.

## 0. Summary

1. **Task A, independent two-dip check: passed.** The paper-1 independent FEM (`wp4/indep.py`, scikit-fem P3 triangles,
   own typed-in constants, own substrate depth 4 h and PML, Floquet-mode ports, mesh not derived from the SEM mesh)
   gives the two-dip partner power at the four written gaps within 4.8e-4 of the SEM full-trace cascade on the coarse
   mesh and within 3.4e-4 on the finer mesh. The written tolerance was 5e-3; all 8 differences are inside it.
   This removes the gap named in docs/22 and docs/23 (all methods sharing the same element matrices) for these four
   points.
2. **Task B, upper-pair depth study: the up remainder does not behave like case low.** For Ls = 3, 6, 9, 12 h no
   further mode becomes trapped (prediction held), P_out changes by at most 3.8e-4 and the partner power by at most
   1.6e-5. The power outside the trapped modes b0 … b4 stays outside them in every model: 44–61 % of it is absorbed in
   the PML (almost all in the gap) and the rest leaves through the right end plane in modes with phase speed above the
   substrate limiting speed.
3. **Task C, docs/22 open question 1: a numerical mesh effect, not physical.** At 25 % depth the taper has one element,
   and `shplate.graded()` refines its two ends differently, so the right taper of the direct trapezoid mesh is not the
   mirror image of the left taper; the cascade uses the mirror image. With a mirror-symmetric direct mesh the difference
   at g = 0 falls from 8.9e-7 – 1.1e-6 to 4.3e-13 – 7.3e-13 at all three frequencies (prediction: ≤ 1e-10).

## 1. Predictions written before the runs

| file | content | written (UTC) | commit (UTC) |
|---|---|---|---|
| `code/thermo_inclined/paper2/out/independent/prediction.txt`, `.json`, driver `indep_twodip.py` | task A: four gaps, expected P (SEM M3), tolerance 5e-3, meshes | 2026-12-16 18:03:45 | c3566d4, 18:03:51 |
| `out/independent/prediction_B.txt`, `followup_upLs.py` | task B: no further guided mode for up; refutation tests B1–B3 | 2026-12-16 18:15:03 | 3ca9207, 18:15:03 |
| `out/independent/prediction_C.txt`, `step1_g0.py` | task C: hypothesis H-C (asymmetric taper mesh) and the failing test | 2026-12-16 18:15:03 | 3ca9207, 18:15:03 |

Before c3566d4 the only computations were: the SEM M3 values at the four gaps (the reference, written into the
prediction), and a timing test of the independent port operator (coarse mesh, low_half Ω, no dip), whose wavenumbers
are quoted in the prediction. Before 3ca9207 the only work for B and C was reading the wp2 branch map and the mesh
generator (no solve). The outputs were committed at 605cb01 (18:17:06 UTC).

## 2. Task A: independent FEM against the SEM cascade

### 2.1 Method

`paper2/indep_twodip.py` (new) imports `wp4/indep.py` (Model, Ports, pick) and `wp4/indep_chain.py` (column_Z, join)
unchanged. The domain is margin (1 h) | dip | flat gap g | dip | margin (1 h). Each element column is condensed on its
two faces and the blocks are joined (the method of `indep_chain.py`); the two dips are the same block, and the gap is
n_g = ceil(g / hx) equal flat columns. The port coupling and the flux-normalised amplitudes are the formulae of
`indep_chain.solve`, copied. Inputs taken from the SEM side: Ω, the width s in h and the wavenumbers that pick the same
physical modes (as in paper 1). The gaps are the first predicted minimum and maximum of docs/23 section 7, from the
written two-path prediction M0 (`out/followup/prediction_B.txt`).

### 2.2 Meshes

| solver | element | hx | element rows (layer / substrate / PML) | substrate, PML | face dofs | dofs (equivalent global system) |
|---|---|---|---|---|---|---|
| SEM (reference, docs/23) | GLL quads p = 5, epu = 2 | – | scan mesh | Ls 3 h, Lp 2 h | – | – |
| independent, coarse | P3 triangles, quadratic geometry | 0.17 h | 4 / 7 (graded) / 4 | Ls 4 h, Lp 2.5 h, cubic PML, β 4 | 225 | 75 150 – 310 050 |
| independent, fine | same | 0.12 h | 6 / 10 / 6 | same | 330 | 155 760 – 643 830 |

These are the coarse and finer meshes of paper 1, Table "indep" (`paper/programs/chk2.py`).

### 2.3 Results

`out/independent/indep_twodip.txt`, `.json`. Difference = independent − SEM.

| case | gap kind | g/λ0 | SEM M3 (expected) | indep coarse | diff | indep fine | diff | within 5e-3 |
|---|---|---|---|---|---|---|---|---|
| low_half | 1st predicted min | 52.5704 | 0.000024 | 0.000064 | +4.0e-5 | 0.000027 | +3.5e-6 | yes, yes |
| low_half | 1st predicted max | 60.2777 | 0.949576 | 0.949094 | −4.8e-4 | 0.949234 | −3.4e-4 | yes, yes |
| low_r095 | 1st predicted max | 15.6407 | 0.944142 | 0.944481 | +3.4e-4 | 0.944059 | −8.2e-5 | yes, yes |
| low_r095 | 1st predicted min | 6.9546 | 0.000172 | 0.000260 | +8.8e-5 | 0.000187 | +1.5e-5 | yes, yes |

Verdict against the written criterion: 8 of 8 within 5e-3; largest |diff| 4.8e-4. The written expectation (about
1e-3 or less at the maxima, well below 1e-3 at the minima) also holds. The tolerance was not changed.

Context from the same runs:

| quantity | coarse | fine | SEM |
|---|---|---|---|
| port k h of b2, b1, b0 (low_half Ω) | 4.85398, 5.23222, 6.56895 | 4.85447, 5.23255, 6.57051 | 4.85453, 5.23259, 6.57070 |
| one-dip partner, low_half | 0.498289 | 0.500785 | 0.500625 |
| one-dip partner, low_r095 | 0.497823 | 0.499745 | 0.500018 |
| power outside the trapped modes b0, b1, b2, two dips, four gaps | 0.0325 – 0.0540 | 0.0325 – 0.0544 | 0.0337 – 0.0542 |
| two-dip reflection | ≤ 2.9e-7 | ≤ 1.7e-6 | 2.7e-8, 2.2e-7 (low_half; low_r095 not recorded) |

The one-dip partner on the coarse mesh differs from the SEM by −2.3e-3; at the two-dip maxima the difference is
smaller (≤ 4.8e-4). Why the two-dip value is closer than the one-dip value was not analysed.

### 2.4 Checks of the driver (`out/independent/indep_checks.txt`)

- One dip through the driver equals `indep_chain.solve` and `indep.solve` (direct sparse solve, paper 1) to 2.5e-14
  when the port eigenvectors are in the same state.
- The paper-1 code itself has a rounding noise floor: re-normalising the phase of the picked port eigenvectors (a
  change of order 1e-17, made by `indep.pick` when it is called a second time) changes T by up to 1.7e-5 on the coarse
  mesh, because the port projection uses the inverse of the 225 × 225 Floquet eigenvector matrix. This floor is small
  against the tolerance but of the same size as the fine-mesh differences at the minima, so those minima differences
  (3.5e-6, 1.5e-5) are not resolved. The floor was measured on the coarse mesh only; the condition number of the
  final face system is 4e4 (coarse) and 3e10 (fine).
- A flat guide of length 3.1 h and 66.7 h: no conversion (off-diagonal T ≤ 9e-9, R ≤ 8e-10), |1 − T_mm| = 1.9e-5
  for both lengths, so the long chain of joins does not accumulate error at this level.

## 3. Task B: upper pair, substrate depth (docs/23 open question 3)

Case up: b3 → b4, Ω = 7.592830, s/λ0 = 6.75; gaps 100.648 and 104.527 λ0; Ls = 3, 6, 9, 12 h, PML 2 Ls / 3, scan
element size; full-trace cascade and the direct power accounting of docs/23 section 2 (`followup_power.py`, unchanged).
Output `out/independent/B_upLs.txt`, `.json`. Sensitivity study of one discretisation, not a convergence proof.

### 3.1 Prediction and verdict

Written first: at Ω = 7.5928 the layered half-space (wp2 map, exact secular function) has exactly five guided
branches b0 … b4; branch 5 cuts on near Ω = 9.4–9.6, and b4 (c/cL 1.0937) is not near the limiting speed
c_lim = 1.14961 c_L. So the up remainder should not behave like case low.

| test (refutes if it happens) | result | verdict |
|---|---|---|
| B1: a sixth forward mode is trapped for Ls ≥ 6 h | trapped set b0 … b4 at every Ls; k h of b0 … b4 unchanged to 1e-5 | not refuted |
| B2: a non-trapped mode with Re k > k_lim = 6.6047 /h and \|Im k\| < 0.05 Re k | none at any Ls | not refuted |
| B3: deficit over the code's trapped set smaller than P_out by > 1e-3 at Ls 12 | deficit = P_out at every Ls (no further trapped mode) | not refuted |
| expected size: \|ΔP_out\| and \|Δ partner\| < 2e-3 (Ls 3 → 12) | 3.8e-4 and 1.6e-5 | within expectation |
| expectation without a test value: PML share falls with Ls | 0.608 → 0.567 and 0.473 → 0.441 | falls slightly, much less than for case low (11–63 % → 3–11 %) |

The mode closest to the branch point, k h = 6.5809, 6.5988, 6.6021, 6.6032 for Ls = 3, 6, 9, 12, stays below k_lim
and moves towards it with k_lim − k ≈ 5.9e-3, 2.6e-3, 1.5e-3 for Ls = 6, 9, 12, close to the 1/Ls² rule of the lowest
transverse standing wave of a finite substrate (ratios 2.27 and 1.73 against 2.25 and 1.78). It behaves like a
discretised substrate continuum mode, unlike the low-case mode s, which settled at a fixed k above k_lim.

### 3.2 Where the power goes

| Ls (h) | g/λ0 | partner P | P_out | PML dip 1 | PML gap | PML dip 2 | end R | closure | PML share | end-R flux at x = 20 / 100 λ0 |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 100.648 | 0.136294 | 0.080122 | 0.000904 | 0.047603 | 0.000224 | 0.031367 | −6e-12 | 0.608 | 0.00253 / 0.00005 |
| 6 | 100.648 | 0.136309 | 0.079915 | 0.000252 | 0.047601 | 0.000169 | 0.031867 | +6e-12 | 0.601 | 0.01164 / 0.00035 |
| 9 | 100.648 | 0.136301 | 0.079915 | 0.000136 | 0.046475 | 0.000330 | 0.032945 | −3e-13 | 0.587 | 0.02825 / 0.00123 |
| 12 | 100.648 | 0.136297 | 0.079915 | 0.000084 | 0.044662 | 0.000568 | 0.034569 | +2e-10 | 0.567 | 0.03206 / 0.00214 |
| 3 | 104.527 | 0.025304 | 0.103092 | 0.000904 | 0.047617 | 0.000204 | 0.054343 | −7e-12 | 0.473 | 0.00195 / 0.00002 |
| 6 | 104.527 | 0.025290 | 0.103473 | 0.000252 | 0.047669 | 0.000152 | 0.055374 | +6e-12 | 0.465 | 0.01970 / 0.00029 |
| 9 | 104.527 | 0.025289 | 0.103473 | 0.000136 | 0.046646 | 0.000306 | 0.056356 | −5e-12 | 0.455 | 0.04854 / 0.00049 |
| 12 | 104.527 | 0.025289 | 0.103473 | 0.000084 | 0.044981 | 0.000528 | 0.057847 | +4e-12 | 0.441 | 0.05466 / 0.00120 |

End L (non-guided reflected flux) is 2.4e-5 to 3.3e-5 in every row. Reading of the table:

- The power outside the trapped modes is never carried by a guided mode of any of the four models. About 0.045–0.048
  of the incident power (close to the one-dip P_out of case up, 0.048633, docs/23 section 4) leaves the trapped modes at dip 1 and is
  absorbed in the PML along the 100 λ0 gap. The rest, 0.031–0.058 depending on g, leaves the trapped modes at dip 2
  and goes through the right end plane.
- This end-plane flux travels further as Ls grows (at 20 λ0 behind dip 2, 8 % and 4 % of it remain at Ls 3, and 93 %
  and 94 % at Ls 12, for g = 100.648 and 104.527), so how far it travels is set by the truncation of the model, not by
  a property found here.
- Every non-trapped mode of the four models has phase speed above the substrate limiting speed (test B2). Which of
  them carry the end-plane flux was not separated (see the next point). This is consistent with power leaving into the
  substrate, but it was not tested in a true half-space, so it is called "power outside the trapped modes" or "power
  not carried by the guided modes of the model".
- The script also prints the own flux of single non-trapped modes at the right port. These values are far above 1
  and cancel between modes (the modes are not flux-orthogonal inside the PML), so they are not used.

## 4. Task C: docs/22 open question 1

Output `out/independent/C_step1_g0.txt`, `.json`; script `step1_g0.py` (`shplate.py` and `plate_cascade.py`
unchanged; `graded()` is wrapped only while the mirror-symmetric Plate is built).

Element edges nearest the centre at g = 0 (distance to the centre, in h): 25 %: left 0.004725, 0.01575, 0.0525,
right 0.00675, 0.0225, 0.075; 75 %: both sides 0.010125, 0.03375, 0.1125. Mesh asymmetry about the centre: 2.2e-2 h at
25 %, 2e-16 at 75 %.

| depth | f (kHz) | g (h) | full − direct (original) | full − direct (mirror-symmetric mesh) | direct − direct (sym) |
|---|---|---|---|---|---|
| 25 % | 270 | 0 | 8.9e-7 | 6.0e-13 | 8.9e-7 |
| 25 % | 367 | 0 | 9.2e-7 | 7.3e-13 | 9.2e-7 |
| 25 % | 450 | 0 | 1.1e-6 | 4.3e-13 | 1.1e-6 |
| 75 % | 270 / 367 / 450 | 0 | 3.8e-13 / 4.1e-13 / 3.7e-13 | same | 0 |
| 25 % | 270 / 367 / 450 | 0.1 | 4.2e-8 / 6.5e-8 / 5.4e-8 | 2.6e-10 / 3.3e-10 / 4.2e-10 | 4e-8 – 7e-8 |
| 25 % | 270 / 367 / 450 | 1.0 | 7.5e-8 / 2.2e-7 / 1.6e-7 | 4.8e-8 / 1.4e-7 / 1.0e-7 | 4e-8 – 1e-7 |

Values are the largest absolute difference of the flux-normalised complex t and r. Verdict: prediction confirmed
(≤ 1e-10 at all three frequencies; the test could have failed). The 9e-7 is a mesh effect: the direct trapezoid mesh
and the cascade mesh are not the same discrete system at 25 % depth. It is not round-off, not a tolerance and not
physical. At g = 0.1 h the rebuilt mesh still has an asymmetric flat middle element (asymmetry 9e-3 h), and at g > 0
the flat section is discretised in x1, so round-off agreement is not expected there.

Consequence for docs/22: the statement in `plate_cascade.py` that the edge block "is meshed exactly as the corresponding
part of the trapezoid" holds for the left edge but not for the mirrored right edge when a taper has one element. For
25 % depth and g > 0 part of the 1e-8 – 3e-7 floor in docs/22 section 2.1 comes from this asymmetry too (at g = 0.1 h
it falls from about 5e-8 to 3e-10 when the tapers are made symmetric). The step-1 conclusions of docs/22 do not
change, because all these differences are below 1.1e-6. docs/22 and `plate_cascade.py` are not edited.

## 5. Claims

| # | claim | status | supporting file |
|---|---|---|---|
| 1 | The paper-1 independent FEM (own mesh, not derived from the SEM mesh) gives the two-dip partner power within 5e-3 of the SEM cascade at the four written gaps, on both meshes | supported | `out/independent/indep_twodip.txt`, `prediction.txt` |
| 2 | Largest difference 4.8e-4 (coarse) and 3.4e-4 (fine) | supported | `indep_twodip.json` |
| 3 | The two-dip results of docs/22 and docs/23 are therefore not an artefact of the shared element matrices | partly supported: shown at four gaps of the lower pair only; the upper pair and the rest of the sweeps were not checked independently | `indep_twodip.txt` |
| 4 | The minima are confirmed independently to better than 1e-4 | partly supported: differences 3.5e-6 to 8.8e-5, but the fine-mesh values are at the level of the measured rounding noise floor (1.7e-5, coarse) | `indep_twodip.txt`, `indep_checks.txt` |
| 5 | The driver adds no error to the paper-1 code | supported (2.5e-14 against `indep.solve`; flat guide 66.7 h without conversion) | `indep_checks.txt` |
| 6 | A convergence order of the independent FEM | not supported (not claimed; two non-self-similar meshes) | – |
| 7 | For up, no further guided mode exists near Ω = 7.5928 and none becomes trapped for Ls ≤ 12 h | supported (wp2 map and Ls = 3–12 h runs) | `prediction_B.txt`, `B_upLs.txt` |
| 8 | For up, P_out and the partner power do not depend on Ls (3–12 h) beyond 3.8e-4 and 1.6e-5 at the two gaps | supported | `B_upLs.txt` |
| 9 | For up, the power outside the trapped modes is absorbed in the PML of the gap (dip-1 part) or leaves through the end plane (dip-2 part) in non-guided modes with phase speed above c_lim | supported for the models with Ls ≤ 12 h and PML | `B_upLs.txt` |
| 10 | This up remainder leaves into an unbounded substrate (true half-space) | not supported (no true half-space test) | – |
| 11 | docs/22 open question 1 is a mesh-asymmetry effect, not round-off, tolerance or physics | supported (mirror-symmetric mesh: ≤ 7.3e-13) | `C_step1_g0.txt`, `prediction_C.txt` |
| 12 | Part of the 25 % floor at g > 0 in docs/22 also comes from this asymmetry | partly supported (g = 0.1 h: 5e-8 → 3e-10; g = 1 h: only partly reduced) | `C_step1_g0.txt` |

## 6. Still unverified

1. The independent check covers four gaps of the lower pair (low_half and low_r095). The upper pair (b3 → b4), case
   low and the rest of the gap sweeps were not computed with the independent FEM.
2. The fine-mesh differences at the minima (3.5e-6, 1.5e-5) are at the level of the rounding noise floor of the paper-1
   port projection; the floor was measured on the coarse mesh only, and the fine face system has condition number 3e10.
3. Why the coarse one-dip partner differs from the SEM by 2.3e-3 while the two-dip maxima differ by at most 4.8e-4 was
   not analysed.
4. Whether the up remainder (and the lower-pair remainder outside b3) leaves into an unbounded substrate: only
   truncated substrates with a PML (Ls ≤ 12 h) were used.
5. Ls up to 12 h with the scan element size only, for up as for the lower pair; no finer model.
6. Paper 1: the wording question of docs/23 open question 2 is still for the author; the manuscript was not changed.
7. No COMSOL or other commercial code was run; no experiment.

## 7. Files and commits

New code in `code/thermo_inclined/paper2/` (no existing file changed): `indep_twodip.py` (task A),
`followup_upLs.py` (task B), `step1_g0.py` (task C). Output in `code/thermo_inclined/paper2/out/independent/`:
`prediction.txt`, `prediction.json`, `prediction_B.txt`, `prediction_C.txt`, `indep_twodip.txt`, `.json`,
`indep_checks.txt`, `B_upLs.txt`, `.json`, `C_step1_g0.txt`, `.json`.

| commit | time (UTC) | content |
|---|---|---|
| c3566d4 | 2026-12-16 18:03:51 | task A prediction and driver (before any independent two-dip run) |
| 3ca9207 | 2026-12-16 18:15:03 | task B and C predictions and scripts (before their runs) |
| 605cb01 | 2026-12-16 18:17:06 | outputs of A, B, C; wording change in the driver's check output |
| eff6376 | 2026-12-16 18:20:08 | this report, README status row, Decision log line |

Run times (4 cores): task A 39–96 s per case pair and mesh (259 s in total), task B 71 s in total, task C 24 s. No run exceeded 20 minutes. Python 3.13, numpy 2.5.3, scipy 1.18.1, scikit-fem 12.0.2 (installed
with pip, the versions of `wp4/requirements.txt`). No references were added; no DOI was used.
