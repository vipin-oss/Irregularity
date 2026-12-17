# Paper 2: closure of the three limits left by docs/26

Branch `paper2-closure`, made from `paper2-robustness` at 8a41ce8. Not merged. Date 2026-12-17.

All values are local numerical results for the paper-1 structure (inclined-poled PZT-4 layer at 45° on CoFe2O4,
parabolic dip H0/h = 0.3). They are not experimental results, and no COMSOL run was made. No material constant was
changed: set B is built from the paper-1 code path (`wp5_closure/common6.tang_cao(20)`, `qm()`) with the constants
exactly as in paper 1, Table "mat", and the independent FEM gets the set-B layer through the paper-1 function
`chk2.indep_media` (copied unchanged into `closure_B.py`). Paper 1 (`paper/`) is not touched; nothing in `wp4/`,
`wp5_closure/` or the earlier `paper2/` drivers was edited. New drivers: `code/thermo_inclined/paper2/closure_A.py`,
`closure_B.py`; outputs in `code/thermo_inclined/paper2/out/closure/`. Earlier files and results are left as they were.

Notation as in docs/22 to docs/26: s the dip width, g the edge-to-edge gap, λ0 the reference wavelength (1.078167 h;
0.883002 h for the upper pair), b0, b1, … the guided branches (set B: counted from the largest k), P(g) the two-dip
partner power, M3 the SEM full-trace cascade (reference), M0 the two-path rule, M2f the forward multimode rule.
"Power outside the trapped modes" means 1 − Σ T − Σ R over the trapped modes; it leaves through the PML and the end
planes of a finite substrate.

Machine: 4 cores, 15 GB. Every run used one thread. The largest run used 0.70 GB and 46 s (refined SEM, p7e2), so
nothing was stopped or made smaller. The Python packages listed in `wp4/requirements.txt` were installed on this
cloud machine after the author's yes.

## 0. Summary

1. **Upper pair, SEM refined in the scattering (A(b)): the SEM is converged, and the docs/26 reference was 1.4e-3 low
   at the maximum.** p = 7 at epu 2 and p = 6 at epu 3 (Ls 4.5 h, Lp 3 h) agree to 2.4e-6 and 4.6e-7; both move P
   by +1.41e-3 (first maximum, 0.137702) and +2.9e-4 (first minimum, 0.025596). The gap wavenumbers explain only
   +2.5e-5 of this; the rest comes from the dip blocks.
2. **Upper pair, independent FEM on two more meshes (A(a)): the test could not be made.** Both new meshes
   (8/12/6 and 9/14/6 rows) push the paper-1 port step past double precision: the backward Floquet eigenvector
   matrix that it inverts has a condition number of 3e17 to 2e18 (finest mesh: 8e14). Their one-dip check is off by
   +1.65e-2 and +5.78e-2 (finest: +5.4e-4) and their two-dip values are not usable. T1, T2 and T3 of the prediction
   are therefore failed formally but not decided.
3. **Best statement on the upper pair (A(c)): still partly supported** (section 2.4).
4. **Set B at a second frequency (B(a)): the rule holds.** r = 0.95 r_B (Ω 5.615277), half-conversion width
   s/λ0 6.059, prediction committed before the sweep. M0: C1 0.012 λ0, C2 0.061 λ0, C3 0.007, C4 4.8e-5; all pass.
   M2f passes too.
5. **Set B with the independent FEM (B(b)): 4 of 4 within 5e-3.** Maximum −1.92e-3 (coarse), −7.8e-4 (fine); slope
   point −3.49e-3 (coarse), −6.7e-4 (fine). Tolerance unchanged.
6. **Set B substrate depth (B(c)):** four branches b0–b3 are trapped at Ls 3, 6 and 12 h; the fourth guided branch
   (b3) is already trapped at 3 h for set B, and no fifth one appears. b3 carries 0.00946 of the power at the gap; the
   partner changes by at most 4.0e-6.
7. **Task C:** evidence table, figure list and the literature correction appended to `docs/25_paper2_outline.md`
   as section 7.

## 1. Predictions written before the runs

| file | content | written (UTC) | commit (UTC) | related results seen before |
|---|---|---|---|---|
| `out/closure/A_ports.txt`, `A_sens.txt`, `prediction_A.txt` (`.json`) | A(a) rows and beat wavenumbers of the two new meshes; expected P difference at both upper gaps (correlation of docs/26, two forms, and the gap-phase sensitivity); pass marks T1–T3; expected change of the refined SEM | 05:37:34 | 450569d, 05:37:38 | docs/26 results on the four paper-1 meshes; the one-dip T of p7e2 (0.816880) from a timing test, stated in the file |
| `out/closure/prediction_B2.txt` (`.json`), `B2_width_scan.csv` | B(a) frequency choice, width scan, M0 / M2f extrema 0–50 λ0, criteria C1–C4 | 05:45:57 | e4e916a, 05:46:49 | docs/26 set-B result at r_B |
| `out/closure/Bb_ports.txt`, `prediction_Bb.txt` (`.json`) | B(b) expected P at two gaps, tolerance 5e-3; B(c) expectation | 05:47:42 | de0bb2a, 05:47:44 | docs/26 set-B sweep; paper-1 one-dip set-B independent check; independent port wavenumbers |

Outputs: b555f8d (task A runs, diagnosis, comparison), 4c9d0ab (task B runs). Every prediction commit precedes the runs
it tests. `out/closure/A_xmesh_diag.txt` was written after the xf1 and xf2 results were seen and says so.

One change after `prediction_Bb.txt` was first drafted and before it was committed: the extremum gap of B(b) is the
first maximum of the committed docs/26 M3 curve (10.4523 λ0) and not the predicted M0 maximum (10.6387 λ0), so that
the independent point sits at a stationary point; the B(c) gap is the same point. No set-B independent or depth run
had been made at that time.

## 2. Task A: upper pair, both codes refined

Upper pair b3 → b4, Ω = 7.592830, s = 5.960265 h. Gaps 100.648 λ0 (first maximum) and 104.527 λ0 (first minimum).

### 2.1 A(a) meshes and beat wavenumbers (before the two-dip runs)

Rows were added across the cross-section; hx stays 0.085 h. Independent ports `wp4/indep.Ports`, unchanged (Ls 4 h,
Lp 2.5 h). SEM p = 8 cross-section (Ls 4.5 h, Lp 3 h) as the converged value (p = 7 and 8 agree to 1e-9).

| mesh | rows layer/substrate/PML (total) | face dofs | b3 − b4 | b2 − b4 | b3 − b4 minus SEM p8 | b2 − b4 minus SEM p8 |
|---|---|---|---|---|---|---|
| finest (paper 1) | 7/10/5 (22) | 330 | 0.172925 | 0.973228 | +6.22e-5 | +2.33e-4 |
| xf1 | 8/12/6 (26) | 390 | 0.172893 | 0.973108 | +3.08e-5 | +1.13e-4 |
| xf2 | 9/14/6 (29) | 435 | 0.172879 | 0.973059 | +1.69e-5 | +6.37e-5 |
| SEM scan (docs/26 reference) | – | – | – | – | +9.59e-6 | +9.00e-5 |

File `out/closure/A_ports.txt`. The beat errors halve with each step, as intended.

Written finding (`prediction_A.txt`): the docs/26 correlation does not act through the gap phase. Changing only the
gap wavenumbers of the SEM reference to the independent ones moves P by −5.7e-5 on the finest mesh, against the
observed −2.04e-3. Two forms of the correlation were fitted on the four docs/26 meshes: form A, diff = c_A · (beat
error against p8), c_A = −12.6 (max), −2.2 (min); form B, diff = c_B · (beat error − beat error of the SEM scan),
c_B = −12.9, −2.2. Predicted differences to the scan SEM, form A: xf1 −1.42e-3 (max), −2.5e-4 (min); xf2 −8.0e-4,
−1.4e-4. Form B: xf1 −2.9e-4, −5.0e-5; xf2 +3.4e-4, +5.8e-5. Pass marks: T1 |diff| < 1e-3 at both gaps on xf1 and
xf2 (scan SEM); T2 the same on xf2 against the refined SEM; T3 the observed difference inside the form-A range ±5e-4.

### 2.2 A(a) result: the two new meshes are not usable

| mesh | one-dip T b3→b4 (SEM 0.817422) | R at max | outside the trapped modes at max | cond (joined system) | P max (diff to refined SEM) | P min (diff to refined SEM) |
|---|---|---|---|---|---|---|
| finest | 0.817964 (+5.4e-4) | 1.9e-6 | 0.0800 | 5.6e4 | 0.134257 (−3.44e-3) | 0.024555 (−1.04e-3) |
| xf1 | 0.833929 (**+1.65e-2**) | 7.1e-4 | 0.0792 | 1.9e11 | 0.137911 (+2.1e-4) | 0.024932 (−6.6e-4) |
| xf2 | 0.875250 (**+5.78e-2**) | 1.6e-1 | **−0.185** | 5.9e14 | 0.292818 (+1.55e-1) | 0.169047 (+1.43e-1) |

Files `out/closure/A_up_xf1.txt`, `A_up_xf2.txt`, `A_compare.txt`. Time 227 s and 289 s, peak memory 0.22 and
0.25 GB per mesh.

Cause (`out/closure/A_xmesh_diag.txt`, written after the results). The port coupling of the independent code
(`indep_twodip.TwoDip.solve`, formulae of `indep_chain.solve`) inverts the forward and backward Floquet eigenvector
matrices of one flat column. Their condition numbers:

| rows l/s/p | 7/10/5 | 8/10/5 | 7/12/5 | 8/12/5 | 9/14/5 | 7/10/6 | 8/12/6 | 9/14/6 |
|---|---|---|---|---|---|---|---|---|
| cond Wb | 8.2e14 | 7.8e15 | 7.1e17 | 8.3e17 | 5.6e17 | 1.0e16 | 3.0e17 | 1.7e18 |

The same values with unit columns, so this is not a normalisation artefact. Twelve or more substrate rows push it past
1e17, where double precision gives no correct digit. The xf1 two-dip maximum lands within 2.1e-4 of the refined SEM,
but its one-dip value is off by 1.65e-2, so that closeness is a coincidence and is not used.

What the failure means. It is not a disagreement of the physics: the result says that the paper-1 independent code, in
its present form, cannot be refined across the cross-section beyond the finest paper-1 mesh. A real failure of T1
would have been a valid mesh (one-dip check within about 1e-3, energy balance kept) with |diff| > 1e-3; that would mean
either that the independent code is not converged or that the two codes model something differently. Testing the
1e-3 level needs a port condition that does not invert the full eigenvector matrix (for example an ordered Schur form
of the column transfer matrix, or a PML end with no Floquet port). That is new code in the independent check, so it was
not written in this task.

T1, T2, T3: all FAIL formally (`A_compare.txt`); none is decided, because the meshes behind them are not valid.

### 2.3 A(b) SEM refined in the scattering

| setting | one-dip T | P max (change) | P min (change) | nearest extremum of the refined curve | time, memory |
|---|---|---|---|---|---|
| scan (docs/26) | 0.817422 | 0.136294 | 0.025304 | – | – |
| p7e2 (p 7, epu 2, Ls 4.5 h, Lp 3 h) | 0.816880 | 0.137702 (+1.41e-3) | 0.025596 (+2.91e-4) | 100.6505 λ0 (0.137702); 104.5565 λ0 (0.025589) | 46 s, 0.70 GB |
| p6e3 (p 6, epu 3, Ls 4.5 h, Lp 3 h) | 0.816881 | 0.137699 (+1.41e-3) | 0.025595 (+2.91e-4) | 100.6505 λ0; 104.5564 λ0 | 30 s, 0.54 GB |

Files `out/closure/A_sem_p7e2.txt`, `A_sem_p6e3.txt`. p7e2 minus p6e3: +2.4e-6 (max), +4.6e-7 (min). The extrema move
by at most 0.03 λ0. Predicted from the gap wavenumbers alone: +2.5e-5 and −6.4e-6, so nearly all of the change comes from the
dip blocks. Form B predicted +1.16e-3 and +2.0e-4; the observed change has the same sign and is 22 % and 46 % larger.

Assignment of the docs/26 difference. The SEM changes by 2.4e-6 between two different refinements, so it is converged
at these gaps to about 1e-5. Against it, the independent finest mesh is −3.44e-3 (max) and −1.04e-3 (min), and the
independent values still rise with refinement (finer to finest: +4.2e-3 at the maximum). The docs/26 difference of
−2.04e-3 was therefore the sum of an independent-code error of about −3.4e-3 and an SEM scan error of −1.4e-3. The
remaining difference is assigned to the independent code, on the evidence of the SEM convergence; it is not shown by
the independent code converging, because its next meshes are not usable. Extrapolating form B (fitted before the
results) to zero beat error gives an independent limit of 0.137454 and 0.025503, that is −2.5e-4 and −9e-5 from the
refined SEM; this extrapolation was computed after the results and rests on four meshes only.

### 2.4 A(c) statement

**Independent confirmation of the upper pair is still partly supported: the SEM is converged at both gaps (P 0.137702
and 0.025596, two refined settings within 2.4e-6), the independent FEM on its finest usable mesh lies 3.4e-3 and
1.0e-3 below it (within 5e-3, not within 1e-3), and the 1e-3 level could not be tested because both finer independent
meshes lose double precision in the port step.**

## 3. Task B: set B

### 3.1 B(a) second frequency

Choice: r2 = 0.95 r_B = 1.030495, Ω = 5.615277. Reasons: it is the example of the task and the same relative step as
the second set-A frequency (docs/23); it lies below r_B and further from the set-B avoided crossing of b1 and b2
(paper 1: 1.21 Ω0), so the labels keep their identity; a check of the trapped modes only at 0.90, 0.95 and 1.05 r_B
gave four trapped modes each. Trapped at r2: b3 5.151181, b2 5.731328, b1 6.246485, b0 7.396521 (k h).

Width scan s/λ0 2–12: partner 0.067 to 0.873; first 0.5 crossing at 6.059345, so s/λ0 = 6.059 (one dip: partner
0.499958, through 0.486645, outside the trapped modes 0.0057).

Prediction (M0): period 11.3124 λ0, maxima 0.9736 at 8.69, 20.00, 31.31, 42.62 λ0, minima at 3.03, 14.34, 25.66,
36.97, 48.28 λ0.

Sweep (0–50 λ0, step 0.02, extrema refined; 296 s): M3 maxima 0.9749, 0.9733, 0.9666, 0.9733 at 8.692, 19.939,
31.333, 42.634 λ0; minima 4.8e-5 to 2.2e-6 at 3.026, 14.353, 25.664, 36.981, 48.271 λ0. Largest R 1.5e-6.

| criterion | limit | M0 | M2f | result |
|---|---|---|---|---|
| C1 positions of minima | 0.5 λ0 | 0.012 λ0 | 0.005 λ0 | pass |
| C2 positions of maxima | 1.5 λ0 | 0.061 λ0 | 0.057 λ0 | pass |
| C3 maximum values | 0.06 | 0.007 | 0.003 | pass |
| C4 computed minima | 1e-2 | 4.8e-5 | 4.8e-5 | pass |

Within the expected accuracy written beforehand (0.2 λ0, 0.6 λ0, 0.03, 1e-3) for both. Files
`out/closure/B2_compare.txt`, `B2_sweep.csv`, `B2_sweep.png`. SEM only.

### 3.2 B(b) independent FEM for set B

Ω 5.910818, s/λ0 5.137 (docs/26). Path: `indep_twodip.TwoDip` with the set-B layer from `chk2.indep_media(tang_cao(20))`,
meshes coarse (0.17, 4/7/4) and fine (0.12, 6/10/6) of docs/24. Port map one to one, four forward quasi-guided modes.

| gap | g/λ0 | expected P (SEM M3) | coarse: P, diff | fine: P, diff |
|---|---|---|---|---|
| first maximum (M3, docs/26) | 10.4523 | 0.934795 | 0.932878, −1.92e-3 | 0.934011, −7.84e-4 |
| slope (first predicted minimum 4.1784 + period 12.9207/4) | 7.4086 | 0.474870 | 0.471382, −3.49e-3 | 0.474204, −6.66e-4 |

One dip: coarse 0.496099, fine 0.499323 against SEM 0.500009. Reflection ≤ 5e-7. All four within 5e-3; tolerance not
changed. 36 s and 64 s, 0.22 and 0.24 GB. Files `out/closure/Bb_indep_coarse.txt`, `Bb_indep_fine.txt`.

Against the written expectation: the coarse maximum (−1.9e-3) is larger than the "few 1e-4" expected; the gap-phase
estimate is +3.0e-4 with the opposite sign, so the difference comes from the dips (the coarse one-dip partner is
3.9e-3 low). The fine mesh is within 8e-4 at both gaps.

### 3.3 B(c) substrate depth

Gap 10.4523 λ0, SEM full trace, Ls 3, 6, 12 h with PML 2 Ls/3 and the scan element sizes.

| Ls (h) | trapped (k h) | b3 power | partner | change from 3 h | outside the trapped modes | R |
|---|---|---|---|---|---|---|
| 3 | b3 5.488175, b2 6.148622, b1 6.599655, b0 7.791413 | 0.009458 | 0.934795 | – | 0.036650 | 9.1e-8 |
| 6 | same to 6 digits | 0.009458 | 0.934797 | +2.3e-6 | 0.036649 | 9.1e-8 |
| 12 | same to 6 digits | 0.009458 | 0.934799 | +4.0e-6 | 0.036648 | 9.1e-8 |

The fourth guided branch b3 is below the substrate limiting speed (k h 5.488 against k_lim h = 5.142) and is already
trapped at 3 h, unlike the set-A lower pair of docs/23. No fifth trapped mode appears at 6 or 12 h. The expectation
(no new mode, partner change < 1e-3) holds. File `out/closure/Bc_Ls.txt`.

## 4. Task C

Section 7 appended to `docs/25_paper2_outline.md` (sections 1–6 unchanged): evidence table E1–E10 with SEM and
independent results, files, status and referee questions; figures F1–F6 with data files, all drawable from committed
outputs; and the correction that Lu et al. (arXiv 2410.03081) is published as Science Advances 11(12), eadt4154
(2025), doi:10.1126/sciadv.adt4154, with the three candidate DOIs checked at Crossref on `paper2-lit-check`
(metadata only, papers not read in full).

## 5. Claims table

| claim | status | files |
|---|---|---|
| Two-path rule places the lower-pair extrema (set A) | supported | `out/array/sweep_compare.txt`, `out/followup/B_compare.txt`, `out/independent/indep_twodip.txt` |
| Same rule for set B at r_B | supported (SEM; independent 4 of 4 within 5e-3) | `out/robustness/B_setB_compare.txt`, `out/closure/Bb_indep_coarse.txt`, `Bb_indep_fine.txt` |
| Same rule for set B at 0.95 r_B | supported (SEM only) | `out/closure/prediction_B2.txt`, `B2_compare.txt` |
| Upper pair needs the forward multimode rule | supported (SEM) | `out/followup/B_compare.txt` |
| SEM converged at the upper gaps | supported (2.4e-6 between two refinements) | `out/closure/A_sem_p7e2.txt`, `A_sem_p6e3.txt` |
| An independent code reproduces the upper-pair P(g) | partly supported (finest −3.4e-3 / −1.0e-3 against the refined SEM; 1e-3 not testable) | `out/robustness/A_up_finest.txt`, `out/closure/A_compare.txt`, `A_xmesh_diag.txt` |
| The independent code converges below 1e-3 for the upper pair | not supported (the two finer meshes are not usable) | `out/closure/A_up_xf1.txt`, `A_up_xf2.txt`, `A_xmesh_diag.txt` |
| Set B two-dip result independent of the substrate depth (3–12 h) | supported (SEM; partner ≤ 4e-6) | `out/closure/Bc_Ls.txt` |
| Reflection between the dips is negligible | supported | `out/followup/B_sweep_up.csv`, `out/robustness/B_setB_compare.txt`, `out/closure/B2_compare.txt` |
| Power outside the trapped modes is lost to an unbounded substrate | not supported (finite substrate only) | docs/23, docs/24 |
| Other materials, temperatures, shapes, N > 2, COMSOL, experiment | not supported (not run) | none |

## 6. Still unverified

1. Upper pair by a second code to better than 1e-3: needs a new port condition in the independent FEM.
2. Set B at 0.95 r_B with the independent code; set B at a third frequency.
3. The coarse independent differences (set B maximum −1.9e-3, set A low_r095 slope −2.8e-3): attributed to the dips, not
   tested.
4. Convergence of the SEM sweep mesh along the whole P(g) curve (only the upper gaps were refined here).
5. Any unbounded-substrate result; the set-A lower pair with Ls ≥ 6 h in the sweep.
6. The interference precedents (Shevchenko 2010, Ivakhnenko 2023, Lu 2025): metadata checked, papers not read; the
   other literature rows of docs/25 section 6 are not searched.

**Recommendation: start the first draft now, with the upper-pair independent check stated as partly supported (agreement
within 3.4e-3, 1e-3 not testable with the present independent code).**
