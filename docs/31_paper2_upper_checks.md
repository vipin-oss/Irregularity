# Paper 2: checks of the upper mode pair (and data for Fig. 1(b))

Branch `paper2-upper-checks`, made from `paper2-temperature-draft` at 290b6c4. Not merged, not submitted. Date
2026-12-18. Answers the open points A1 and E1 of the audit `docs/30_gpt_paper2_audit.md` (branch `gpt-paper2-audit`,
4c2fe32) and the missing upper-pair checks (S4:24, S6:12 of that audit).

All numbers are dataset-specific local numerical results for the paper-1 structure (set-B layer from the full
corrected Tang and Cao table, substrate CoFe2O4 fixed, parabolic dip H0/h = 0.3). They are not experimental and not
global optima. The meshes of the independent check are not self-similar refinements, so no convergence order and no
error bound is given. No COMSOL run and no other independent verification beyond the scikit-fem code named below was
made. No material constant was changed; `wp4/indep.py`, `wp4/reduced.py`, step 1-5 scripts and outputs, `paper/` and
`paper2/manuscript/` are not edited. All new files are named `step6_*`.

## 1. What was run

| task | script (in `code/thermo_inclined/temp_pilot/`) | solves | wall time |
|---|---|---|---|
| 1 Fig. 1(b) data | `step6_fig1b_data.py` | 15 new flat SAFE points (r 1.26-1.30 at 20, 70, 120 C) + 3 control solves at r 1.25 | 8 s |
| 2(a,b) local modes | `step6_localmodes.py` | 186 flat SAFE solves (grid and bisections) | 125 s |
| 2(c) coupled modes with b5 | `step6_cm_extra_mode.py` | 3 points; per point one unchanged `Local` build (41 depths) and two six-mode builds (72 depths each, 3 SAFE solves per depth), about 1,700 flat SAFE solves in all (estimated from the grid sizes, not counted) | 207 s (3 processes) |
| 3 FEM and energy balance | `step6_indep_upper.py` | 9 independent FEM solves (3 points x coarse, fine, finest), 9 SEM solves (`core.solve`) beside them, 3 direct global SEM solves for the energy balance + 3 `core.solve` | 325 s (3 processes), peak 4.7 GB per process (finest mesh) |

A first run of task 2(c) was stopped by me after 24 min: numpy had been imported before `common_t` set single-thread
BLAS, and the three processes fought for the 4 cores. The import order was fixed (no change to the calculation) and the
run repeated; only the repeated run is stored. A one-point test of the same script (20 C, 3 min) came before. Total
compute about 40 min wall including the stopped run and the test. Python 3.13,
numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, scikit-fem 12.0.2 (pinned in `wp4/requirements.txt`). The machine had 4 cores
and 15 GB.

## 2. Task 1: gap curves for Fig. 1(b)

`out/step6_fig1b_gap_curves.csv`: lower-pair gap (k_b1 - k_b2) h at 20, 70, 120 C on r = 1.00-1.30 (Omega0 of x12).
Rows r <= 1.25 are copied from `step3_flat.csv` (source `step3_flat`), r = 1.26-1.30 are new (source `step6_safe`,
same solver and set-up), and one extra row per T is the nearest-approach point of `step4_flatq.csv` (source
`step4_flatq_min`). Control: the r = 1.25 solve reproduces the stored gap to 4e-11.

| T (C) | grid minimum (step 0.01) | nearest approach (step4_flatq) | inside 1.00-1.25 | inside 1.00-1.30 |
|---|---|---|---|---|
| 20 | 0.381826 at r 1.21 | 0.381814 at r 1.208439 | yes | yes |
| 70 | 0.382659 at r 1.24 | 0.382646 at r 1.241792 | yes (close to the end) | yes |
| 120 | 0.384834 at r 1.28 | 0.384833 at r 1.279399 | **no** | yes (interior) |

With the range 1.00-1.30 all three minima are interior. Note: at 20 C a fifth branch becomes trapped between r 1.27
and 1.28 (x12 units); it has the smallest k, so the labels b1, b2 do not change (MAC of b1 and b2 against the previous
r at least 0.99972). `make_figs.py` is not edited; the author decides the figure.

## 3. Task 2: a sixth local trapped branch inside the upper-pair dip

**Naming (2(b)).** b0, b1, ... are the trapped forward branches of the flat guide counted from the largest wavenumber.
At the three upper best points the port guide has five trapped branches, b0-b4 (paper-1 M0-M4); these are the "five
trapped modes" of step 5 (P_all). "b5" is the next branch: not trapped at the port frequency, trapped above its flat
cut-off r = 1.13444, 1.17335, 1.20683 (20, 70, 120 C, `step4_cutoff_log.csv`).

**Count (2(a)).** `out/step6_localmodes.csv`, flat SAFE at the scaled frequency r (1 + d/H):

| T (C) | r | s/lambda0 | count at d/H = 0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30 | b5 trapped for d/H > (scaling rule) | same, thickened-layer mesh | b5 exists over |
|---|---|---|---|---|---|---|
| 20 | 1.030 | 17.8 | 5, 5, 5, 6, 6, 6, 6 | 0.101399 | 0.106510 | 14.5 of 17.8 lambda0 |
| 70 | 1.060 | 18.5 | 5, 5, 5, 6, 6, 6, 6 | 0.106942 | 0.112241 | 14.8 of 18.5 lambda0 |
| 120 | 1.096 | 19.2 | 5, 5, 5, 6, 6, 6, 6 | 0.101120 | 0.105954 | 15.6 of 19.2 lambda0 |

Yes, a sixth local trapped branch exists at the dip centre at all three points. The cut-off depth from the scaling rule
equals r_cut/r - 1 from the stored cut-off (difference below 5e-6). The thickened-layer mesh (what `reduced.Local`
uses inside the dip) switches about 0.005 H later, probably because its truncated substrate is shallower (Ls - d
against Ls in the scaled problem; not tested).
No seventh branch (b6) is trapped anywhere in the dip. At the centre k_b5 h = 7.12, 7.30, 7.55 against k_b4 h = 7.95,
8.12, 8.35.

**Coupled modes with b5 (2(c)).** `out/step6_cm_extra_mode.csv`. The paper-1 model (`reduced.Local`, unchanged) gives
the five port modes; the script adds b5 with Local's own methods on [d_s, H0], d_s = d_c + 0.001 (d_c: six trapped
modes on the thickened-layer mesh). b5 enters with zero amplitude where the depth passes d_s; its amplitude where the
depth falls below d_s again is removed (counted as power outside the trapped port modes). Five-mode check: the same
grid gives P_all of step 5 to 3e-8.

| T (C) | P_SEM | old P_all (5 modes, step 5) | old P_all - SEM | P_6 (with b5) | new P_6 - SEM | P_6 with b5 entering 0.01 H later | |a_b5|^2 at exit |
|---|---|---|---|---|---|---|---|
| 20 | 0.953779 | 0.978990 | +0.02521 | 0.976606 | +0.02283 | 0.976076 (+0.02230) | 2.8e-3 |
| 70 | 0.954057 | 0.982856 | +0.02880 | 0.980756 | +0.02670 | 0.980193 (+0.02614) | 2.4e-3 |
| 120 | 0.955183 | 0.985617 | +0.03043 | 0.984273 | +0.02909 | 0.983714 (+0.02853) | 1.4e-3 |

Adding b5 lowers the coupled-mode partner power by 0.0013-0.0024 (0.0019-0.0029 with the later entry). The
difference to the full solver stays +0.022 to +0.029, so b5 accounts for about a tenth of it or less (4-12 %). The result depends
somewhat on where b5 is started (about 5e-4), because the coupling near cut-off is large (max |C_b5,b3| h about 1.0,
|C_b5,b4| h about 0.8). This test does not identify the rest of the residual; it should not be ascribed to any single
cause (continuum, backward waves, terms O(d'^2) are all left out of the model).

## 4. Task 3: independent FEM and direct energy balance, upper pair

**Independent FEM.** `out/step6_indep_upper.txt/.csv`. `wp4/indep.py` unchanged; set-B layer at T in memory via
`step3_indep.set_layer` (unchanged); incident b3, partner b4; meshes coarse (hx 0.17 h, 4/7/4 rows) and fine (hx
0.12 h, 6/10/6), the same as for the lower pair; extra, not asked: paper-1 finest (hx 0.085 h, 7/10/5).

| point | mesh | SEM | FEM | SEM - FEM | port k rel. diff | FEM recip. defect |
|---|---|---|---|---|---|---|
| 20 C best (r 1.030, s 17.8) | coarse | 0.953779 | 0.950892 | **+2.89e-3** | 2.2e-3 | 4.5e-4 |
| | fine | | 0.954041 | −2.62e-4 | 2.7e-4 | 6.2e-4 |
| | finest (extra) | | 0.953880 | −1.02e-4 | 4.7e-5 | 2.2e-4 |
| 120 C best (r 1.096, s 19.2) | coarse | 0.955183 | 0.950837 | **+4.35e-3** | 2.5e-3 | 3.3e-4 |
| | fine | | 0.954964 | +2.18e-4 | 3.2e-4 | 2.7e-4 |
| | finest (extra) | | 0.955155 | +2.79e-5 | 5.4e-5 | 2.6e-5 |
| 20 C paper-1 point (control, r 1.029413, s 17.875152) | coarse | 0.953810 | 0.950408 | +3.40e-3 | 2.2e-3 | 4.5e-4 |
| | fine | | 0.953733 | +7.68e-5 | 2.7e-4 | 2.0e-4 |
| | finest (extra) | | 0.953972 | −1.62e-4 | 4.7e-5 | 1.9e-4 |

For comparison, lower pair (`step3_indep.csv`, written there as FEM - SEM; here as SEM - FEM): coarse −1.15e-3 (20 C
reference) and −1.61e-3 (120 C best), fine −5.47e-4 and −2.64e-4; port k rel. diff 6.0e-4/6.9e-4 coarse, 6.8e-5/7.9e-5
fine.

Plainly: on the **coarse** mesh the upper-pair difference is larger than for the lower pair (+2.9e-3 to +4.4e-3 against
−1.2e-3 to −1.6e-3, opposite sign) and so is the port wavenumber error (2.2e-3 to 2.5e-3 against 6e-4 to 7e-4). On
the coarse mesh the FEM also leaves 5.7e-3 to 6.3e-3 in b3 against 1.8e-4 to 7.0e-4 in the SEM. On the **fine** mesh
the upper-pair differences (7.7e-5 to 2.6e-4) are of the same size as or smaller than the lower-pair ones (2.6e-4,
5.5e-4), and on the extra finest mesh 2.8e-5 to 1.6e-4. The partner-power difference 120 C best minus 20 C best is
+0.00140 in the SEM, −0.00006 (coarse), +0.00092 (fine) and +0.00128 (finest) in the FEM; the size of this temperature
effect (1.4e-3) is comparable with the coarse-mesh difference, so only the fine and finest meshes resolve it. The FEM
power outside the trapped modes is within 3e-4 of the SEM value on the fine mesh and within 1.6e-4 on finest.

**Direct energy balance.** `out/step6_energy_upper.txt/.csv`. Global solve (fe2d.Dip2D + fe2d.scatter, same scan
mesh), incident b3, fractions of the incident flux:

| T (C) | partner b4 | same b3 | other trapped (b0-b2) | reflected | PML absorbed | non-guided end flux | outside (direct) | outside (1 − guided) | closure in − out − absorbed | partner, core.solve |
|---|---|---|---|---|---|---|---|---|---|---|
| 20 | 0.95377865 | 7.0e-4 | 0.01838 | 3.1e-7 | 0.000584 | 0.026556 | 0.027140 | 0.027140 | +3.3e-15 | 0.95377866 |
| 70 | 0.95406766 | 4.3e-4 | 0.01510 | 1.1e-7 | 0.000615 | 0.029787 | 0.030402 | 0.030402 | −2.7e-14 | 0.95405677 |
| 120 | 0.95518251 | 1.8e-4 | 0.01363 | 2.6e-7 | 0.000593 | 0.030421 | 0.031014 | 0.031014 | −1.3e-14 | 0.95518252 |

The flux balance closes to 2.7e-14 or better; the power outside the trapped modes computed directly (PML absorption
plus non-guided end flux) equals 1 − (guided transmitted + reflected) to the digits shown. About 2 % of it is absorbed
in the PML, the rest leaves through the end planes as non-guided flux. At 70 C the global-solve partner power differs
from `core.solve` by +1.1e-5 (at 20 and 120 C by 1e-8); the same kind of difference was traced in docs/28 to the number
of elements across the dip in the two meshes, but that was not checked here for s/lambda0 = 18.5. This is a
bookkeeping check inside one discretisation, not an independent check.

## 5. Suggested replacement sentences (not edits to the manuscript)

**sec4_verification.tex, item "The upper pair has no independent finite-element check and no direct energy balance.
Only its reciprocity is checked." (line 24), suggested replacement, moved into the checked part of Section 4:**

> For the upper pair the independent finite-element code was run at the 20 °C and 120 °C best points and at the
> paper-1 upper point, on the same two meshes as for the lower pair. On the finer mesh the full solution minus the
> independent value is −2.6×10⁻⁴, +2.2×10⁻⁴ and +7.7×10⁻⁵. On the coarser mesh it is +2.9×10⁻³, +4.4×10⁻³ and
> +3.4×10⁻³, larger than for the lower pair, with a port wavenumber difference of about 2×10⁻³. The meshes are not
> self-similar, so no order of convergence and no error bound is given. A direct flux balance at the three upper best
> points closes to within 3×10⁻¹⁴; the power outside the trapped modes is 0.027–0.031, and about 2 % of it is absorbed
> in the absorbing layer.

Optional extra sentence, if the author wants to mention the third mesh: "On the finest paper-1 mesh the difference is
between −1.6×10⁻⁴ and +2.8×10⁻⁵."

**sec4_verification.tex, new item for "What is not independently checked":**

> The upper pair at 70 °C has no independent finite-element check; the temperature change of the upper partner power
> (1.4×10⁻³ from 20 to 120 °C) is smaller than the coarse-mesh difference and is resolved only on the finer mesh.

**sec6_conclusions.tex, Limits, replace "The upper pair has no independent finite-element check." by:**

> For the upper pair the independent check covers two temperatures and agrees within 3×10⁻⁴ on the finer mesh only;
> on the coarser mesh the difference is up to 4.4×10⁻³.

**For E1 (sec3_method.tex line 56 and sec5_results.tex line 37), a definition of the retained set:**

> The retained set is defined by the trapped modes of the flat ports: four for the lower pair and five ($M_0$–$M_4$)
> for the upper pair. Inside the upper-pair dip a sixth branch becomes trapped where $d/H$ exceeds about $0.10$, over
> about four fifths of the dip length. Adding it to the coupled-mode model lowers the predicted partner power by only
> $0.001$–$0.002$; the difference to the full solution stays $+0.023$ to $+0.029$, and its cause is not identified.

**For A1 (Fig. 1(b)):** if the plotted range is extended to r = 1.30 with `out/step6_fig1b_gap_curves.csv`, the caption
can say "The minimum of each curve (nearest approach of $M_1$ and $M_2$) lies inside the plotted range." If the range
stays 1.00-1.25, the caption should say that the 120 °C minimum lies at $r=1.279$, outside the plotted range.

## 6. Files

New: `code/thermo_inclined/temp_pilot/step6_fig1b_data.py`, `step6_localmodes.py`, `step6_cm_extra_mode.py`,
`step6_indep_upper.py`; outputs in `out/`: `step6_fig1b_gap_curves.csv`, `step6_fig1b_report.txt`,
`step6_localmodes.csv`, `step6_localmodes_report.txt`, `step6_cm_extra_mode.csv`, `step6_cm_extra_mode_report.txt`,
`step6_indep_upper.csv`, `step6_indep_upper.txt`, `step6_energy_upper.csv`, `step6_energy_upper.txt`. Run each from
that folder with `python3 <script>`. No earlier file was overwritten or deleted; no PDF or build file is committed.
