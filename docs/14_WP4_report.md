# WP4 report: fine dip-width scans, mechanism of mode conversion, independent verification

Branch `wp1-solver-validation`. Code and outputs: `code/thermo_inclined/wp4/` (paths below are relative to it).
Data set of every number: layer PZT4_CLEVITE, substrate CoFe2O4, γ = 45°, heat off, ΔT = 0. Lengths in units of h.
`s` is the full dip width; `s/λ` uses λ = h/k̃ of the incident mode (WP3 convention). "x12", "x34", "liu075",
"liu10", "iso05" are the WP3 frequencies. No manuscript text was written; no thermal coupling was added.

## 1. Executive summary

1. Largest verified conversion into one partner mode: **0.884 (liu075, b1→b2, H0 = 0.3, s/λ = 12)**.
   Others: x12 0.849 (s/λ 6.75), x34 0.817 (s/λ 6.75), x34 at H0 = 0.1 0.745 (s/λ 17).
2. Largest departure from the incident mode: x34, H0 = 0.3, s/λ = 6.75, only 0.010 stays in b3.
3. Conversion is strongly non-monotonic in the width, with near-zero minima.
4. A coupled-mode model **derived** from the discretized equations (no fitting) reproduces the full solution.
   Two modes suffice for x12; x34 at H0 = 0.3 needs a third mode (b2) and two modes fail there.
5. For wide dips the conversion is controlled by the **two slope jumps of the truncated parabola**: rounding the
   edges strongly reduces it (x12 at moderate rounding; x34 needs stronger rounding). This is the most important
   finding for the manuscript.
6. A second FEM implementation agrees at 13 dip points to ≤ 0.008 in power on its finer mesh (≤ 0.0032 at the maxima).
7. Several WP3 statements have to be corrected (section 7.5).

## 2. Starting state

Remote `wp1-solver-validation` HEAD `cbb4fb7`; `main` at `0ac54fb`. Python 3.13, numpy 2.5.3, scipy 1.18.1,
scikit-fem 12.0.2 (independent solver only). `requirements.txt` in the WP4 folder.

## 3. WP3 regression (WP4-A)

- All five `wp3/run_scatter.py` cases rerun in a scratch copy: power fractions agree with the committed CSV files
  to ≤ 4.3e-13, phases to ≤ 1.1e-11 rad (`out/regression_wp3.txt`, `regress_wp3.py`).
- `gamma_crossings.py`: branch tracks byte-identical; the text output differs only in one round-off digit
  (0 vs 1.7e-16). `check_gamma0.py`: differences at the 1e-13 level only.
- All 168 files that existed under `code/` are unchanged (sha256, `out/preservation.txt`).

## 4. Methods

**Production solver (`core.py`).** WP3 physics, vertical mesh type and modal radiation condition (imported from
`wp3/fe2d.py`); each x1 element column is condensed, columns are chained, and only half the dip is computed
(mirror symmetry). Scan mesh: p = 5, 2 layer / 4 substrate / 3 PML elements, Ls = 3, Lp = 2, β = 3, 2 elements per h.
It reproduces the WP3 numbers to < 2e-5 on the WP3 mesh (`test_wp4.py`).

**Scans (`scan.py`).** s/λ from 2 to 100: initial step 1 (to 30) and 2.5 (above), bisected down to 0.25 where power or
phase is not linear. 1400 (case, width) points. Raw data `out/scan/*.csv` (all incident modes, complex amplitudes,
phases referred to x1 = 0 with flat-guide wavenumbers); per-width diagnostics and partner-minus-same phase
`out/scan_diagnostics.csv`. Largest reciprocity defect 7.8e-6; radiated power never below −6.4e-6.

**Coupled-mode model (`reduced.py`).** Projection of the mapped semi-discrete equations on local modes with the
reciprocity form gives `da/dt = i (s/2) K(d) a + (dd/dt) C(d) a`, t = 2x1/s, d = H0(1 − t²). K and C depend only on
the local depth; the width enters only the phase. Neglected: backward waves, continuum, O(d'²). Numerical check:
C is antisymmetric to ≤ 1.7e-6.

## 5. Width scans (WP4-B)

Partner-mode maxima over 2 ≤ s/λ ≤ 100 (`out/scan/`, figures 1 and 2):

| case (incident → partner) | H0 = 0.1: max at s/λ | H0 = 0.3: max at s/λ | largest radiated (H0 = 0.3) |
|---|---|---|---|
| x12 (b1→b2) | 0.345 at 11 | 0.849 at 6.75 | 0.050 |
| x34 (b3→b4) | 0.745 at 17 | 0.817 at 6.75 | 0.260 |
| liu075 (b1→b2) | 0.063 at 8.5 | 0.884 at 12 | 0.021 |
| liu10 (b2→b1) | 0.092 at 7.5 | 0.291 at 5.25 | 0.056 |
| iso05 (b1→b0) | 0.0001 | 0.0008 | 0.027 |

- x12, H0 = 0.3: successive maxima 0.85, 0.60, 0.43, 0.32, 0.24, 0.18, 0.14, 0.11.
- x34, H0 = 0.3: conversion into b4 is still 0.60 near s/λ = 99; b2 receives up to about 0.64 near s/λ = 22.
- Total reflected trapped-mode power stays below 1e-4.
- Narrow peaks: the continuous coupled-mode curves (step 0.1) show no maximum that the adaptive sampling missed
  for s/λ ≥ 14. Below that the model is less accurate (x34: up to 0.06 in the partner power and 0.18 in the
  same-mode power, at the smallest widths) and is not an independent check.
  Widths below 2 were not scanned.

## 6. Reduced-model comparison (figure 3)

Largest |model − full| for the partner power over s/λ ≥ 14 (all sampled widths in brackets for the full-basis model):

| case, H0 = 0.3 | two modes | all trapped modes |
|---|---|---|
| x12 | 0.003 | 0.003 (0.008) |
| liu10 | 0.002 | 0.003 (0.013) |
| liu075 | 0.011 | 0.012 (0.015) |
| x34 | **0.71 (fails)** | 0.004 (0.061) |

## 7. Physical interpretation (WP4-C)

### 7.1 Where the dip takes the local operating point
A flat guide of thickness 1 + d at Ω equals thickness 1 at Ω(1 + d). Avoided crossings sit at Ω ≈ 5.45 (1–2) and
7.59 (3–4). x12 and x34 **start at** their crossing at the dip edges and move away; they do not pass through it twice.
liu075 (Ω = 4.49) reaches 5.84 at H0 = 0.3 and passes the 1–2 crossing going in and coming out (d ≈ 0.21);
at H0 = 0.1 it does not reach it. Local wavenumbers and couplings: figure 4, `out/mechanism.txt`.

### 7.2 Coherent interference
Supported. (i) A unitary two-mode phase-coherent model reproduces nodes and maxima. (ii) The period predicted from
the local spectrum alone, 2πk̃/∫0^1 |Δk| dt, is approached by the observed peak spacing as the dip widens:

| case | predicted period (s/λ) | observed spacing, first → last |
|---|---|---|
| x12, H0 0.3 | 12.02 | 13.2 → 12.3 |
| x12, H0 0.1 | 17.42 | 20.8 → 17.7 |
| x34, H0 0.1 | 28.9 | 32.6 → 31.3 |
| liu10, H0 0.3 | 8.85 | 9.6 → 8.9 |

x34 at H0 = 0.3 is a three-mode problem and has no single period.

### 7.3 Edge mechanism
For a slope jump d' = ±4H0/s at each edge, leading-order integration by parts gives a partner amplitude
|a| ≤ 2 |C(0)| 4H0 / (s Δk(0)), i.e. a power envelope ∝ 1/(s/λ)². With no fitted parameter (figure 5):
x34 H0 0.1 at s/λ ≈ 81: estimate 0.26, computed 0.255; x12 H0 0.1 at 86: 0.0125 vs 0.013;
x12 H0 0.3 at 95: 0.092 vs 0.112. It is asymptotic and does not apply at small widths, to liu075 (interior
passages dominate) or to x34 at H0 = 0.3 for s/λ ≤ 100.

The direct test is in section 10: rounding the edges removes much of the wide-dip conversion.

### 7.4 Landau–Zener–Stückelberg
Not claimed. The interference is between contributions accumulated on the two symmetric halves of the dip, but the
Landau–Zener formula does not apply: x12 and x34 start at the minimum of Δk (no passage through), the couplings
are broad in d, and in liu075 Δk(edge)/Δk(min) is only 1.9. "Edge-to-edge interference" (wide x12, x34) and
"Stückelberg-like" (liu075, qualitatively) are as far as the evidence goes.

### 7.5 Corrections to WP3
1. "Up to 92 % leaves the incident mode, almost all into the partner": not right for x34 at H0 = 0.3, where b2 and
   b1 take large shares. The departure can reach 99 %.
2. "s/λ = 100 brings conversion below 1 %" (x12, liu075): for x12, H0 = 0.3, s/λ = 100 happens to be next to a
   node; at s/λ = 95 the conversion is 0.11. Width 100 is not a general adiabaticity threshold.
3. "The wave passes the crossing twice" holds for liu075 (H0 = 0.3), not for x12 and x34.
4. Reflection is up to about 7e-5 at small widths (WP3: ≤ 7.4e-6 at its sampled points). Still negligible.

## 8. Numerical convergence and uncertainty (WP4-D)

`converge.py`, `out/conv/`: at the maximum, a minimum and an intermediate width of x12 and x34 (both depths) and
liu075 (H0 = 0.3): p = 6 and 7, x1 mesh, layer and substrate elements, substrate depth 4.5 and 6, PML thickness,
elements and strength (β 1.5, 6), margin 2.5, and a combined reference mesh.

| case | largest change in any outgoing channel | largest phase change (rad) | max-position shift in s/λ |
|---|---|---|---|
| x12 | 1.1e-4 | 3e-4 | 0.001 |
| x34 H0 0.3 | 1.2e-3 | 5e-3 | 0.001 |
| x34 H0 0.1 | 1.9e-3 | 4e-3 | 0.017 |

PML and depth variations are ≤ 6e-4 throughout. The largest changes come from polynomial order (x34).
liu075: ≤ 3e-5 in the reference comparison (`out/conv/liu075_H0.3.txt`).

**Stated uncertainty:** about ±0.002 in power for x34, better than ±0.001 for the other cases. Quote conversions to
two or three digits. This is numerical uncertainty only, not material uncertainty.

**Radiation.** "Radiated" in the scans is inferred as 1 − guided. It was also evaluated from fluxes (PML absorption
plus non-guided flux through the end planes) for 8 points; the two agree to the 5 printed decimals
(`out/radiation.txt`, `out/radiation_scanmesh.txt`). Most of it leaves through the end planes, not into the PML
inside the dip domain. The two evaluations share the same discrete solution.

**Near-cut-off modes.** Results with a near-cut-off mode as the *incident* mode (b3 of x12) are still not used.

## 9. Independent solver (WP4-F)

`indep.py`: constants typed in again, own Bond-matrix rotation and Voigt weak form, assembly by scikit-fem, cubic
triangles with quadratic geometry, its own substrate depth (4) and cubic PML (thickness 2.5), radiation condition
from discrete Floquet modes of one flat column, no mirror symmetry. It takes from the production side only the
wavenumbers used to identify the same modes.

Points: flat guides (2), x12 H0 0.3 at s/λ 5, 6.75, 8, 14, 20; x34 H0 0.3 at 5, 6.75, 8, 14, 20; x34 H0 0.1 at 17, 20;
liu075 H0 0.3 at 12 (`out/independent*.txt/.csv`). Finer mesh: largest power difference 0.0078 (x34 b3, s/λ 14),
0.0032 at the maxima; phase differences ≤ 0.032 rad for channels with power > 0.05. Differences fall by roughly a
factor of 5 or more from the coarse to the fine mesh. Reflection (both ≤ 2e-6) and radiation agree closely.

Limits: same author and same language as the production solver; no COMSOL or other commercial code; not an
experimental validation.

## 10. Edge residual and smoothed-edge sensitivity (WP4-E)

`edge.py`, `out/edge.txt`, figure 6.

**Original parabola (primary geometry).** Geometric mesh refinement toward the edges (4 levels, ratio 0.35), p = 5, 7:
- The pointwise traction/D/B jump within 0.25h of an edge neither falls nor grows (about 0.10 for x12, 0.05 for x34,
  relative to max |J|).
- Away from the edges it falls with p (x12 1.7e-2 → 9e-4; x34 4.2e-2 → 1.7e-3). The integrated L2 residual falls
  with p and levels off under edge refinement.
- The S-matrix changes by ≤ 4e-5.

A bounded jump that does not respond to h-refinement is consistent with the slope discontinuity of the interface.
The corner singularity exponent has **not** been derived, so this is not a proof.

**Separate sensitivity study: C1-rounded edges** (quadratic blend, half-width f·s/2; the support grows beyond s/2).
The near-edge residual drops to the level found elsewhere. The conversion changes at wide dips:

| x12, H0 0.3: partner power | f = 0 | 0.05 | 0.15 | 0.3 |
|---|---|---|---|---|
| s/λ 6.75 | 0.849 | 0.849 | 0.845 | 0.815 |
| s/λ 45 | 0.320 | 0.308 | 0.214 | 0.015 |
| s/λ 95 | 0.112 | 0.093 | 0.011 | 0.000 |

| x34, H0 0.3: partner power | f = 0 | 0.05 | 0.15 | 0.3 | 0.5 |
|---|---|---|---|---|---|
| s/λ 6.75 | 0.817 | 0.817 | 0.816 | 0.798 | 0.635 |
| s/λ 45 | 0.182 | 0.174 | 0.104 | 0.017 | 0.101 |
| s/λ 57.75 | 0.451 | 0.434 | 0.281 | 0.002 | 0.003 |
| s/λ 95 | 0.269 | 0.276 | 0.314 | 0.061 | 0.013 |

So short-dip conversion is robust to mild rounding, while long-dip conversion depends strongly on how sharp the
edges are. x34 has a smaller Δk and therefore needs longer rounding: at f = 0.15, s/λ = 95 it still converts 0.31.
Rounding also changes the interference phase, so the effect is not monotonic in f at every width. These runs use a
different geometry from the manuscript and only five values of f.

A bug in the first version of this study (a zero-width element in some smoothed meshes) was found through an
implausible value and fixed before the numbers above were produced.

## 11. Not done, and remaining limitations

- WP4-G (frequency, depth, inclination studies) was not carried out.
- The coupled-mode model has no continuum modes, so it does not predict radiation.
- Heat is not in the scattering solver. Thermal constants remain assumed (docs/12).
- No literature/novelty check was made for the edge or interference interpretation.
- ΔT = 0; only γ = 45°; five frequencies.

## 12. Figures and data

| item | path |
|---|---|
| Fig. 1 partner conversion vs width | `figs/fig1_partner_conversion.pdf/.png` |
| Fig. 2 full transmitted distribution | `figs/fig2_power_distribution.*` |
| Fig. 3 full vs coupled-mode | `figs/fig3_reduced_model.*` |
| Fig. 4 local wavenumbers and coupling | `figs/fig4_local_spectrum_coupling.*` |
| Fig. 5 edge envelope | `figs/fig5_edge_envelope.*` |
| Fig. 6 rounded edges | `figs/fig6_smoothed_edges.*` |
| scans / mechanism / convergence | `out/scan/`, `out/mech/`, `out/conv/` |
| independent / radiation / edge | `out/independent*`, `out/radiation*`, `out/edge.*` |

## 13. Recommendation for the thermal stage

A full thermal 2-D scattering solver does not look justified yet. With the WP3 damping ratios (δ of order 1e-7 at
h = 1 µm, assumed constants) the extra decay over 100h is of order 1e-4, far below the effects above. That is an
estimate, not a result: the first step should be to add Im k_n(d) to the coupled-mode model and check it, and to
repeat this for h = 10–100 nm, where damping is larger. Settle the edge-geometry question before that.

## 14. Questions for GPT review

1. Should the paper keep the sharp-edged parabola as the model and present long-dip conversion as an edge effect,
   or present sharp and rounded edges side by side?
2. Is the in-house independent solver enough, or is a COMSOL comparison required?
3. Is a frequency scan around x12/x34 needed before writing (tunability of the nodes)?
4. Is the perturbative thermal estimate in section 13 an acceptable next work package?
