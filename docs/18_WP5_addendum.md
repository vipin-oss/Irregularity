# WP5 addendum: physical consistency of the thermal results

Date: 2026-12-14. Branch `wp1-solver-validation`. Code and data: `code/thermo_inclined/wp5_addendum/`. All WP1-WP5 code and outputs are unchanged (SHA-256). WP5 report (docs/17) is kept as written; **this note limits its conclusions.** No manuscript change, no experimental validation.
Dataset `PZT4_CLEVITE` on CoFe2O4, gamma = 45 deg, H0/h = 0.3, sharp parabola.

## 0. Which conclusions survive

| WP5 statement | status |
|---|---|
| Thermal corrections stay small near the strongest conversion points | **Withdrawn for real heating or cooling.** It holds only for the terms WP5 modelled. Temperature dependence of the constants was missing and can change partner power at a fixed width by up to 0.4. |
| Prestress moves maxima by 0.4-0.8 % in width | Order of magnitude survives. The number depends on the static electric condition: 0.4-0.8 % (screened), 0.5-0.9 % (ideal open surface). |
| Uniform prestress is adequate | **Survives.** The curved-interface correction is at most 4e-4 in ds/s and 2.4e-4 in power. |
| A complex-k correction alone is not enough | Survives. |
| Isentropic coupling and conduction are small | Survives for those terms alone (assumed constants). |
| Heat laws cannot be discriminated | Survives; no discrimination is claimed. |
| A full 2D dynamic thermal solver is not needed | Survives: the large uncertainty is in material data, which such a solver would not remove. |

## 1. Static equilibrium on the curved interface

**Compatibility of uniform s0.** With s0 in the layer and zero in the substrate, the traction jumps on the interface by s0 |d'| / sqrt(1 + d'^2). The largest value relative to s0 is 0.165 (x12 max1), 0.197 (x34 max1), 0.074 (liu075 max1), 0.056 (x12 max2), 0.112 (strongest point). So uniform s0 is not an equilibrium field.

**Equilibrium solve** (`static.py`): coupled u1, u2, u3, phi, psi, generalized plane strain, uniform dT, free surface with zero traction, D2 and B2, continuity at the interface, stress split as substrate free expansion plus a correction. Checks: flat layer reproduced to 1e-14; interface traction jump of the computed field at most 1.1e-5 s0 away from the dip edges; mesh refinement 7e-10, domain size 2.7e-3 s0 (x12 max1).

**Result** (`out/static.txt`): at mid-thickness sigma11 differs from the flat value by at most 3-8 %. At the interface |sigma22| reaches 0.05-0.17 s0 and |sigma12| 0.02-0.10 s0 in the layer. The substrate, stress-free in the flat state, carries up to about 0.2 s0 next to the dip.

**A second finding: the flat value itself.** WP5 used `thermal_prestress`, which assumes E = H = 0. The wave problem uses an open surface (D2 = B2 = 0). Flat-layer sigma11 for dT = +100 K (`out/bc_split.txt`):

| static condition | set A | set B (assumed p3) |
|---|---|---|
| E = 0, H = 0 (used in WP5) | 80.18 MPa | 80.18 MPa |
| D2 = 0, H = 0 | 101.09 | 121.51 |
| E = 0, B2 = 0 | 80.74 | 80.74 |
| D2 = 0, B2 = 0 | 102.02 | 122.44 |

The electric condition decides it. Under slow heating, leakage or electrodes would screen the charge (E = 0 limit); an ideally insulating open surface gives D2 = 0. Neither is established for a real specimen. Shifts scale nearly linearly with s0.

## 2. Effect on the conversion results

2D solver, initial-stress term sigma0_ab(x1, x2) in every element (`waves.py`; with a uniform field it reproduces the constant-operator solver to 1.5e-14). Three variants: **uniform80** = WP5 reference, **uniformC** = coupled flat value (102 MPa, set A), **field** = equilibrium field (102 MPa). dT = +100 K. ds/s = relative shift of the width of the extremum; dP = change of partner power at the optimum.

| case, extremum | ds/s uniform80 | ds/s uniformC | ds/s field | dP uniform80 | dP uniformC | dP field |
|---|---|---|---|---|---|---|
| x12 max1 | +5.44e-3 | +6.93e-3 | +6.72e-3 | +2.77e-3 | +3.51e-3 | +3.61e-3 |
| x12 min1 | +5.51e-3 | +7.02e-3 | +6.88e-3 | -6e-6 | -7e-6 | -7e-6 |
| x12 max2 | +5.60e-3 | +7.12e-3 | +7.03e-3 | +2.47e-3 | +3.14e-3 | +3.37e-3 |
| x34 max1 | +4.45e-3 | +5.66e-3 | +5.25e-3 | +3.47e-3 | +4.38e-3 | +4.58e-3 |
| x34 min1 | +6.62e-3 | +8.41e-3 | +8.17e-3 | +5.0e-4 | +6.3e-4 | +6.4e-4 |
| x34 max2 | +7.33e-3 | +9.30e-3 | +9.11e-3 | -1.54e-3 | -1.96e-3 | -1.84e-3 |
| liu075 max1 | +4.36e-3 | +5.55e-3 | +5.41e-3 | -2.86e-3 | -3.65e-3 | -3.46e-3 |
| liu075 min1 | +5.96e-3 | +7.53e-3 | +7.43e-3 | -2e-5 | -2e-5 | -2e-5 |
| liu075 max2 | +4.21e-3 | +5.35e-3 | +5.28e-3 | -2.77e-3 | -3.51e-3 | -3.44e-3 |
| strongest (0.9876) | +6.17e-3 | +7.86e-3 | +7.62e-3 | -1.0e-4 | -1.3e-4 | -9e-5 |

- uniform80 reproduces the WP5 2D runs (for example x12 max1: 5.443e-3 vs 5.445e-3).
- field minus uniformC: at most 4.1e-4 in ds/s (at most 8 % of the shift).
- At fixed mid-slope width, dP is +0.0122 / +0.0155 / +0.0152 (x12), +0.0122 / +0.0155 / +0.0150 (x34), +0.0074 / +0.0094 / +0.0093 (liu075). Phases change by at most 0.029 rad.
- dT = -100 K (x12) is nearly the mirror image (`out/shifts_x12_m100.txt`).
- The static stress has a long tail. The table uses modal ports 3 h from the dip. Moving them to 25 h changes "field minus uniformC" at fixed width from 1.0e-4 to 1.6e-4 (x12) and 2.2e-4 to 2.5e-4 (x34) (`out/margin_check.txt`).

**Still not a complete prestressed-state theory.** Only the initial-stress term is included. The static strain also changes geometry and density, and acts on the moduli through third-order constants. These are of the same order (strain about 1e-3) and no third-order constants were sourced. The prestress numbers are therefore indicative in size, not predictions.

## 3. Temperature dependence of the constants

**Sources.**
- PZT-4: L. Tang and W. Cao, "Temperature dependence of self-consistent full matrix material constants of lead zirconate titanate ceramics", Appl. Phys. Lett. 106, 052902 (2015), doi 10.1063/1.4907412 ([open copy](https://pmc.ncbi.nlm.nih.gov/articles/PMC4320151/)). Table I, 20-120 C.
- PZT ceramics, other samples: R. G. Sabat et al., Proc. SPIE 6170, 61700A (2006), doi 10.1117/12.649784. Abstract only was read; it reports non-monotonic s11, s12 for some PZTs, so trends are not universal.
- CoFe2O4: **no usable temperature coefficients found** in my searches. An [abstract on Co-Zn ferrites](https://www.sciencedirect.com/science/article/abs/pii/0022508879901486) reports a non-monotonic Young's modulus. No coefficient was assumed.

**Scenario** (not a prediction): multiply our PZT-4 constants by the Tang-Cao ratios 120 C / 20 C: c11 +3.8 %, c12 +1.7 %, c13 +1.7 %, c33 +4.3 %, c44 +7.6 %, e15 +10.6 %, e31 +7.8 %, e33 +13.9 %, eps11 +31 %, eps33 +26 %. Substrate unchanged. Fixed physical frequency and geometry, no prestress added.

| case | partner power, reference | at the same width | largest value found within 5 lambda0 of the old width |
|---|---|---|---|
| x12 max1 | 0.850 | 0.811 | 0.962 at s/lambda0 9.03 (was 6.66) |
| x34 max1 | 0.817 | 0.476 | 0.619 at 10.04 (was 6.76) |
| liu075 max1 | 0.884 | 0.493 | 0.494 at 11.55 (was 12.05) |
| strongest | 0.988 | 0.801 | 0.916 at 13.06 (was 9.91) |

Limits of this transfer: a different specimen, whose room-temperature constants differ from ours (for example e15 = 11.3 vs 12.7 C/m2); ratios only; not a global search over width.

**Parameterised sensitivity** (central differences for +-1 %, no temperature law; `out/tempdep_*.txt`). Largest magnitude over x12, x34, liu075:

| group changed by 1 % | change of power at fixed width | shift of width ds/s |
|---|---|---|
| layer, all elastic | 0.040 | 3.0 % |
| layer, piezoelectric | 0.035 | 3.0 % |
| layer, dielectric | 0.017 | 1.5 % |
| layer, c44 alone | 0.010 | 0.9 % |
| substrate, all elastic | 0.011 | 0.3 % |
| substrate, piezomagnetic | 0.001 | 0.02 % |
| substrate, permeability | 0.0005 | 0.01 % |

At the strongest point the value barely changes (below 1e-3 per 1 %) but the optimal width moves by up to 3.6 % per 1 %.

A 1 % change of the layer constants over 100 K (a coefficient of only 1e-4 /K) already outweighs the whole prestress effect.

**This matters beyond temperature.** The quantitative conversion values depend on the constants: up to 0.04 in power per 1 %. Published PZT-4 sets differ by much more than 1 %. Every conversion percentage must be quoted together with its dataset.

## 4. Audit of the complex-symmetric formulation (`audit.py`, `out/audit.txt`)

Flat guide, x12 frequency, Fourier, set A, h = 1 um and 100 nm.
- Discrete matrices: K11 = K11^T, K12 = K21^T, K0 = K0^T to 2e-16.
- Unconjugated biorthogonality J(m, n) = 0 for different modes: 1e-14 to 6e-13.
- Physical flux used: P = (Omega/2) Im(W^H F) over all six fields (mechanical, electric, magnetic, and heat flux x theta/T0). Balance 2 Im k P = int K |grad theta|^2 / (2 T0): holds to 1e-10 (incident mode) and 2e-6 (partner).
- |J(-m, m) / (4i P / Omega)| = 1 to 5e-8; its phase (up to 0.003 rad) depends on the eigenvector phase.
- **The two are different things.** J is a bilinear (not sesquilinear) normalisation. It is not a flux. With loss, modes are not flux-orthogonal: the conjugated cross flux |P12|/sqrt(P1 P2) is 2.8e-6 (1 um) and 1.4e-5 (100 nm), against 2e-12 without heat.

Consequences for dissipative conversion: |t_mn|^2 is not strictly a power-conversion efficiency. Modal powers decay as exp(-2 Im k x), so the value depends on the reference planes, and total power has an interference term of relative size |P12|/sqrt(P1 P2). Here both are negligible. They would not be for strong damping. The 2D scattering solver contains no dissipation, so no dissipative scattering result has been verified.

## 5. x34: reduced model against the 2D solver

Quote the 2D values. For uniform 80.18 MPa, dT = +100 K (WP5 runs):

| quantity | reduced model (P2) | 2D solver | discrepancy |
|---|---|---|---|
| heat-off max1 value | 0.866 | 0.817 | +0.049 |
| ds/s max1 | 4.98e-3 | 4.55e-3 | +10 % |
| dP max1 | 2.10e-3 | 3.48e-3 | -40 % |
| ds/s min1 | 6.76e-3 | 6.65e-3 | +2 % |
| dP max2 | -1.64e-3 | -1.61e-3 | +2 % |
| dP mid width | 1.29e-2 | 1.22e-2 | +6 % |

The reduced model is not reliable for the x34 max1 value shift. All x34 numbers in section 2 are from the 2D solver.

## 6. Heat laws

Fourier, LS, DPL and MGT were compared only through the change of k in the reduced model. Their differences (at most 1.1e-5 in ds/s, 3.5e-5 in power) are far below the model error and the uncertainty from material data. Constants and relaxation times are assumed. **No claim of heat-law discrimination is supported**, and none should appear in a manuscript.

## 7. Is the remaining uncertainty acceptable for a conversion paper?

My recommendation, for review:
- **Yes**, for a paper on conservative multimode conversion that states its results at reference temperature with the dataset named, and treats thermal effects at most as a short, clearly labelled sensitivity statement.
- **No**, for any paper claiming thermal tunability, predicted thermal shifts, or robustness to temperature.
- The paper should include a material-constant sensitivity table (section 3). It is a stronger and better supported message than the heat-law comparison.

## 8. Open questions for GPT / author

1. Drop the heat-law comparison from the manuscript and keep only the sensitivity table?
2. Which static electric condition matches the intended device (open or electroded)?
3. Is a measured or manufacturer dataset for the actual PZT-4 and CoFe2O4 available? Without it the percentages remain dataset-specific.
4. Should the heat-off conversion results be repeated with a second published PZT-4 set as a robustness check?

## 9. Reproduce

`code/thermo_inclined/wp5_addendum/README.md`.
