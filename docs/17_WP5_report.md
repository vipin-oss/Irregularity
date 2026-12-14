# WP5 report: perturbative thermal sensitivity of the mode conversion

Date: 2026-12-14. Branch `wp1-solver-validation`. Code and data: `code/thermo_inclined/wp5/`. WP1-WP4 files are unchanged (SHA-256 check of 264 files).
Dataset `PZT4_CLEVITE` on CoFe2O4, gamma = 45 deg, parabolic dip, H0/h = 0.3. **All thermal constants are assumed, not verified.** No experimental data. No manuscript change.

## 0. Main answers

1. For the parameters tested, thermal corrections stay small, also at the strongest conversion point.
2. The largest effect modelled is static thermal prestress (uniform dT = 100 K): widths of maxima/nodes move by 0.4-0.8 %, maximum values by at most 0.0037, partner power at a fixed mid-slope width by up to 0.013, phases by at most 0.023 rad.
3. The isentropic (adiabatic) part of thermoelasticity moves widths by at most 0.035 % and values by at most 5e-4. Heat conduction adds attenuation; differences between heat laws are smaller still.
4. A complex-k correction alone is **not** enough: it misses most of the change in peak value under prestress. The coupling C(d) must be recomputed.
5. A full coupled 2D thermal solver does not look necessary for sizing these effects. This is a judgement within the assumptions of section 8, not a verification.

## 1. Formulation

Time factor exp(-i w t), guided factor exp(i k x1), attenuation Im k > 0. Fields (u1, u2, u3, phi, psi, theta).

**Local thermal modes.** A flat guide with its interface at x2 = d h is a flat guide with layer thickness (1+d)h. So k_n(d) comes from the exact partial-wave solver (`wp1/solver_v2.py`), at real w, with complex k.

**Boundary conditions.** Surface: traction free, electrically open (D2 = 0), magnetically open (B2 = 0), thermally insulated (zero normal heat flux). Interface: continuity of all fields and of the normal fluxes, including temperature and heat flux. Half-space: decay/radiation condition. Other electrical, magnetic or thermal conditions were not studied.

**Weak form and normalisation** (`safe6.py`, independent check). Test and trial functions are not conjugated. With c_a = (beta_ia, -p_a, -m_a):

int d_a v . Q_ab d_b w - int (d_a v) c_a theta - int v_th c_a . d_a w + F/(i w G T0) int K grad v_th . grad theta - int (rho Cv/T0) v_th theta - w^2 int rho v_u . u = 0

The heat equation is divided by -i w G T0, which makes the form complex symmetric. The reciprocity product J(u,v) = W_u^T F_v - F_u^T W_v therefore still normalises the modes when k is complex. This is a reciprocity normalisation, not an energy flux: with loss, flux is not conserved along x1. Prestress adds s0 to Q_11 of the displacement components.

**Heat laws** (F, G multiply the conductivity and the rate terms; `solver.heat_factors`):

| law | F | G | parameters used |
|---|---|---|---|
| Fourier | 1 | 1 | - |
| Lord-Shulman | 1 | 1 - i w tau0 | w tau0 = 0.1, 1 |
| Dual-phase-lag | 1 - i w tauT | 1 - i w tauq | w tauq = 1, tauT = 0.5 tauq |
| Moore-Gibson-Thompson | 1 + i (K*/K)/w | 1 - i w tau | w tau = 1, r = tau K*/K = 0, 0.5, 0.9 (passive for r <= 1) |

h = 1 um and 100 nm. For scale, tau = 1 ps at h = 1 um gives w tau of about 0.015, so w tau = 0.1-1 is deliberately generous. All computed attenuations are non-negative (asserted).

**Constants (assumed).** Set A: values in `materials.py`. Set B: PZT p3 = -2.36e-4, K = 1.8 W/mK; CoFe2O4 C = 600 J/kgK. T0 = 293 K.

**Check of the modes** (`out/test_modes.txt`). Heat off, 6-field SAFE vs partial-wave: 3e-9 to 2e-8 in k. Heat on, relative difference in the shift of k: at most 1.1e-5.

## 2. Three separate thermal contributions

| label | content | how computed |
|---|---|---|
| P | static prestress from uniform dT, thin layer following a stress-free substrate (s0 = +80.18 MPa for +100 K) | operator change Q_11 + s0 |
| H-ad | isentropic limit of conduction: Q_ab + T0/(rho C) c_a c_b^T | operator change, real |
| H | conduction at finite w: complex k for each law | k-shift only |

and three levels of approximation:

| level | meaning | status |
|---|---|---|
| P1 | only k_n(d) changed, coupling C(d) unchanged | perturbative |
| P2 | coupled-mode model rebuilt with the modified operator | perturbative, approximate model |
| R | 2D scattering solver with the modified operator | checks P and H-ad only. **It contains no heat conduction and is not full thermal scattering.** |

## 3. Modal separation and attenuation

- Prestress +100 K: k of the incident mode changes by about -8e-4 to -1.1e-3 (relative); the modal separation over the dip changes by -0.08 % to -0.96 %.
- Conduction, h = 1 um: Re shift of k about -1e-5 to -5e-5; separation changes by at most 0.06 %; Im k/k about 1e-7.
- Conduction, h = 100 nm: Im k/k about 4e-7 to 2e-6 (roughly 1e-3 or less in power over the widths used).

So the thermal effect is mainly a change of the real parts and of the coupling, not an attenuation factor.

## 4. Predicted shifts at the selected cases

max1 / min1 / max2: first maximum, first interference minimum, second maximum of partner power against dip width. "mid" is a fixed width half way between max1 and min1. ds/s: relative shift of position. dP: change of partner power. Phases are relative to the flat guide in the same thermal state.

### 4.1 Prestress, dT = +100 K

| case | level | ds/s max1 / min1 / max2 | dP max1 / max2 | dP mid | phase same / partner (rad) |
|---|---|---|---|---|---|
| x12 | P1 | +5.40e-3 / +5.50e-3 / +5.52e-3 | +3.1e-5 / +1.1e-5 | +1.08e-2 | -1.33e-2 / -6.6e-3 |
| x12 | P2 | +5.41e-3 / +5.51e-3 / +5.60e-3 | +2.80e-3 / +2.48e-3 | +1.22e-2 | -9.2e-3 / -6.6e-3 |
| x12 | R | +5.45e-3 / +5.52e-3 / +5.61e-3 | +2.77e-3 / +2.47e-3 | +1.22e-2 | -9.1e-3 / -6.6e-3 |
| x34 | P1 | +4.36e-3 / +5.19e-3 / +5.24e-3 | +6.4e-5 / -1.49e-3 | +9.5e-3 | -9.6e-3 / -7.4e-3 |
| x34 | P2 | +4.98e-3 / +6.76e-3 / +7.60e-3 | +2.10e-3 / -1.64e-3 | +1.29e-2 | -2.9e-3 / -1.02e-2 |
| x34 | R | +4.55e-3 / +6.65e-3 / +7.63e-3 | +3.48e-3 / -1.61e-3 | +1.22e-2 | -3.5e-3 / -1.10e-2 |
| liu075 | P1 | +3.38e-3 / +4.15e-3 / +3.34e-3 | -3.7e-4 / -1.25e-3 | +6.4e-3 | -1.96e-2 / -2.16e-2 |
| liu075 | P2 | +4.33e-3 / +5.97e-3 / +4.20e-3 | -2.76e-3 / -2.79e-3 | +7.6e-3 | -2.30e-2 / -2.16e-2 |
| liu075 | R | +4.37e-3 / +5.98e-3 / +4.21e-3 | -2.86e-3 / -2.77e-3 | +7.4e-3 | -2.29e-2 / -2.14e-2 |

-100 K is nearly the mirror image and +10 K is one tenth (`out/predict_*.txt`).

### 4.2 Isentropic limit (R values)

| case, set | ds/s max1 / min1 / max2 | dP max1 | dP mid | phase same / partner (rad) |
|---|---|---|---|---|
| x12 A | +3.3e-5 / +2.3e-5 / +4.4e-5 | +2.5e-4 | +1.9e-4 | +7.9e-4 / +3.8e-4 |
| x34 A | +3.3e-5 / +8.9e-5 / +1.55e-4 | +4.2e-4 | +3.0e-4 | +2.0e-3 / +7.9e-4 |
| liu075 A | +2.2e-4 / +3.4e-4 / +2.8e-4 | +6.1e-5 | +4.9e-4 | -3.4e-4 / +1.33e-3 |

Set B gives the same order (ds/s at most 2.4e-4, dP at most 4.6e-4).

### 4.3 Heat-law dependence (P1 only)

| h | largest difference from Fourier, ds/s | largest difference from Fourier, dP |
|---|---|---|
| 1 um | 1.8e-6 | 3.3e-6 |
| 100 nm | 1.1e-5 | 3.5e-5 |

P1 is inaccurate in absolute terms (section 5), so only the differences between laws are meaningful here. With these parameters the choice of heat law cannot be distinguished at the level of the model's accuracy.

## 5. Perturbative prediction against the model error

Heat-off error of the coupled-mode model against the 2D solver:

| case | position of max1 (s/lambda0) | value of max1 | value at mid |
|---|---|---|---|
| x12 | +0.051 (at 6.66) | +1.2e-3 | +6.7e-3 |
| x34 | -0.041 (at 6.76) | +4.9e-2 | +2.8e-2 |
| liu075 | -0.109 (at 12.05) | +1.1e-2 | +4.9e-3 |

The absolute error is as large as, or larger than, the thermal shifts. The heat-on minus heat-off differences are much better, because most of the error cancels:

- Prestress, x12 and liu075: P2 and R agree closely (positions within 4e-5 in ds/s; maximum values within 1e-4; mid-slope values within 2.2e-4).
- Prestress, x34: worse. max1 position +4.98e-3 (P2) vs +4.55e-3 (R); max1 value +2.1e-3 vs +3.5e-3.
- Isentropic shifts of order 3e-5: P2 and R can differ by 15-75 %. These numbers are at the resolution limit; quote them as "below 4e-4", not as precise values.

This cancellation is observed in these cases, not proven. The coupled-mode model has no rigorous global error bound, and its remaining error has not been attributed exclusively to continuum radiation.

## 6. The strongest conversion point and frequency continuation

x12, H0 = 0.3, maximum over s/lambda0 in [2, 70], heat off (`out/freq_low.txt`; r = Omega/Omega0):

| r | 1.00 | 0.95 | 0.900 | 0.875 | 0.850 | 0.825 | 0.800 | 0.775 | 0.750 | 0.700 |
|---|---|---|---|---|---|---|---|---|---|---|
| partner power | 0.850 | 0.974 | 0.987 | 0.982 | 0.957 | 0.886 | 0.746 | 0.557 | 0.374 | 0.150 |
| at s/lambda0 | - | - | 10.43 | 11.88 | 13.46 | 14.88 | 15.71 | 15.65 | 14.48 | 11.62 |

The values at r = 1.00 and 0.95 come from the WP4 addendum.

A local two-parameter search gives 0.9876 at r = 0.9096, s/lambda0 = 9.915 (`out/freq_opt.txt`; finer meshes 0.987553, independent solver 0.987301).
98.7 % is a verified single-partner power-conversion result at a specified frequency and geometry. It is a **local** optimum in (frequency, width), **not a global optimum**: H0, angle, shape and r > 1.10 were not searched.

Thermal effect at that point (2D solver, `out/strongest.txt`):

| perturbation | change at fixed width | change of the maximum over width | shift of optimal width ds/s |
|---|---|---|---|
| dT = +100 K | -1.8e-4 | -1.0e-4 | +6.2e-3 |
| dT = -100 K | +4.5e-6 | +9.6e-5 | -6.2e-3 |
| isentropic A | +5.3e-5 | +5.2e-5 | +1.4e-4 |
| isentropic B | +3.3e-5 | +3.3e-5 | +1.2e-4 |

The maximum is flat, so it is very insensitive. No heat-law (attenuation) run was made at this point.

**Pitfall found and fixed.** Mode labels b1, b2 come from a threshold on the phase velocity. At r = 0.9096 a small prestress shift crosses a threshold and renames the modes. The first run of `strongest.py` therefore read the wrong matrix element (apparent collapse from 0.99 to 0.00). Modes are now matched by their order in k. `predict.py` already did this.

## 7. Is a full coupled 2D thermal solver necessary?

Not for sizing the effects studied here: conduction enters k at the 1e-5 level, the adiabatic coupling is checked in 2D, and the law-to-law differences are far below the model error. It would be needed to (a) verify the conduction correction to C beyond the adiabatic limit, including thermal boundary layers at the slope jumps of the parabola, (b) treat loading or boundary conditions that make heat flow important, or (c) claim any verified heat-law discrimination. None of (a)-(c) is claimed.

## 8. Assumptions and limitations

1. All thermal constants are assumed. K* for MGT is assumed through r.
2. Temperature dependence of elastic, piezoelectric and density constants is **not** included. It is probably larger than every effect reported here. A uniform relative change of moduli acts like a frequency change: 1 % in Omega moves partner power at fixed width by up to 0.057 (x12) and 0.074 (x34) (WP4 addendum).
3. Prestress is uniform in the layer, also through the dip. The true equilibrium stress near the curved interface is not uniform; this is not computed. Geometry change from thermal expansion is ignored.
4. Conduction is applied to k only. Its correction to C beyond the adiabatic limit is not computed, and there is no 2D reference with theta.
5. H-ad neglects thermal boundary layers (about 0.005 h).
6. Only three cases, one dip depth, one angle, sharp-edged parabola, h >= 100 nm.
7. No experimental or COMSOL validation.
8. The 1/s^2 edge envelope of WP4 remains a leading-order asymptotic prediction, not an upper bound at finite widths. WP5 does not test it.

## 9. Questions for independent GPT review

1. Is dividing the heat equation by -i w G T0 and using the unconjugated product an acceptable normalisation for complex k, given that it is not an energy flux?
2. Is uniform in-layer s0, entering only Q_11, adequate, or must the non-uniform prestress near the dip be solved first?
3. Should temperature-dependent PZT-4 and CoFe2O4 constants be sourced before any thermal claim goes into a paper? This looks like the dominant missing effect.
4. Given the null result for heat laws, should the Fourier / LS / DPL / MGT comparison be a short remark or be dropped from the paper?
5. Is the x34 P2-R gap (2.1e-3 vs 3.5e-3) acceptable, or should x34 be quoted from R only?

## 10. Reproduce

See `code/thermo_inclined/wp5/README.md`.
