# WP2 report: material-property verification and thermal-model admissibility

Branch `wp1-solver-validation`. This branch is not merged into main.
The code is in `code/thermo_inclined/wp2/`, and the outputs are in its `out/` folder. Every number below is copied from those outputs.
`code/thermo_inclined/materials.py` is **unchanged**. Every alternative value was run as a copy (`variant()`), so no original data were replaced.
The WP1 post-review cleanup (the five items) is recorded in `docs/10_WP1_report.md`, section 16.

## 0. Summary

1. **PZT-4 in-plane stiffness is not confirmed.**
   - Inverting the manufacturer compliances [N91] gives c11 139.0, c12 77.8, c13 74.3, c33 115.4 and c66 30.6 GPa. The code uses 135, 67.9, 68.1, 113 and 33.4 GPa, so the differences are −2.9, −12.8, −8.3, −2.1 and +9.2 %.
   - c44, e15, e31, e33, ε11, ε33 and ρ are confirmed.
   - With the [N91] set, the two 45° roots at k~ = 1 move by −2.2 % and −1.9 %, with heat on or off. This is about 1000 times larger than any heat effect on Re c.
   - The γ = 0 SH (Liu) branch does not move (relative change 1e−17), so the Liu limit is unaffected.
2. **Thermal inputs.**
   - PZT-4 K = 1.25 W/mK does not match the only value found, about 1.8 for generic PZT [N91].
   - PZT-4 p3 = 0 in the code, although [N91] gives p^σ = −2.5 to −2.8e−4 C/m²K, i.e. p^S ≈ −2.4 to −2.7e−4. The sign convention in the code has not been checked.
   - CoFe2O4 C = 640 J/kgK is assumed; no source was found.
   - CoFe2O4 m3 is −36.2e−5 Wb/m²K in one secondary source only; the code uses 0.
   - Within the ranges tried, these inputs change the thermal damping Im c / Re c of the 45° roots by −40 % to +80 %. They change Re c by at most 1.1e−5 (relative). Any quantitative heat-damping claim therefore depends on inputs that are not verified.
3. **Heat laws.**
   - Fourier, LS and DPL (τT, τq ≥ 0) are passive (Re K_eff ≥ 0) and give stable bulk waves.
   - MGT is passive and stable only if τK*/K ≤ 1. It is unstable for 1.01 (bulk growth Im ω/|ω| = 1.7e−3 in PZT-4, 2.2e−3 in CoFe2O4) and for 2.0. The current setting τK*/K = 0.1 is admissible.
   - The closed-form Fourier thermoelastic benchmark agrees to ratio 1.000000 (λ = 1 µm).
   - All limits (DPL τT = τq → Fourier, MGT K* = 0 → LS, LS τ0 → 0 → Fourier) hold to ≤ 1.6e−15.
4. **MGT K*.**
   - No measured K* was found for either material.
   - The MGT attenuation is set mainly by K*. It is non-monotonic in τK*/K: for example, k_I/k for the 0.9427 root at h = 1 mm goes from 1.0e−9 (LS) to 1.3e−6 (0.5) and then 2.5e−7 (0.9). MAC ≥ 0.9999 confirms that this is the same branch throughout.
   - MGT results should be given as functions of τK*/K and ωτ, not as predictions for real PZT-4/CoFe2O4.

## 1. Sources

| Tag | Source | How it was read |
|---|---|---|
| [L08] | Liu, Fang & Liu 2008, J. Sound Vib., Table 1 | author's own PDF (not in the repository) |
| [N91] | Fabunmi, NASA CR-4350 (1991), Appendix Tables III (PZT-4 compliances, d, ε) and VI (thermal data) | NTRS public PDF |
| [TM21] | Tocci Monaco et al. 2021, Nanomaterials 11:87, Table 1 (CoFe2O4) | PMC7824299 |
| [G07] | Ganesan, Kumaravel & Sethuraman 2007, J. Mech. Mater. Struct. 2(4), Table 1 (α, K of CoFe2O4, from Ootao & Tanigawa 2005) | read online (secondary source) |

Notes on the sources:
- [N91] Table VI was read from a copy with garbled table text. The PZT-4 α1 = 3.8e−6 and α3 = 1.7e−6 are therefore marked "probable", not verified.
- [TM21] and [G07] are secondary sources. Their primary sources (Aboudi 2001; Ootao & Tanigawa 2005) were not read.

## 2. Provenance of every constant (`out/check_materials.txt`, A1)

| Material | Constant | Code | Status |
|---|---|---|---|
| PZT-4 | ρ, c44, e15, ε11, ε33 | as in [L08] | verified ([L08] and [N91]) |
| PZT-4 | e31, e33 | −5.2, 15.1 | verified (d·c^E from [N91]: −5.20, 15.08) |
| PZT-4 | c11, c12, c13, c33, c66 | 135, 67.9, 68.1, 113, 33.4 GPa | **not confirmed** (section 3) |
| PZT-4 | μ11 = μ33 | 5e−6 | as in Liu (Liu's own assumption) |
| PZT-4 | α1, α3 | 3.8e−6, 1.7e−6 | probable (copy garbled) |
| PZT-4 | K | 1.25 W/mK | **mismatch**: [N91] gives about 1.8 for generic PZT |
| PZT-4 | C | 420 J/kgK | verified (generic PZT, [N91]) |
| PZT-4 | p3 | 0 | **known to be nonzero** (section 4) |
| CoFe2O4 | ρ, c44, h15, ε11, μ11 | as in [L08] | verified |
| CoFe2O4 | c11, c12, c13, c33, c66, h31, h33, ε33, μ33 | as in [TM21] | verified (secondary) |
| CoFe2O4 | α1 = α3, K | 10e−6, 3.2 | verified (secondary, [G07]) |
| CoFe2O4 | C | 640 | **assumed**, no source found |
| CoFe2O4 | m3 | 0 | [TM21] gives −36.2e−5 Wb/m²K, with no primary source |

Further checks:
- 6mm symmetry, c66 = (c11 − c12)/2: the mismatch is −0.45 % for PZT-4 and 0.00 % for CoFe2O4 (A3).
- Positive definiteness (A4): C, ε, μ and K are positive definite and ρC > 0 for both materials, at γ = 0 and 45°. The [N91] PZT-4 stiffness is also positive definite (smallest eigenvalue 49.47 GPa).

## 3. PZT-4 in-plane stiffness (A2 and `out/sensitivity.txt`)

The [N91] compliances s^E (1e−12 m²/N) are s11 12.3, s12 −4.05, s13 −5.31, s33 15.5 and s44 39.0. Inverting them gives:

| | [N91] | code | diff |
|---|---|---|---|
| c11 | 139.00 | 135.00 | −2.88 % |
| c12 | 77.84 | 67.90 | −12.77 % |
| c13 | 74.28 | 68.10 | −8.32 % |
| c33 | 115.41 | 113.00 | −2.09 % |
| c44 | 25.64 | 25.60 | −0.16 % |
| c66 | 30.58 | 33.40 | +9.22 % |

The same inversion reproduces the code's e31, e33 and e15, so the data set is consistent for the coupling constants.
It also gives ε^S = 762.6 and 663.2 ε0, against the printed 730 and 635. The table itself is therefore consistent only to 4–5 %.
The source of the code's in-plane set is given in a comment as "TP-226". That document was not found or read.

Effect on the guided roots (continuation from the code set to the [N91] set in 8 steps, each step with MAC ≥ 0.9):

| Case | dRe c / c, heat on | heat off | MAC to base mode |
|---|---|---|---|
| γ 45°, k~ 1, root 0.9427, h 1 µm and 10 nm | −2.245e−2 | −2.245e−2 | 0.929 |
| γ 45°, k~ 1, root 0.9882 | −1.917e−2 | −1.917e−2 | 0.928 |
| γ 0, SH (Liu) branch, c/cL 1.01698 | — | 1.3e−17 | 1.000 |
| γ 0, in-plane branch, c/cL 0.99259 | — | −3.6e−2 | 0.996 |

A direct re-solve from the base root is not safe here. At h = 10 nm it jumped to the other branch of the avoided crossing (MAC 0.068, dRe c/c = +2.8 %). This is why continuation is used.

Conclusion: the choice of in-plane set changes every result at γ ≠ 0 by about 2 %, far more than any heat effect (Re c changes of 1e−9 to 1e−5). This is an author decision. It is not changed in the code.

## 4. Thermal constants and their effect (`out/sensitivity.txt`)

Pyroelectric coefficient (A5). The code uses the strain form D = e S + ε E + p θ, so it needs p^S = p^σ − e:α = p^σ − (2 e31 α1 + e33 α3).
- e:α = −1.385e−5 C/m²K.
- [N91] p^σ = −2.5 to −2.8e−4 gives p^S = −2.36 to −2.66e−4 C/m²K.
- The sign relative to the code's poling axis has not been checked, so both signs were run.

Base case: γ 45°, k~ 1, LS (τ0 = 1 ps), ΔT = 0. Every variant root was accepted, with MAC ≥ 0.9999 to the base mode except the stiffness row. The table gives Im c / Re c (thermal damping):

| Variant | root 0.9427, 1 µm | root 0.9882, 1 µm | root 0.9427, 10 nm | root 0.9882, 10 nm |
|---|---|---|---|---|
| base | −6.46e−8 | −5.32e−8 | −1.83e−6 | −1.16e−6 |
| p3 = −2.6e−4 | −7.06e−8 | −3.56e−8 | −1.39e−6 | −0.95e−6 |
| p3 = +2.6e−4 | −7.87e−8 | −8.44e−8 | −2.89e−6 | −1.68e−6 |
| p3 = −4.0e−4 | −8.22e−8 | −3.18e−8 | −1.41e−6 | −0.96e−6 |
| CFO m3 = ∓36.2e−5 | −6.46e−8 | −5.33e−8 | −1.83e−6 | −1.16e−6 |
| CFO C = 500 | −1.07e−7 | −9.60e−8 | −2.47e−6 | −1.79e−6 |
| CFO C = 750 | −4.82e−8 | −3.60e−8 | −1.55e−6 | −0.88e−6 |
| PZT K = 1.8 | −7.71e−8 | −5.98e−8 | −2.31e−6 | −1.33e−6 |
| [N91] stiffness | −8.77e−8 | −3.45e−8 | −2.42e−6 | −1.01e−6 |

Findings:
- The thermal damping changes by −40 % to +80 % across these variants.
- Re c changes by at most 1.1e−5 (p3 = +2.6e−4, 10 nm).
- m3 has no visible effect (changes below 1e−9).
- The p3 response is not symmetric in sign: +2.6e−4 and −4.0e−4 give nearly the same Re c shift on the 0.9882 root. This fits an effect that is quadratic in p3 around a nonzero centre. That is only an observation; it was not derived.

## 5. Heat-law admissibility (`out/check_heat_laws.txt`)

Heat law in the code (fields ∝ e^{−iωt}): F K ∇²θ = G(−iω)[ρCθ + T0(β:∇u − p·∇φ − m·∇ψ)], with K_eff = K F/G.

**B1 Passivity**, minimum of Re K_eff/K over ω = 1e3 to 1e16 rad/s:
- LS: Re K_eff = K/(1+ω²τ0²) > 0.
- DPL: Re K_eff = K(1+ω²τTτq)/(1+ω²τq²) > 0 for τT, τq ≥ 0.
- MGT: F = 1 + i(K*/K)/ω and G = 1 − iωτ give Re K_eff = (K − τK*)/(1+ω²τ²). Passivity therefore needs τK*/K ≤ 1.
- Numerically: τK*/K = 0, 0.1, 0.5, 0.99 are passive; 1.0 gives −2.2e−16, which is marginal (no thermal dissipation); 1.01 gives −0.01 and 2.0 gives −1, both not passive.

**B2 Bulk-wave stability.**
- Setup: plane waves along x1 in each medium, all six fields coupled, rotated tensors, real k (λ = 1 mm, 1 µm, 10 nm, 1 nm). det M(ω) = 0 is solved as a quadratic (Fourier) or cubic matrix polynomial by QZ. A root is kept only if the scaled smallest singular value of M(ω) is below 1e−6.
- Kept roots have residuals ≤ 4e−11, and none were rejected as spurious.
- Fourier, LS, DPL (τT = 0.5 and 2 τq) and MGT with τK*/K ≤ 1 give max Im ω/|ω| ≤ 1.6e−11 (PZT-4) and ≤ 6e−14 (CoFe2O4). That is at the residual level, i.e. stable.
- MGT with 1.01 gives +1.7e−3 / +2.2e−3, and with 2.0 gives +0.106 / +0.130. These are growing waves, which agrees with B1.
- Root counts per k are 7 (Fourier), 8 (LS, DPL) and 9 (MGT with K* > 0), matching the order of each law.

A first version of B2 used a wrong frequency scale and a root check that blew up on decoupled rows. Its "UNSTABLE" lines were wrong and were never committed. The fixed version is the one reported here.

**B3 Closed-form benchmark.**
- Case: γ = 0, PZT-4, longitudinal wave along x1, classical Fourier thermoelasticity at low frequency.
- Formulas: c_ad² = (c11 + T0β²/(ρC))/ρ and Im ω = −T0β²Kk²/(2ρ³C²c_ad²).
- Re ω/(k c_ad) − 1 is +1.3e−15, −9.3e−11 and −9.3e−9 at λ = 1 mm, 1 µm and 100 nm. The isothermal value would be −2.7e−4.
- The Im ω ratio (code/formula) is 1.000015, 1.000000 and 0.999966.
- The small drifts at 1 mm and 100 nm are within the expected higher-order terms and round-off of this test. This independently confirms the sign and size of the thermoelastic coupling.

**B4 Limits on the layered guide** (γ 45°, k~ 1, both roots, h = 1 µm and 10 nm):
- |DPL(τT = τq) − Fourier|/c ≤ 1.6e−15.
- |MGT(K* = 0) − LS|/c = 0.
- |LS(τ0 = 1e−30) − Fourier|/c ≤ 1.3e−15.
- For comparison, |LS(1 ps) − Fourier|/c is 8.1e−10 at 1 µm and 2.7e−6 at 10 nm.
- All roots were accepted.

## 6. MGT K* (B5)

The spatial attenuation k_I/k against τK*/K (τ = 1 ps) is shown below. The last column gives K*/(ωK) at τK*/K = 0.9. All roots were accepted, and the MAC to the K* = 0 mode is ≥ 0.9999 throughout.

| root, h | 0 (LS) | 0.001 | 0.01 | 0.1 | 0.5 | 0.9 | K*/(ωK) at 0.9 |
|---|---|---|---|---|---|---|---|
| 0.9427, 1 mm | 1.01e−9 | 1.11e−8 | 3.70e−8 | 4.64e−7 | 1.34e−6 | 2.45e−7 | 5.9e4 |
| 0.9427, 1 µm | 7.46e−8 | 7.57e−8 | 8.65e−8 | 1.80e−7 | 1.21e−6 | 2.61e−7 | 59 |
| 0.9427, 100 nm | 5.15e−7 | 5.15e−7 | 5.18e−7 | 5.53e−7 | 8.61e−7 | 4.12e−7 | 5.9 |
| 0.9882, 1 mm | 1.23e−9 | 1.35e−8 | 8.62e−8 | 3.14e−7 | 2.96e−7 | 5.1e−11 | 5.6e4 |
| 0.9882, 1 µm | 6.29e−8 | 6.42e−8 | 7.64e−8 | 1.74e−7 | 4.64e−7 | 4.44e−8 | 56 |
| 0.9882, 100 nm | 3.57e−7 | 3.58e−7 | 3.61e−7 | 4.00e−7 | 6.13e−7 | 3.48e−7 | 5.6 |

Interpretation:
- At low frequency (thick layers), K*/(ωK) ≫ 1 and the MGT term dominates. The attenuation is then set by the free parameter K* and can exceed LS by 1000 times.
- The attenuation is non-monotonic in τK*/K and falls again as τK*/K → 1, where Re K_eff → 0.
- No measured K* was found for PZT-4 or CoFe2O4. Recommendation: treat τK*/K ∈ [0, 1) and ωτ as dimensionless model parameters, state the admissibility bound τK*/K ≤ 1, and do not present MGT numbers as material predictions.
- The same applies to τ0, τq and τT (1 ps, 0.5 ps): they are not measured for these materials.

## 7. Unresolved issues for the review

1. PZT-4 in-plane stiffness: should the code keep the current set (source "TP-226" not read) or use the [N91] set? This changes γ ≠ 0 speeds by about 2 % and does not change the Liu limit. **Author decision; data not changed.**
2. PZT-4 K: 1.25 against about 1.8 (generic PZT). A primary value for PZT-4 is needed.
3. PZT-4 p3: the magnitude is known ([N91]), but the sign relative to the code's poling axis and constitutive form still has to be fixed. It is currently 0, which underestimates or overestimates the damping by up to about 60 %.
4. CoFe2O4 C = 640 is assumed. C = 500 to 750 changes the damping by −32 % to +80 %.
5. CoFe2O4 m3 has no primary source. Its effect is negligible (below 1e−9), so it can stay 0 with a note.
6. PZT-4 α1 and α3 must be re-read from a clean copy.
7. MGT K* and all relaxation times are not measured, so the results should be presented dimensionlessly (section 6).
8. Still open from WP1: biorthogonal (adjoint) modes for the coupled-mode step; the Nie et al. prestress benchmark was not done in WP2; and the WKB caveat at 45°, k~ = 1 (docs/10, section 16).

## 8. Files

- `code/thermo_inclined/wp2/common2.py`, `check_materials.py`, `check_heat_laws.py`, `sensitivity.py` and `README.md`.
- `code/thermo_inclined/wp2/out/check_materials.txt`, `check_heat_laws.txt` and `sensitivity.txt`.
- No changes to `materials.py`, the WP1 outputs or the historical docs.
