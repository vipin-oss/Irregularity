# Extended model: Liu 2008 + heat + parabolic irregularity (draft for the author's OK)

**Goal (author, 13 Dec 2026):** the new paper is an extension of Liu et al. (2008). Liu's dispersion relations (28)–(29) must come out exactly as a limiting case (ΔT = 0, H₀ = 0), so the reproduced Liu results show the new work is validated and can be trusted.

**Author's direction (13 Dec 2026):** extend the reproduced Liu et al. (2008) model into a richer one, **must include a heat (thermal) effect**, and make **no claim we cannot back**, even where the base paper has glitches.

## 1. A physics point to settle first (so we claim nothing wrong)

Liu's structure is 6mm (transversely isotropic), poled along x₃, and the SH wave is anti-plane: u₃(x₁, x₂, t), φ, ψ.
- Thermal moduli β_ij are diagonal (β₁₁, β₃₃) and pyroelectric/pyromagnetic vectors point along x₃ (p₃, m₃).
- So in the anti-plane equations the temperature θ(x₁, x₂, t) appears **nowhere**: σ₃β, D_β, B_β (β = 1, 2) have no θ term. The heat equation decouples from the SH wave.
- Consequence: a model that just "adds Lord–Shulman / Green–Lindsay heat conduction" to anti-plane SH waves in a 6mm PE/PM structure gives **no thermal effect on dispersion**. Any curve showing one would be wrong. Several published papers come close to this trap; we will state the decoupling explicitly in our paper.

Heat can enter the SH problem legitimately in these ways:
1. **Thermal initial stress (recommended main route):** a uniform temperature change ΔT from the stress-free state gives in-plane initial stresses, σ⁰₁₁ = −β₁₁ ΔT in each medium (β₁₁ = (c₁₁ + c₁₂)α₁₁ + c₁₃α₃₃). The SH equation becomes
   c₄₄ ∇²u₃ + σ⁰₁₁ u₃,₁₁ + e₁₅ ∇²φ + h₁₅ ∇²ψ = ρ ü₃
   (and σ⁰₂₂ = 0 at the traction-free surface for a thin layer).
   **Assumption to state explicitly:** a body free to expand has no thermal stress, so σ⁰₁₁ needs a constraint. Two options:
   (a) both media laterally constrained, σ⁰₁₁ = −β₁₁ΔT in each (common in the literature, simple, but an idealisation);
   (b) thermal mismatch: the half-space expands freely and the thin layer is forced to follow it, so σ⁰₁₁(layer) ≈ −E*_L(α₁₁^L − α₁₁^S)ΔT and the half-space is stress-free (more physical).
   We recommend (b) as the main case and (a) as a comparison; the paper must say which is used.
2. **Temperature-dependent constants (optional second route):** c₄₄(T), e₁₅(T), h₁₅(T), κ₁₁(T), μ₁₁(T), linearised about T₀ with measured temperature coefficients. This is what SAW-device papers call the temperature coefficient of delay (TCD); it needs reliable coefficient data for each material, so we use it only where data exist.
3. Changing the poling direction to in-plane couples the heat equation, but that is a different problem class and breaks the comparison with Liu 2008. Not recommended.

## 2. Proposed model

- **Structure:** Liu's case (a): PM layer (CoFe2O4 or Terfenol-D), thickness H, on a PE half-space (BaTiO3, PZT-4), and the reverse case (b). The code already handles both orders.
- **Interface:** parabolic irregularity εh(x₁) = H₀(1 − 4x₁²/s²), |x₁| ≤ s/2, as in AMM 2026 (the author's own method: Fourier transform + first-order perturbation in ε = H₀/s).
- **Heat:** uniform ΔT giving thermal initial stress in both media (route 1); temperature-dependent constants as an optional section (route 2).
- **Optional extra:** spring-type imperfect interface K_T, K_E, K_M (Nie et al. 2013).
- **Surface:** traction free; electric and magnetic open/short cases (four combinations).
- **Outputs:** phase and group velocity vs kh; effect of ΔT, H₀/s, layer material, surface conditions; critical ΔT where a mode changes or disappears; mode shapes.

## 3. Validation chain (every limit is checkable)

| Limit | Must reduce to | Status |
| --- | --- | --- |
| ΔT = 0, H₀ = 0 | Liu et al. 2008, Eqs. (28)–(29), Figs. 2, 4, 5 | Reproduced (code/benchmark_liu2008) |
| ΔT ≠ 0 only through an initial stress, flat interface | Nie, Liu, Li 2015, CMC 48(3) 133–145 (initial stress in PE layer on PM substrate, open access) | To do |
| Coupling off (e₁₅ = h₁₅ = 0), ΔT = 0 | classical Love wave (already in check_limits.py) with an irregular interface (classical limit used in AMM 2026) | To do for the irregular part |
| Imperfect bond, flat | Nie et al. 2013 Acta Mech. | Optional |

## 4. Data needed
Thermal expansion α₁₁, α₃₃ and elastic c₁₁, c₁₂, c₁₃ for BaTiO3, PZT-4, CoFe2O4, Terfenol-D, from one consistent source (to be collected and recorded with citations in references.bib).

## 5. Novelty check still to do
Search 2020–26 for "thermal stress / temperature" + "Love wave" + "piezoelectric–piezomagnetic" + "irregular interface". Nothing found so far that combines all three; this must be confirmed before we write the novelty statement.

## 6. Can we use a thermoelastic material with LS, DPL or MGT heat conduction? (author's question, 13 Dec 2026)

**General fact (holds for every real material):** temperature θ always enters the normal stresses through β₁₁, β₂₂ (thermal expansion is never zero), so θ is tied to the in-plane (P-SV) motion u₁, u₂. If θ also enters the SH equations, SH and P-SV motions become coupled and the wave is no longer a pure Love (SH) wave. A pure SH wave and a dynamic temperature field cannot both be kept. Papers that put θ into the anti-plane stress of a 6mm material poled along x₃ and still solve a pure SH problem are making an error we must not repeat.

So LS / DPL / MGT can enter honestly only if we accept coupled waves:

| Option | How heat couples | Liu 2008 as exact limit? | Effort | What we can claim |
| --- | --- | --- | --- | --- |
| A. SH + thermal initial stress (section 2) | static ΔT gives σ⁰₁₁; no dynamic temperature | Yes (ΔT = 0, H₀ = 0) | Low | ΔT shifts dispersion; LS/DPL/MGT **cannot** be claimed |
| B. Inclined poling (6mm axis rotated by angle γ about the propagation direction x₁) in a thermo-MEE layer and/or half-space, with LS, DPL or MGT heat conduction | γ ≠ 0 gives β₂₃ = (β₃₃ − β₁₁) sin γ cos γ and in-plane pyro/pyromagnetic components, so θ enters the quasi-SH equations; SH and P-SV couple | Yes: γ = 0 decouples the problem and the SH part is exactly Liu (with ΔT = 0, H₀ = 0) | High (6 fields per medium: u₁, u₂, u₃, φ, ψ, θ) | Real thermal effect on quasi-Love waves, including **attenuation** from LS/DPL/MGT relaxation (complex roots, like AMM 2026 eq. 54); expect a small effect because thermoelastic coupling in ceramics is weak, and we must report its true size |
| C. Change wave type to Rayleigh-type (P-SV) waves in the PE/PM layered structure with LS/DPL/MGT | θ couples directly via β₁₁, β₃₃, p₃, m₃ | No (Liu 2008 is SH only); another benchmark needed | Medium | Genuine thermal effect, but the paper no longer extends Liu |

**Recommendation:** option B. It is the only one that keeps Liu 2008 as an exact limit (γ = 0) and lets LS, DPL or MGT act on the wave for real. The parabolic irregularity and the Fourier-transform plus perturbation method carry over. Two things to check before committing: (1) novelty of "inclined poling + thermo-MEE + Love waves"; (2) reliable thermal data (α₁₁, α₃₃, k, c_E, pyroelectric p₃, pyromagnetic m₃, relaxation times) for the chosen materials.

### 6.1 Decision (13 Dec 2026)

The author left the route to us, or suggested reproducing a published thermal paper first. Searches (Love/SH waves, PE/PM or MEE layered structures, thermal stress, LS/DPL/MGT, inclined poling) found no sound, data-rich thermal paper in this field to reproduce. The closest thermal Love-wave paper with data is Xu, Wang, Hou, Liu 2012, Sensors 12:7337, doi:10.3390/s120607337 (temperature-dependent constants, SiO2/SU-8 on quartz, sensor field), which is outside the author's field. No paper combining inclined poling, LS/DPL/MGT heat conduction and Love waves in PE/PM layers was found in these searches; this is not yet a full novelty check.

Chosen route: **B (inclined poling + LS, DPL or MGT)**. Validation without a thermal reference paper:
1. γ = 0, ΔT = 0, H₀ = 0: Liu 2008 (already reproduced).
2. Thermal coupling switched off (β, p, m = 0) at γ ≠ 0: the coupled quasi-SH/P-SV MEE problem, checked against the known rotated-crystal behaviour and by a mesh-free energy/symmetry check.
3. Single thermoelastic half-space limit: LS/DPL/MGT bulk-wave dispersion and attenuation against the classical closed-form roots.
4. Initial-stress term: Nie, Liu, Li 2015 CMC 48(3) 133-145.

### 6.2 First results of route B (flat interface, 13 Dec 2026)

Code: `code/thermo_inclined/`. Checks passed: gamma = 0 reproduces Liu 2008 to about 1e-13 with heat on (Fourier, LS, DPL, MGT); with heat off, gamma > 0 gives real roots (no attenuation), as it must.

True size of the heat effect (PZT-4 on CoFe2O4, mode 1): phase speed up by at most about 7 ppm; attenuation Im c / c about -1e-9 (h = 1 mm), -5e-8 (h = 1 um), -2e-6 (h = 10 nm). LS, DPL and MGT differ from Fourier only for h of about 100 nm or less, with 1 ps relaxation times. A paper must report these sizes as they are.

Consequence for the plan: on its own, route B gives a real but very small effect at device scales. Combining it with a uniform temperature change (thermal initial stress, route A, and optionally temperature-dependent constants) keeps Liu as the limit and adds an effect of order 0.1 to 1 percent for a 100 K change. Waiting for the author's decision.

### 6.3 Uniform temperature change added (13 Dec 2026)

Author's answer: add whatever is best for an SCI-level paper. Added a uniform dT as thermal initial stress in the layer (thin layer on a thick, stress-free substrate; only sigma0_11 enters the anti-plane equations because d/dx3 = 0 and sigma0_2k = 0). Check: at gamma = 0 the 18x18 solver equals an independent 9x9 Liu-type solver with layer initial stress to 1e-14 (`check_prestress.txt`). Size: dT = 100 K gives about +91 MPa in PZT-4 and raises mode 1 by 0.06 to 0.09 percent. The poling angle changes speed by several percent and mixes SH with in-plane motion; a full mode map (several modes, avoided crossings) is needed before figures are final.

Next: parabolic irregularity on top of this solver, following the AMM 2026 method.

### 6.4 Mode map (13 Dec 2026)

`fig_mode_map.png`: at gamma = 0 the Liu (SH) modes and the in-plane (Rayleigh/Sezawa-type) modes are separate. At gamma = 30 and 45 deg every mode is a hybrid of SH and in-plane motion, with avoided crossings. So for gamma > 0 the paper must speak of quasi-Love (hybrid) modes, not Love waves. Point detection on the map is coarse (some points missed); a finer map is needed for final figures.

### 6.5 How to add the parabolic irregularity (13 Dec 2026; decided in 6.6)

AMM 2026 (eqs. 37-56) expands the interface conditions at x = eps h(y) to first order, Fourier-transforms in y, and uses the large-s asymptotics of the parabola's transform (Bessel J_3/2) to reach E0(k1)[1 - 4 H0 Upsilon(k1) / (3 pi (Delta1 + Delta2))] = 0. In that relation Upsilon and Delta1, Delta2 contain the point-source terms exp(-m d_s), so the frequency relation depends on the source depth d_s. For the coupled 6-field system this needs a new vector derivation, and the source-depth dependence would have to be stated as a property of the method.

Two ways for the new paper:
1. Generalise the AMM 2026 method to the coupled system (consistent with the earlier paper; heavy derivation; source-depth dependence carried over).
2. Slowly varying waveguide (local modes): for s much longer than the wavelength, use the validated flat solver at the local thickness h + H0(1 - 4x^2/s^2) to give local dispersion, phase accumulated across the dip and, via first-order coupled-mode theory, reflection and mode conversion at the dip. Liu is exact at H0 = 0; no dependence on source depth.

Recommendation: 2, because each step can be checked with the solver already validated. Waiting for the author.


### 6.6 Parabolic irregularity: local-mode method and first results (13 Dec 2026)

Decision: the author left the method to us; we use the slowly varying (local-mode) method.

Method (code/thermo_inclined/irregular.py, scan_irregular.py).
- Interface dip of the AMM 2026 shape: local layer thickness H(x) = h + H0 (1 - 4x^2/s^2) for |x| <= s/2.
- At fixed real frequency omega, the local wavenumber k(x) solves the validated flat secular equation
  (18x18, inclined poling, LS/DPL/MGT, uniform dT) with thickness H(x). Gauss-Legendre nodes over the dip,
  continued from the edges inward.
- Effective phase speed across the dip: c_eff = omega / <Re k>, with <.> the average over |x| <= s/2.
  Extra amplitude decay over the dip: exp(-<Im k> s). Fields go as exp(i k (x1 - c t)), so Im k > 0 is decay.
- c_eff and <Im k> h do not depend on s in this method; s enters only through the decay exp(-<Im k> s)
  and the validity condition.

Validity (must be stated in the paper).
- Valid when the dip is long compared with the wavelength (s >> 2 pi / k) and the slope is small (H0/s << 1).
- Reflection at the dip and conversion into other modes are NOT included. These need coupled-mode theory
  and are left as later work.

Checks.
- H0 = 0 gives the flat root exactly (it is the same equation), so Liu 2008 is the exact limit at
  H0 = 0, gamma = 0, dT = 0.
- Check A: gamma = 0, heat off, dT = 0: the local root at H/h = 1.1 and 1.3 equals Liu's 9x9 SH root at kH
  to 3e-14 and 2e-16 (scan_irregular.txt).

Results (PZT-4 on CoFe2O4, LS law, tau0 = 1 ps illustrative, h = 1 um).

| gamma, dT | k~ | H0/h = 0 | 0.1 | 0.2 | 0.3 |
|---|---|---|---|---|---|
| 0, 0 K | 0.2 | 1.09455 | 1.09057 | 1.08680 | 1.08324 |
| 0, 0 K | 1.0 | 1.01698 | 1.01542 | 1.01410 | 1.01297 |
| 0, 100 K | 1.0 | 1.01784 | 1.01628 | 1.01496 | 1.01384 |
| 45 deg, 0 K | 0.2 | 1.05019 | 1.04148 | 1.03425 | 1.02817 |
| 45 deg, 0 K | 0.75 | 0.96274 | 0.95977 | 0.95617 | 0.95117 |

(values are c_eff / c_sh of PZT-4; full table in code/thermo_inclined/scan_irregular.txt, plot in fig_irregular.png)

- A deeper dip lowers the effective speed at every point computed: by 0.4 to 1.1% at H0/h = 0.3 for
  gamma = 0, and by up to 2.1% at gamma = 45 deg, k~ = 0.2. This is the expected thick-layer effect.
- The dip effect is larger at small k~ (long waves) and at gamma = 45 deg.
- dT = 100 K adds about +0.06 to +0.09% at every dip depth, so the two effects add almost independently.
- Heat-conduction decay: <Im k> h is about 1e-8 to 4e-7 at gamma = 45 deg and numerically zero (1e-13)
  at gamma = 0. Over a dip of s = 100 h this is at most a 4e-5 drop in amplitude. Too small to claim as a
  practical effect at h = 1 um.

Open points before any claim.
- At gamma = 45 deg the curve turns up between k~ = 0.75 and 1.0. With the coarse k~ grid and the avoided
  crossings in the mode map (6.4), this point may lie on a neighbouring branch. A finer k~ grid with mode
  tracking is needed before plotting it in the paper.
- How this relates to the AMM 2026 method (Fourier transform plus first-order perturbation, their eq. 54):
  their dispersion relation contains source-depth terms, so the two are not the same quantity. Our method
  gives the travelling-wave speed of the guided mode across a long, gentle dip. Our reading, NOT checked,
  is that for long dips the leading-order effect in both is a thickness change averaged over the dip;
  a direct numerical comparison is needed before the paper says so.
