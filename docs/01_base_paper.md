# Base paper: AMM 2026 (summary for re-use)

**Citation.** V. Gupta, S. Das, M. Marin, B. Almohsen, R. Dutta, "Modeling SH-wave dynamics in a size-dependent poroelastic-flexomagnetic layered waveguide structure with parabolic interfacial discontinuity", *Applied Mathematical Modelling* 150 (2026) 116393. DOI 10.1016/j.apm.2025.116393. Received 7 Feb 2025, accepted 19 Aug 2025, online 25 Aug 2025.

Keywords: nonlocal elasticity, fissured (double) porosity, flexomagnetic, irregularity, perturbation method, acoustic wave sensors, groundwater flow.

> Equation numbers below refer to the published paper. This is a summary written from the paper, not a copy of it.

## 1. Geometry (Fig. 1 of the paper)
- M₁: fluid-saturated **nonlocal fissured (double) porous** layer, thickness H, on top.
- M₂: **nonlocal flexomagnetic** (piezomagnetic + flexomagnetic) half-space below.
- x-axis vertically downward, SH waves travel along y, displacement only in z.
- Interface x = εh(y), parabolic dip of maximum depth H₀ and span s, ε = H₀/s ≪ 1:
  εh(y) = H₀(1 − 4y²/s²) for |y| ≤ s/2, and 0 for |y| > s/2 (eq. 1).
- Point source at depth x = d_s > H₀ inside M₂.

## 2. Porous layer M₁
- Double porosity after Pride & Berryman (matrix pores + fissures), Eringen nonlocal law with parameter a₁:
  (1 − a₁²∇²)τ = τᴸ (eqs. 5–7, 14–16).
- Equations of motion with densities ρ₁…ρ₄, tortuosities, porosity Φ = φ₁ + φ₂ (eqs. 17–19).
- Reduced SH equation (eq. 20):

$$\mu\,(u^{(1)}_{z,xx}+u^{(1)}_{z,yy}) = (1-a_1^2\nabla^2)\,\rho_7\,\ddot u^{(1)}_z,\qquad \rho_7=\rho_1+\rho_5+\rho_6$$

## 3. Flexomagnetic substrate M₂
- Constitutive laws with Eringen nonlocality a₂ for stress, **higher-order stress** τ_ijk (strain-gradient term with length l) and magnetic induction (eqs. 11–13, 21–23). Strain/strain-gradient coupling neglected.
- Equation of motion after Sidhardh & Ray: (τ_ij − τ_ijk,k),j = (1 − a₂²∇²)ρ₂ ü_i (eq. 24); Gauss law B_i,i = 0; H_i = φ,i.
- Coupled SH equations (eqs. 27–28):

$$c_{44}\nabla^2 u^{(2)}_z + e_{15}\nabla^2\phi - f_{41}(\phi_{,xxy}-\phi_{,yyy}) = (1-a_2^2\nabla^2)\rho_2\ddot u^{(2)}_z$$
$$-\mu_{11}\nabla^2\phi + e_{15}\nabla^2 u^{(2)}_z + f_{41}(u^{(2)}_{z,xxy}-u^{(2)}_{z,yyy}) = 0$$

(μ₁₁ here = the magnetic permeability coefficient of eq. 28.)

## 4. Method
1. Time-harmonic e^{iωt}, Fourier transform in y (eqs. 29–33).
2. Solutions: cos/sin(β₁x) in M₁; e^{−m₁x}, e^{−m₂x} plus source terms in M₂ (eqs. 34–36).
3. Coefficients expanded to first order in ε: A ≈ Ā + εA′ (eq. 37); e^{±Ξεh} ≈ 1 ± Ξεh, sin ≈ arg, cos ≈ 1 (eq. 38).
4. Boundary conditions:
   - traction-free top, τ_zx^(1) = 0 at x = −H (eq. 39);
   - **magnetically shorted interface**, φ = 0 at x = εh(y) (eq. 40);
   - traction continuity including higher-order stresses and εh′(y) terms (eq. 41);
   - **perfect bonding**, u_z^(1) = u_z^(2) at x = εh(y) (eq. 42).
5. O(1) and O(ε) parts give **8 linear equations / 8 unknowns** (eqs. 43–47).
6. Parabolic profile transformed; Bessel J₃/₂ and large-s asymptotics (eqs. 49–52).
7. Complex frequency relation (eq. 54):

$$E_0(k_1)\left[1-\frac{4H_0\,\Upsilon(k_1)}{3\pi(\Delta_1+\Delta_2)}\right]=0,\qquad k_1=k_r+ik_i$$

   Real part → dispersion (eq. 55), imaginary part → attenuation (eq. 56).

## 5. Validation cases in the paper
- Case I: no nonlocality, no fissure porosity, isotropic substrate without flexo/piezo → poroelastic layer over irregular isotropic half-space (matches Saini & Kumar).
- Case II: plus no porosity → isotropic layer over irregular half-space (matches Acharya & Roy, no magnetoelasticity).
- Case III: plus flat interface → classical Love wave equation (eq. 59).

## 6. Results reported (Figs. 2–9)
- Fig. 2: phase vs **group velocity** comparison (dispersion and damping).
- Effects of H₀/H, d_s, porosity Φ, flexomagnetic coefficient f₄₁, nonlocal parameters a₁, a₂.
- Fig. 9: Sandstone over CoFe₂O₄, BaTiO₃, PZT-2.

## 7. Conclusions (paraphrased)
- Larger H₀/H → larger velocity change and stronger attenuation, mostly in mode 1.
- Deeper source → more stable propagation, later onset of dispersion.
- More porosity → lower velocity, more attenuation.
- Flexomagnetic coupling adds modulation and dissipation, mainly at high frequency.
- Nonlocality modifies dispersion and increases attenuation, especially in higher modes.
- Mode 1 is the most sensitive to parameter changes.

## 8. What AMM 2026 does NOT have (room for new work)
- Imperfect (spring-type) mechanical or magnetic bonding.
- Magnetically open interface (only φ = 0 is used).
- Strain gradient in the porous layer (layer is pure Eringen).
- Micro-inertia in either medium.
- Zero-group-velocity / cut-off analysis.
- Independent numerical check (FEM).
