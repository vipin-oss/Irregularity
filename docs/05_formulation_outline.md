# Chosen problem: formulation outline

**Working title.** SH waves in a nonlocal strain-gradient fissured porous layer imperfectly bonded to a flexomagnetic substrate across a parabolic interface.

Same geometry, notation and method as AMM 2026 (`01_base_paper.md`): Fourier transform in y, first-order perturbation in ε = H₀/s. Only the changes below are new, and **each has a switch** that turns it off.

## What is new (and what is not)
- New: strain gradient (l₁) and micro-inertia (η₁) in the porous layer; micro-inertia (η₂) in the substrate; imperfect mechanical (K_T) and magnetic (K_M) bond on the curved interface; magnetically open interface as a second case; zero-group-velocity (ZGV) and cut-off analysis; FEM check.
- Not new (already in AMM 2026): strain-gradient higher-order stress in the flexomagnetic substrate; phase vs group velocity plot (Fig. 2).

## 1. Geometry
Layer M₁ (nonlocal fissured porous, thickness H) over half-space M₂ (nonlocal flexomagnetic). x down, waves along y. Interface x = εh(y), εh(y) = H₀(1 − 4y²/s²) for |y| ≤ s/2, else 0. Point source at x = d_s in M₂.

## 2. Porous layer M₁ — nonlocal strain gradient (new)
Replace (1 − a₁²∇²)τ = τᴸ by

$$(1 - a_1^2\nabla^2)\,\tau_{zi}^{(1)} = (1 - l_1^2\nabla^2)\,\tau_{zi}^{(1)L}$$

Equation of motion with micro-inertia (replaces AMM eq. 20):

$$\mu\,(1 - l_1^2\nabla^2)\nabla^2 u_z^{(1)} = (1 - a_1^2\nabla^2)\,\rho_7\left(\ddot u_z^{(1)} - \eta_1^2\nabla^2\ddot u_z^{(1)}\right)$$

After Fourier transform this is a **4th-order ODE in x** → two vertical wavenumbers β₁, β₂ in the layer. Needs one extra condition per boundary: zero double stress at x = −H; continuity of u_{z,x} (or zero double stress) at the interface. To decide during derivation.

## 3. Flexomagnetic substrate M₂ — micro-inertia (new)
Keep AMM eqs. (21)–(23), (28). Change eq. (27) to

$$c_{44}\nabla^2 u_z^{(2)} + e_{15}\nabla^2\phi - f_{41}(\phi_{,xxy} - \phi_{,yyy}) = (1 - a_2^2\nabla^2)\,\rho_2\left(\ddot u_z^{(2)} - \eta_2^2\nabla^2\ddot u_z^{(2)}\right)$$

Decaying roots m₁, m₂ and source terms keep their form with modified coefficients.

## 4. Imperfect interface at x = εh(y) (new)
AMM 2026: perfect bond (eqs. 41–42) and shorted interface φ = 0 (eq. 40). Replace by:
- Mechanical spring bond: traction continuity as in eq. (41), displacement jump set by K_T.
- Magnetic bond, two cases: **shorted** (φ = 0, as AMM) or **open**, where the layer carries φ₁ with ∇²φ₁ = 0 and the flux jump is set by K_M.

$$\tau_{zn}^{(1)} = K_T\left[u_z^{(2)} - u_z^{(1)}\right],\qquad B_n^{(2)} = B_n^{(1)} = K_M\left[\phi^{(2)} - \phi^{(1)}\right]$$

The normal n follows the curved interface, so every condition gets εh′(y) terms, as eq. (41) does.

## 5. Solution steps
1. Fourier transform in y; solve ODEs: two terms in M₁ (β₁, β₂), two decaying terms + source terms in M₂, and φ₁ in M₁ for the open case.
2. Expand coefficients A ≈ Ā + εA′; small-ε approximations of AMM eq. (38).
3. Apply BCs; collect O(1) and O(ε). Unknowns grow from 8 to about 12 (shorted) or 14 (open).
4. Same parabolic transform and Bessel J₃/₂ asymptotics (AMM eqs. 49–52) → frequency relation of the same shape as eq. (54) with new Δ, Υ.
5. Real/imaginary parts → dispersion/attenuation. c_g = dω/dk by implicit differentiation; locate ZGV points and cut-off frequencies.

## 6. Validation chain

| Step | Limits applied | Must reduce to |
| --- | --- | --- |
| V1 | K_T, K_M → ∞, shorted, l₁ = η₁ = η₂ = 0 | AMM 2026 eq. (54); overlay its Fig. 3 curves with the same data |
| V2 | V1 + AMM Cases I–III | Saini & Kumar; Acharya & Roy; classical Love wave relation |
| V3 | H₀ = 0, K_T finite, no flexo/porosity | Known flat imperfect-interface Love wave relation |
| V4 | Full model, one small H₀/H | COMSOL eigenfrequency run, within a few per cent |

## 7. Results to plot
- Dispersion and attenuation vs K_T and K_M; shorted vs open.
- l₁, η₁, η₂ next to a₁, a₂: where gradient stiffening beats nonlocal softening.
- Group velocity per mode, ZGV points.
- Sensor sensitivity: ∂c/∂K_T (debonding detection).
- Material pairs as in AMM Fig. 9 (Sandstone over CoFe₂O₄, BaTiO₃, PZT-2).
