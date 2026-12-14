# WP4 verification addendum (after GPT review: CONDITIONAL PASS, 2026-12-14)

Branch `wp1-solver-validation`. Code, outputs and figures: `code/thermo_inclined/wp4_addendum/` (paths below are relative to it).
No WP1–WP4 program, output or figure was modified. No manuscript text. Heat off; PZT4_CLEVITE / CoFe2O4, γ = 45°.
Nothing here is experimental validation.

## 0. Outcome

| review point | result |
|---|---|
| 1 reduced model | Algebra consistent; O(d′²) and backward waves are negligible; the remaining error (up to 0.17 in amplitude at s/λ = 3) is not bounded rigorously |
| 2 edge asymptotics | Confirmed at large widths (ratio 1.00–1.03 at s/λ = 1600); at practical widths it is only an order-of-magnitude guide |
| 3 frequency | Peaks and nodes move smoothly with frequency; a **larger** maximum, 0.987, exists 10 % below the x12 crossing frequency |
| 4 gain / reciprocity | One negative value, a truncation artefact of a near-cut-off mode; no physical gain |
| 5 geometry | Sharp parabola stays primary; rounded edges are a different geometry |

## 1. Audit of the coupled local-mode model

### 1.1 Equations
State y = (W, F), F the consistent x1-flux. In coordinates that keep the interface fixed, ∂1 at fixed x2 is
∂1 − d′ g ∂2, with g = ∂x2/∂d. Inserting this in the semi-discrete weak form gives **exactly**

    y' = [ H(d) + d' H1(d) + d'^2 H2(d) ] y
    H1 y = ( h_W ,  G12^T W' + K12^T h_W + G22 W ),   h_W = -K11^-1 G12 W,   W' = K11^-1 (F - K12 W)
    H2 y = ( 0 ,  (G22b - G12^T K11^-1 G12) W )
    G12 = -∫ g N^T Q11 ∂2N,   G22 = -∫ g ∂2N^T (Q12+Q21) ∂2N,   G22b = +∫ g^2 ∂2N^T Q11 ∂2N

With y = Σ a_n Φ_n(d) and J(u,v) = W_u^T F_v − F_u^T W_v:

    a_n' = i k_n a_n + Σ_m J(Φ~_n, d' (H1 Φ_m − ∂Φ_m/∂d) + d'^2 H2 Φ_m) / J(Φ~_n, Φ_n) · a_m

Φ~_n is the mirror partner (−k_n). Backward modes are Ψ_n = (S W_n, −S F_n), S changing the sign of u1.
Code: `wp4/reduced.py` (`_norm` l.41, `_dK` l.58, `_couple` l.76, `solve` l.89) keeps H1 and forward modes;
`audit.py` (`Full`, `_dK2`, `run`) adds H2 and the backward modes.

### 1.2 Checks (`out/audit.txt`, `out/audit_liu075.txt`)
| item | result |
|---|---|
| J normalisation, J(Φ~_n,Φ_n) = ±2i | defect ≤ 4e-15 |
| gauge: diagonal of the H1 coupling (should vanish) | ≤ 5.5e-7 |
| forward block against `reduced.py` | identical |
| largest coupling forward–forward / forward–backward | 8.0 / 0.095 |
| largest H2 coefficient | 0.03 (multiplies d′² ≤ 0.21) |
| step halving; depth grid 41 → 81 | ≤ 5e-7; ≤ 2e-6 |

### 1.3 Residual, measured
The residual of the ansatz is r = d′ P⊥(H1Φ − ∂dΦ) a + d′² P⊥ H2Φ a, where P⊥ is the part outside the retained
modes. A rigorous error bound would also need a stability constant of the full operator; **none is derived**.
Instead the model was compared with the 2-D solution (scan mesh) in complex amplitude, largest difference over all
transmitted channels. A = `reduced.py`; B = plus H2; C = plus backward modes.

| case, H0 | s/λ | max \|d′\| | radiated (2-D) | error A | error C |
|---|---|---|---|---|---|
| x34, 0.3 | 3 | 0.45 | 0.260 | 0.169 | 0.170 |
| x34, 0.3 | 6.75 | 0.20 | 0.049 | 0.066 | 0.067 |
| x34, 0.3 | 14 | 0.10 | 0.016 | 0.036 | 0.036 |
| x34, 0.3 | 45 | 0.03 | 0.003 | 0.009 | 0.009 |
| x12, 0.3 | 3 | 0.37 | 0.043 | 0.026 | 0.027 |
| x12, 0.3 | 6.75 | 0.17 | 0.004 | 0.015 | 0.015 |
| x12, 0.3 | 57.75 | 0.02 | < 0.0001 | 0.001 | 0.001 |
| liu075, 0.3 | 12 | – | 0.013 | 0.011 | 0.012 |
| x34, 0.1 | 17 | 0.03 | 0.003 | 0.004 | 0.004 |

Adding H2 and backward waves changes the error by at most 0.0015. By elimination, the rest comes from coupling
outside the trapped set (radiation/continuum), plus the discretisation difference (about ±0.002). The error falls
with d′ and grows with radiation. The model is an **approximation**; use it quantitatively only where this table
(or a new comparison) supports it. Reflected power from variant C has the same order as in 2-D (≤ 3e-5).

## 2. Edge-jump asymptotics (`out/edge_asym.txt`, `figs/figA2_edge_ratio`)
Estimate: maximum partner power over one interference period ≈ (E/(s/λ))², E = 2|C(0)| 4H0 k̃/Δk(0), no fit.
The period maximum separates the envelope from the oscillation. Ratio of computed maximum to estimate:

| case, H0 | 50 | 100 | 200 | 400 | 800 | 1600 |
|---|---|---|---|---|---|---|
| x12, 0.3 | 0.78 | 1.21 | 1.14 | 1.03 | 1.01 | 1.00 |
| x12, 0.1 | 1.14 | 1.05 | 1.02 | 1.00 | 1.00 | 1.00 |
| x34, 0.1 | 0.62 | 1.17 | 1.25 | 1.07 | 1.01 | 1.00 |
| x34, 0.3 | 0.15 | 0.38 | 0.96 | 1.37 | 1.20 | 1.03 |
| liu10, 0.3 | 0.57 | 0.79 | 0.94 | 0.98 | 0.99 | 1.00 |

Values are from the coupled-mode model; the 2-D solution was computed up to 200 and differs from it by less than 1 %
in the period maximum.

**Correction to WP4 section 7.3:** the estimate was written as "|a| ≤ …". It is a leading-order asymptotic value,
**not an upper bound**: computed maxima exceed it by up to 37 % at finite width. Agreement to 3 % needs
s/λ of about 400 (x12, liu10), 800 (x34 H0 0.1) or 1600 (x34 H0 0.3).

**What smoothing changes** (second part of `out/edge_asym.txt`). The C1 blend also enlarges the dip support
(+5 % at f = 0.05, +18 % at 0.15, +43 % at 0.3, +100 % at 0.5) and shifts the interference phase. For f ≤ 0.15 the
shift is ≤ 0.014 cycles, so the changes there come mainly from the weaker edges; for f = 0.3–0.5 it reaches
0.8 cycles and edge strength and phase are mixed. Rounded-edge results are a sensitivity study of a **different
geometry**. The sharp parabola remains the primary geometry. The reduction is not monotonic at every width
(x34, s/λ = 95: 0.269 at f = 0, 0.314 at f = 0.15).

## 3. Frequency scan (`freq.py`, `out/freq_*`, `figs/figA1_frequency`)
H0 = 0.3, Ω/Ω0 from 0.90 to 1.10 (Ω0 = 5.449 for x12, 7.593 for x34), adaptive steps down to 0.00125 at three fixed
physical widths (first maximum, first minimum, second maximum at Ω0).

First maximum over width, width re-optimised at each frequency (value @ s/λ0, λ0 the reference wavelength):

| Ω/Ω0 | 0.90 | 0.95 | 1.00 | 1.05 | 1.10 |
|---|---|---|---|---|---|
| x12 | 0.987 @ 10.4 | 0.974 @ 8.1 | 0.850 @ 6.7 | 0.588 @ 5.7 | 0.351 @ 5.0 |
| x34 | 0.542 @ 12.8 | 0.709 @ 8.1 | 0.817 @ 6.8 | 0.306 @ 5.9 | 0.074 @ 2.7 |

- **Tunable:** peak and node positions move continuously with frequency. No jumps or spikes were seen.
- **x12 nodes stay near zero** (≤ 1e-6) at all five frequencies, moving from s/λ0 = 21.3 to 10.0.
  x34 minima are not true zeros (up to 0.043), as expected for a three-mode problem.
- **Sensitivity at fixed width:** ±1 % in frequency changes the partner power by at most 0.057 (x12) and 0.074 (x34).
- **New, larger maximum:** x12 at 0.90 Ω0, s/λ0 = 10.43: partner power **0.987**. Production p5, p6, p7 give
  0.98722 / 0.98722 / 0.98722, the independent solver 0.98785 (`out/verify_new.txt`). At 0.95 Ω0: 0.9741 and 0.9740.
  It is still rising at the lower end of the scan, so it is not claimed as a global maximum. The WP4 figure of 0.884
  was the maximum **at the five chosen frequencies** and should be quoted that way.
- At 0.95 Ω0 the deeper-substrate mesh detects an extra near-cut-off mode b3 that takes 0.002 which the shallower
  meshes count as radiation; the partner power is unaffected.
- x34 has no independent-solver check away from Ω0.

## 4. Negative radiation and reciprocity (`out/gain.txt`, `out/cutoff.txt`)
The heat-off system is passive, so gain is impossible; "radiated" is 1 − (guided), and its sign tests the numerics.

- 1400 scan points: **one** has a negative value (−6.4e-6): x12, H0 0.1, s/λ 100, **incident b3**, the mode just
  below cut-off that was already excluded from results.
- It is mesh-sensitive: −6e-6 (p5) and −1.0e-3 (p6) with substrate depth 3, but **+4.9e-3, +4.3e-3, +4.5e-3** with
  depth 4.5, 6, 9. So it is a truncation artefact: the depth-3 substrate does not hold the slowly decaying mode.
  Results for incident b3 of x12 stay unusable to better than a few 1e-3 (WP4 quoted them as not used).
- Incident b1 at the same point: radiated 1.0e-6 and partner 0.00529 on all depths.
- Reciprocity defect |T_mn − T_nm|: median 7e-9, 99th percentile 2e-6, maximum 7.8e-6 (x12, s/λ 3), falling to
  1.6e-6 on the p7 mesh. It is a discretisation tolerance, at least 100 times below the stated ±0.002.

## 5. Unresolved
1. No rigorous error bound for the coupled-mode model; the continuum coupling is not modelled.
2. The corner singularity exponent at the dip edges is still not derived.
3. Frequency behaviour below 0.90 Ω0 and above 1.10 Ω0, other depths and angles: not scanned.
4. No commercial-code or experimental comparison.
5. No literature/novelty check.

## 6. Recommendations for the perturbative thermal stage (not started)
1. Compute thermal local modes k_n(d) and couplings from the thermal flat-guide solver already used in WP3; keep
   the sharp parabola as primary.
2. Include both the real shift of Δk (uniform ΔT initial stress; it moves peaks and nodes) and Im k (damping).
   Report **differences** heat-on minus heat-off from the same model, so that the model error largely cancels.
   That cancellation is an assumption to be tested.
3. Restrict to widths and frequencies where section 1.3 shows small error (s/λ ≥ 14 for x34), and compare each
   thermal shift with that error before calling it significant.
4. Exclude near-cut-off incident modes.
5. State that thermal constants are assumed. There is no 2-D thermal reference; decide at review whether one is needed.
