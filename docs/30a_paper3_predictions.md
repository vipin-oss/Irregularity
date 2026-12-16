# Paper 3 — preregistered shape hypotheses

Recorded 2026-12-16T17:33:51.746Z (UTC), before any new scattering code or computation. Parent: `64a897537b2dae5b944e5a51f413b108d9fa8b56`. The immutable Git commit creating this file is the preregistration identifier (recorded by Git; a commit cannot contain its own hash).

## Question and scope
For the single symmetric dip in Paper 1, what controls the width-dependent conversion: accumulated adiabatic phase or shape-specific discontinuities? Use unchanged set A, heat off, inclined poling, and the author-specified lower-pair operating point. Use the Paper-1 reference wavelength, not an operating-frequency wavelength. Compare equal maximum depth and width, equal area, and equal accumulated phase separately. No global optimum, experimental claim or novelty claim.

## H1 — phase alignment
Use signed gap K(d)=Re(k_m-k_n), tracked continuously from the flat mode pair. For plotting use |phase|. For each normalised shape q(t), d=H0 q(t), compute k(d;Omega) from the scaled flat dispersion at Omega(1+d/h), divided by (1+d/h), and integrate K over t in [-1,1]. Compare with directly computed local modes to expose truncation differences. The accumulated phase per width is constant for each shape. Predict extrema are more closely aligned on phase than on width, not equality of powers. Predefined criterion: use corresponding interior minima/maxima in order (no cherry-picking or relabelling if an extremum disappears); require reduction of phase-normalised positional spread relative to width-normalised spread and residual median separation below 0.2 of a period. Failure of either condition, or missing corresponding extrema, refutes strong collapse. Report peak-height differences independently, including values at exactly matched phase. Near-unity transfer is not a weak-coupling regime.

## H2 — signed slope jumps
From Paper 1 Eq. (cm), set a_j=b_j exp(i integral k_j dx). In a continuously phase-aligned local basis with diagonal coupling removed by gauge (or treated consistently), neglect depletion and all other modes. Then b_n at the exit is approximately integral d' C_nm(d) exp(i phi(x)) dx, with phi'=K. Split into intervals where d' is smooth and integrate by parts:
```
I = - sum_j [d']_j C_nm(d_j) exp(i phi_j)/(i K(d_j))
    - integral_piecewise (d/dx)(d' C_nm/(i K)) exp(i phi) dx .
```
Here [d'] is right minus left, including zero slope outside the dip. For a symmetric dip phi(left)=0, phi(apex)=Phi/2, phi(right)=Phi. The parabolic jumps are +4H0/s at each edge, giving the edge term -(4H0/s) A0(1+exp(i Phi)) with A(d)=C_nm(d)/(i K(d)). The triangular jumps are +2H0/s, -4H0/s, +2H0/s, giving
```
I_tri = -(2H0/s) A0 (1+exp(i Phi)) + (4H0/s) A_H exp(i Phi/2)
      = (4H0/s) exp(i Phi/2) [A_H - A0 cos(Phi/2)] .
```
An overall sign depends on the phase/amplitude convention and does not affect power; the relative minus sign is essential. Check against direct first-order integration and the signed interior remainder. The paper's displayed positive parabolic term differs in overall sign from direct integration of exp(+i phi); compare in one convention, not by mixing signs. Terms have dimensionless amplitude. The triangular nodes may shift or disappear; the apex coupling must be complex/signed, not its absolute value. Only weak conversion, smooth intervals, a nonzero gap, large width and an isolated pair justify the approximation, and it has no rigorous bound. Predict the added apex term improves agreement at wide widths compared with edge-only triangle prediction. Refute if the signed term fails to improve median absolute power error against the direct first-order integral in the wide-width subset, or if full scattering shows persistent large errors even when weak-coupling conditions hold. Separate failure of the first-order model from failure of its boundary approximation. Do not clip predicted powers to unity.

## H3 — elliptic edge singularity
The mathematical edge slope diverges; treating it as a finite jump is invalid. The GLL geometry uses a polynomial interpolant through profile nodes, not the exact ellipse. Grade towards both support edges, with apex and edges on column boundaries. Vary grade, horizontal density and order independently; inspect actual smallest element and geometric interpolation error, and compare powers, reflection, deficit and reciprocity. Expect initial edge-resolution sensitivity, not a physical dependence on mesh. Refute the claim of appreciable sensitivity at tested widths if all successive and ungraded/refined partner powers differ by less than 0.005, with comparable diagnostics and geometry improvement. If successive refinements do not stabilise within that tolerance, mark unresolved; do not equate numerical sensitivity with singular physics. No finite-jump edge formula for the ellipse; an endpoint asymptotic analysis would be a separate approximation.

## Sequence and gates
1. Reproduce the specified parabolic operating point with original and profile-based solver before other shapes. Verify labels, reference wavelength, degree, geometry, material set and exact frequency against Paper 1.
2. Pilot at short, near-optimum and wider widths for each profile; compare p=5,6, horizontal density and elliptic edge grades; check direct PML and end-plane flux closure, reciprocity, PML and margin sensitivity. Independent scikit-fem geometry must be adapted independently (not relabelled SEM results); report if unavailable.
3. Only after successful pilot, sweep the lower pair; estimate actual cost from timed pilot and get author approval before any batch expected to exceed 20 minutes. Extend width sufficiently for weak-coupling assessment; upper pair optional. Use new files only in paper3; avoid overwriting evidence. Plot equal width, area and phase; matched widths should be solved directly rather than extrapolated.
4. A shape-specific effect is supported by differences at matched phase/area that exceed the observed numerical sensitivity; equal width alone is insufficient. Report all failures and unresolved cases. No additional mechanism is assumed merely from a near-equality of residual and deficit.

All numerical thresholds here are prospective decision criteria, not computed results. Paper 1 and Paper 2 validations are historical, not reproduced in this preregistration. No new DOI is cited.
