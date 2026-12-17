# Paper 3 follow-up: preregistration for numerical sensitivity (17 December 2026 IST)

Independent FEM remains blocked by the repeated pip DNS failure. No independent shape results are available. The following tests concern the inherited SEM only; they do not substitute for independent FEM.

**Extrema sensitivity.** Use every fixed refined width in parent `out/independent_followup/refined_extrema.csv`, Omega=4.956508, set A, H0/h=0.3. Compare the recorded SEM power with two separate new discretisations: p=6 at unchanged epu=2; epu=3 at unchanged p=5. Keep all other scan settings and grade fixed. Use absolute partner-power differences; a point is stable for this test if both differences <= 0.005. Report all failures and maximum difference by profile, not relative errors at near-zero minima. No claim of minimum-position convergence, global optimum or theoretical convergence order.

**Wide elliptic.** At widths 60, 80, 100, compare the recorded grade-6 SEM with grade 4 and grade 8 (same scan settings), and p=6 with grade 6. Stable if all differences <= 0.005 at a width. Reassess whether the three selected rankings survive every tested variation, using the same historical parabolic and triangular SEM values only. This checks elliptic sensitivity, not the accuracy of the other two. Report failure rather than discard cases. No change to the previously failed H2 test or primary rank classification.

Run separately, 22 extrema and 9 wide computations, estimated under 20 minutes for each batch based on previous timings, stop if unexpectedly slow. Keep outputs under a new directory, do not replace earlier data. Numerical power is local and dataset-specific.
