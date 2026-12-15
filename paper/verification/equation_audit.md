# Equation-by-equation audit of the manuscript model (2026-12-15)
Status: OK = consistent with the code and with an independent derivation done here; NOTE = wording or definition tightened; no item needed a numerical change.

| # | Item | Check performed | Result |
|---|---|---|---|
| 1 | Constitutive relations, sign of the potential terms | E=-grad(phi), H=-grad(psi) give sigma=C S + e^T grad(phi) + h^T grad(psi); D=eS-eps grad(phi); B=hS-mu grad(psi). The Q-block symmetry Q_ab^T=Q_ba, which this requires, is asserted at run time in `fe2d.qmat` and holds for both data sets. | OK |
| 2 | Rotation of the layer tensors | Poling axis = R e3 = (0,-sin g, cos g), rotation about x1 (materials.tensors). The substrate is not rotated. In the substrate the plane x1-x2 is the isotropy plane, so its u3 decouples from (u1,u2) there. | OK; stated in the text |
| 3 | Balance equations | rho w^2 u_i + sigma_ij,j = 0; D_i,i = 0; B_i,i = 0 (quasi-static). Weak form has no body force. | OK |
| 4 | Surface and interface conditions | Free surface: sigma_i2 = D_2 = B_2 = 0. Perfect bond: continuity of u, phi, psi and of the normal flux; in the mapped weak form this is satisfied by a single global node set. | OK |
| 5 | Time-averaged power | Energy balance dU/dt = d_j(T_ij v_i - phi D_j,t - psi B_j,t) ... gives P = (w/2) Im(u* sigma_1 + phi* D_1 + psi* B_1). Derived with e^{-iwt}; the same sign appears for all three terms. Positive for all trapped modes of both sets (audit_modes.json). | OK |
| 6 | SAFE eigenproblem and nodal flux | Weak form of Eq. (strong) with u=W(x2)e^{ikx1} gives l^2 K11 + l(K12-K12^T) - (K22 - Om^2 M) with l=ik, and flux (l K11 + K12)W. Re-derived. | OK |
| 7 | Biorthogonality of the reciprocity form | J(W_i, W_pair(j)) for all trapped modes: off-diagonal max 1.5e-13, diagonal min 0.71; mirror pairing |k_b+k_f| < 1e-13. | OK |
| 8 | Power orthogonality of distinct trapped modes | W_i^H F_j - F_i^H W_j: max 4.7e-7 (set A, M1-M4), 1e-9 for the upper-pair frequency. | OK |
| 9 | Modal radiation condition | Exact for the discrete cross-section when all 2N modes are retained (outgoing set); PML modes enter with decay. Reflection/radiated bookkeeping R=1-sum(T+R) valid because the PML absorbs only outgoing waves. | OK |
| 10 | Reciprocity T_mn=T_nm | Defect 1e-8 or less for short dips; 2e-4 for the long x34 dip with Ls=3 and 1.2e-5 with Ls=4.5, so the larger value is truncation of the substrate, not a defect of the formulation. | NOTE: reported as a truncation effect |
| 11 | Coupled-local-mode equation and C_nm | Projection by the bilinear form J (not sesquilinear) is correct because J pairs a mode of wavenumber k with the one of -k (item 7). Dimension of C: 1/length per unit slope. Derivation written out in Appendix A. | OK |
| 12 | Asymptotic estimate | Each end contributes (4H0/s) C(0)/(i Dk) by one integration by parts, the two ends have opposite sign of d', so the largest sum over one phase period is 2x. Gives E = 8 H0 |C(0)| /(lambda0 |Dk(0)|) with lambda0=2pi/k_ref. It is the leading-order envelope of the period maxima under weak coupling, large s and sharp edges; it is not a bound. Previous wording "conversion decays as the inverse square" replaced everywhere by "the envelope of the interference maxima approaches". | NOTE: wording corrected |
| 13 | Width convention | s = (s/lambda0)/kt_ref with kt_ref and lambda0 fixed by set A at the reference frequency; both data sets therefore use identical physical widths. Stated in the text. | NOTE |
| 14 | Edge-rounded profile | C1 quadratic blend with half-width f s/2; changes the support, hence the interference phase; text says so. | OK |
| 15 | Material tables | Table values re-read against `materials.py`, `tang_cao` and `dataset2.py`; c66=(c11-c12)/2 holds for both layers and for the substrate. | OK |
| 16 | Figure 8 (reduced model) | Upper and lower panels of the x34 case now both show the M4 power for M3 incidence. | corrected |
| 17 | Map plots | Gouraud interpolation replaced by cell-wise (nearest) shading so no value is interpolated; contour lines of the sampled grid added. | corrected |

## Addendum (revision stage)
- Edge-phase finding: with Born-integral checks, maxima of the isolated-pair conversion lie near odd multiples of pi in the accumulated phase difference, with an offset growing from 0.11 pi to 0.77 pi over eight maxima (nodes 0.26 pi to 0.78 pi). The edge-term asymptotics converge slowly because k and C vary near the edges.
- The estimate is now written |t_mn| ~ (4 H0 |C(0)| / (s |dk(0)|)) |1 + exp(i dphi)|; the earlier sin^2 form with opposite-sign edges was wrong and is removed. The 1/s^2 period-maximum envelope is a leading-order estimate, not a law or bound.
- Extended x34 set A long map finished (branch absent at r = 0.88, 0.89, 0.96); highest sampled 0.9586 at r 0.92, s/lambda0 58; local search 0.9706.
- No numerical inconsistency found; the manuscript sections cross-reference by label (no hard-coded section numbers).
