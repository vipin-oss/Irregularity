# Paper 2: source of each equation (2026-12-19)

Branch `paper2-submission-ready`. Equation numbers are those of the clean build of `paper2/manuscript/main.tex` on this branch. "Derived here" means the relation is the author's own step and the manuscript says so. "Ref. P1" is the earlier model of this project, entry `Gupta2026P1` in `refs.bib` (placeholder, author to complete).

| Eq. | Label | Relation | Source cited in the text |
| --- | --- | --- | --- |
| 1 | eq:dip | Parabolic dip profile of the interface | Gupta2026AMM, Saini2024 |
| 2 | eq:eps | Slope, curvature and small parameter ε = H0/s | derived here (differentiation of Eq. 1) |
| 3 | eq:sig | Constitutive relations of the piezoelectric layer and piezomagnetic half-space | Tiersten1969, Liu2008, Calas2008 |
| 4 | eq:DB | Electric displacement and magnetic induction (same display as Eq. 3) | Tiersten1969, Liu2008, Calas2008 |
| 5 | eq:bal | Balance of momentum, Gauss laws (quasi-static) | Tiersten1969, Du2007 |
| 6 | eq:c0 | 6mm material matrices in Voigt form | Bond1943, Tiersten1969 (Voigt form and 6mm matrices); Liu2008, Calas2008 (piezomagnetic matrix) |
| 7 | eq:R | Rotation matrix for the inclined poling axis | Bond1943 |
| 8 | eq:rot | Rotated stiffness, piezoelectric and dielectric tensors | Bond1943 |
| 9 | eq:bond | Bond transformation in Voigt form | Bond1943 |
| 10 | eq:strong | Strong form of the anti-plane problem in the rotated frame | derived here; same form as in Ref. P1 |
| 11 | eq:Q | Entries of the 5x5 matrices Q_ab | derived here, part of Eq. 10 |
| 12 | eq:flux | Generalised flux J_a | derived here, part of Eq. 10; shown in the text to equal Eqs. 3-5 row by row |
| 13 | eq:surf | Conditions on the free surface | Chattopadhyay2008, Gupta2026AMM |
| 14 | eq:int | Welded interface conditions | Chattopadhyay2008, Gupta2026AMM |
| 15 | eq:mode | Guided mode ansatz in the flat guide | Rose2014, Gupta2026P1 |
| 16 | eq:speeds | Phase and group speed | Rose2014, Gupta2026P1 |
| 17 | eq:power | Time-averaged power flux of a mode | Tiersten1969, Gupta2026P1 |
| 18 | eq:pout | Power outside the trapped modes | derived here |
| 19 | eq:Kab | SAFE matrices with GLL spectral elements and PML stretching | Patera1984 (GLL), CollinoTsogka2001 and Treyssede2014 (PML), Bartoli2006 and Treyssede2014 (matrices) |
| 20 | eq:safe | Quadratic SAFE eigenproblem | Gavric1995, Bartoli2006, Treyssede2014 |
| 21 | eq:lin | Linearisation of the quadratic eigenproblem | Bartoli2006 |
| 22 | eq:F | Power flux from the SAFE eigenvectors | TreyssedeLaguerre2013 |
| 23 | eq:state | First-order state form y' = H y | PagneuxMaurel2006, TreyssedeLaguerre2013 |
| 24 | eq:Jform | Bilinear form J | PagneuxMaurel2006, Gupta2026P1 |
| 25 | eq:orth | Bi-orthogonality of modes | PagneuxMaurel2006, Gupta2026P1 |
| 26 | eq:norm | Unit-power normalisation | TreyssedeLaguerre2013, Gupta2026P1 |
| 27 | eq:recip | Reciprocity relation | Achenbach2004 |
| 28 | eq:C1 | State equation on the dip, y' = [H(d) + d' H1 + d'^2 H2] y | PagneuxMaurel2006, Gupta2026P1 (mapping); coupled-mode background SnyderLove1983, HausHuang1991 |
| 29 | eq:expand | Local-mode expansion of the field | SnyderLove1983, PagneuxMaurel2006 (added on this branch) |
| 30 | eq:cm | Coupled local-mode equations | SnyderLove1983, Gupta2026P1 |
| 31 | eq:C | Coupling coefficient C_nm | obtained in the projection shown in the text; same form in PagneuxMaurel2006, Gupta2026P1 (added on this branch) |
| 32 | eq:scale | Scaling relation k_n(d; Ω) | derived here |
| 33 | eq:phase | Accumulated phase Δφ = κ̄ s | derived here (integrals by Gauss-Legendre, SuliMayers2003) |
| 34 | eq:envelope | Removal of the free phase (Born set-up) | SnyderLove1983 |
| 35 | eq:born | First Born iteration | SnyderLove1983 |
| 36 | eq:theta | Coupling strength Θ and the bound P_Born ≤ Θ² | derived here |
| 37 | eq:best | Best operating point on the local grid | defined here; evaluated with the full solution (modal DtN ports, PagneuxMaurel2002, Gupta2026P1) |
| 38 | eq:eta | Ratio η of the re-tuned frequency | defined here |
| 39 | eq:srule | Width rule s(T) | defined here (cut-offs by bisection, SuliMayers2003) |
| 40 | eq:ref | Reference non-dimensional frequency and wavelength | Gupta2026P1 (values in Section "Data and calculations") |

Numerical tools named in the Method section without an equation number: Simpson, Gauss-Legendre, midpoint and trapezoidal rules, cubic splines and bisection (SuliMayers2003); modal assurance criterion (Pastor2012); group speed from the energy velocity (Biot1957, Gupta2026P1); modal Dirichlet-to-Neumann port (PagneuxMaurel2002, Gupta2026P1).
