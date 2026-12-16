# Independent FEM preregistration

Recorded 2026-12-16T18:00:13.136Z UTC; parent 9d73edd32e215ce6eee2abb83aa4e1f57b60b30b. No new FEM code or solve before this commit.

Gate: reproduce Paper 1 set A M1→M2 parabolic optimum (stored Omega=4.956295 and width=9.9145 to quoted precision, historical SEM 0.9876, finer FEM 0.9881); absolute difference from the newly evaluated SEM at that point must be <= 6e-4. Check the independent Bloch partner identification, mesh validity and material constants. Use the independent FEM mesh, not the SEM mesh; smaller horizontal/vertical mesh refinements may be required. If gate cannot be run or passed, stop FEM and do not run triangular or elliptic cases.

Then compare FEM to the unchanged Paper 3 SEM operating point (Omega=4.956508, H0/h=0.3, set A, fixed reference wavelength) at widths 4 and 9.915. Absolute partner power tolerance 5e-3 for each case, not merely average. The parent summary.json gives sensitivity ranges; the central baseline values below are from its underlying pilot.csv and matched reference rows, not the extrema of those ranges:

| Shape | width 4 baseline | width 9.915 baseline |
|---|---:|---:|
| Parabolic | 0.34224936894196717 | 0.9875556802573751 |
| Triangular | 0.21774189868248883 | 0.8478940878459612 |
| Elliptic | 0.4412722396484612 | 0.9211155145026798 |

Report all differences, mesh parameters, selected modes and any failure. Separate numerical agreement from physical validation; no COMSOL claim. New outputs only, preserve parent outputs. Power outside the trapped modes is not inherently physical leakage.
