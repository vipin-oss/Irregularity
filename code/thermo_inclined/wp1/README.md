# WP1: flat-interface solver check, root finding and mode tracking

Work package 1 of the review roadmap (docs/09_independent_review_and_Q1_roadmap.md). The report is
docs/10_WP1_report.md. Nothing in `..` (the old solver and its outputs) was changed; the old outputs
are fixed by `baseline/MANIFEST.txt` (sha256).

Run from this folder with Python 3, numpy, scipy, matplotlib.

| File | What it does | Output |
| --- | --- | --- |
| `solver_v2.py` | Same physics as `../solver.py` (imports its field matrix, boundary vectors and heat law). New: balanced QZ for the partial waves, decay test Im(kp) > 0, analytic secular function, Muller with convergence status, smallest singular value of the scaled boundary matrix, mode shapes and exact depth integrals (`Mode`), MAC | - |
| `collocation.py` | Independent Chebyshev collocation solver (heat off) | - |
| `common.py` | Paths, media(gamma, thermal, dT), limiting speed | - |
| `tracking.py` | All trapped roots at a k~; branch linking by MAC + Hungarian assignment with adaptive step; tracking in gamma | - |
| `check_independent.py` | A rotation invariants and symmetries; B gamma = 90 closed form; C collocation vs partial waves; D field residuals | `out/check_independent.txt` |
| `check_fd_refine.py` | Section D repeated with finite-difference step h/100 to h/100000 | `out/check_fd_refine.txt` |
| `check_numerics.py` | Error floor vs heat effects; decay rule for complex k; temporal vs spatial attenuation | `out/check_numerics.txt` |
| `investigate_45.py` | gamma = 45: all branches, k~ 0.5 to 1.25, step 0.005 adaptive; gamma tracking at k~ = 0.75, 1; profiles | `out/investigate_45.txt`, `out/investigate_45_tracks.csv`, `fig_45_branches.png`, `fig_45_profiles.png` |
| `dispersion_maps.py G` / `plot` | Full trapped spectrum for gamma = G, coloured by integrated SH fraction | `out/map_gG.txt/.csv`, `fig_dispersion_maps.png` |
| `rerun_scans.py gamma/laws/dT` | Old scan_gamma, compare_laws, scan_dT redone with v2 and tracking | `out/rerun_*.txt` |
| `rerun_irregular.py G dT` | Old scan_irregular redone: per-node checks, excess attenuation, MAC along the dip | `out/rerun_irregular_g*_dT*.txt` |

`*.log` files in `out/` are the raw console output of the same runs.
