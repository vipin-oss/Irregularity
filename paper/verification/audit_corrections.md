# Corrections after the independent numbers audit (private record, not part of the manuscript)

Baseline: `a2b2cfac` (branch `q1-presentation-polish`). An independent read-only audit (branch `arena/51668165-irregularity`, file `INTERNAL_QC/CORRECTNESS_AUDIT.md`, commit `28845e3`) reported 11 findings plus 6 items without stored evidence. Each finding was re-checked here against the raw data before any change. No calculation, figure or table value other than the Table S3 display was changed; only statements that disagreed with the stored data were corrected.

## Confirmed and corrected

| ID | Location | Before | After | Evidence |
|----|----------|--------|-------|----------|
| F-01 | sec4 (modal tracking) | MAC above 0.9999 for every mode; highest mode disappears at larger depth | MAC above 0.99 up to d = 0.3h; smallest value 0.9917 (upper pair, detuned) | `mech_detuned.json` minmac 0.99532 / 0.99168 / 0.99892; the 0.99998 value is the material-interpolation continuation, a different test |
| F-02 | sec5 Fig. 8c, sec6 item 2 | all-mode model within 3e-3 for s/lambda0 > 14 | 4e-3 | max 0.003122 at s = 16.5 (85 shared grid points) |
| F-03 | sec5 Fig. 8d | within 0.004 for s/lambda0 >= 14 | 0.005 | max 0.004168 at s = 42.5 |
| F-04 | sec5 Fig. 14d | radiated 0.002 to 0.05 at widths 13 and 18.5 | 0.002 to 0.07 | `freq_x34.csv`: s = 13 up to 0.0664, s = 18.5 up to 0.0486 |
| F-05 | sec5 Fig. 6c | white area below 0.896 | below about 0.89 | `disp.npz`: M4 first valid at Omega = 6.775 (r in 0.889 to 0.892); the map grid starts at r = 0.9 |
| F-06 | sec5 materials | set A at s = 6.75: 0.8498 | 0.8494 (maximum 0.8498 at 6.66 kept) | `material_values.json` T_at_6p75 = 0.849403 |
| F-07 | Table S3 | radiated 1.0e-12 (display floor) | 8.7e-13 | `port_checks.json` 8.65e-13; floor removed in `make_supplement.py` |
| F-08 | Appendix B | 11.7 | 11.6 | `edge_analysis.json` 11.6466 |
| F-09 | sec5 Fig. 6c | largest value on the map at the edge, s = 40 | about 0.875 at s = 36 to 40 | map maximum 0.87538 at (0.9167, 36); (0.90, 40) = 0.87498 |
| F-10 | sec5 width scan | radiated about 0.23 and about 0.06 | 0.23 to 0.26 and 0.06 to 0.07 | `scan/x34_H0.3.csv`, incident M3 |
| F-11 | sec5 width scan | s/lambda0 = 6.7 | 6.75 | grid maximum at 6.75 |

## Items without stored evidence: recomputed here and stored

| ID | Result | Stored in | Outcome |
|----|--------|-----------|---------|
| U-01 | metallised wavenumbers (7.2388, 6.2635, 5.6321, 4.8884); largest change 7.5 % | `data/metal_wavenumbers.json` (`chk20_metal_k.py`) | 6.2636 corrected to 6.2635, "up to 8 %" to "up to 7.5 %" |
| U-02 | 3x3 grid about the refined set-A peak: centre 0.9711, neighbours 0.9361 to 0.9678 | `data/grid3x3_long.json` (`chk18_grid_setB.py`) | text 0.9349 to 0.9682 corrected to 0.936 to 0.968 |
| U-03 | ablation at the reference frequency: 0.0473, 0.2089, 0.0106, 0.4648 and the pair and SEM values | `data/ablation.json` (`chk19_ablation.py`) | text confirmed, no change |
| U-04 | set B, M1 to M2, s = 6.75, same geometry and frequency: 0.5023 | `data/setB_x12_s6p75.json` (`chk18_grid_setB.py`) | text 0.49 corrected to 0.50 |

## Not changed

- U-05 (first maximum displaced "about 0.1 pi"): the stored phase data start at s = 20; the value follows from extrapolating the measured slope (about 0.12 pi). Left as written; still not stored.
- U-06 (radiated 0.0194 to 0.0200 on all meshes): the coarse-mesh radiated power is not stored. Left as written; the four finer meshes lie in 0.01939 to 0.01997.
- The audit's equation checks (Sec. 2 and 3, Appendices A to C) found no error and were not re-derived here.

`verify_numbers.py` now checks 31 numbers and all agree.
