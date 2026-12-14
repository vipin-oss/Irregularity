# WP5: perturbative thermal sensitivity (report: docs/17_WP5_report.md)

Run from this folder with `OMP_NUM_THREADS=1`. Needs numpy, scipy, pandas, matplotlib.

| command | output |
|---|---|
| `python3 test_modes.py` | `out/test_modes.txt` (exact thermal modes vs independent 6-field SAFE) |
| `python3 freq_low.py` | `out/freq_low.txt/.csv` |
| `python3 freq_opt.py` | `out/freq_opt.txt` |
| `python3 predict.py x12` (also `x34`, `liu075`; 10-20 min each) | `out/predict_CASE.txt/.csv` |
| `python3 strongest.py` | `out/strongest.txt` |
| `python3 figures5.py` | `figs/` |

In the CSV files `dT` is the change of partner power (not a temperature); the temperature step is part of the `variant` name.
Thermal constants are assumed. The "R" runs use the 2D solver with a modified operator and contain no heat conduction.
