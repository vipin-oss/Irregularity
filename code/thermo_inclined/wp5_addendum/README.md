# WP5 addendum (report: docs/18_WP5_addendum.md)

Run from this folder with `OMP_NUM_THREADS=1`. Needs numpy, scipy, pandas and about 7 GB of memory.

| command | output in out/ |
|---|---|
| `python3 bc_split.py` | flat stress under different static electric / magnetic conditions |
| `python3 test_static.py`, `python3 hx_check.py` | equilibrium field, traction check, mesh checks |
| `python3 test_waves.py`, `python3 margin_check.py` | field wave solver checks |
| `python3 shifts.py x12\|x34\|liu075\|strongest`, `python3 shifts.py x12 -100` | prestress shifts (reads wp5/out/predict_*.csv) |
| `python3 tempdep.py x12\|x34\|liu075\|strongest` | temperature-dependence scenario and +-1 % sensitivities |
| `python3 audit.py` | symmetry, biorthogonality, energy flux (uses wp5/safe6.py) |

In the CSV files `dP` is a change of partner power and `dT` is the temperature step in K. All thermal constants are assumed.
