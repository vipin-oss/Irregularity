# WP4: dip-width scans, mechanism, independent check (report: docs/14_WP4_report.md)

Data: PZT4_CLEVITE / CoFe2O4, gamma 45 deg, heat off.  `pip install -r requirements.txt`; set OMP_NUM_THREADS=1.
Run from this folder.  Times are for 2 cores, 8 GB.

| step | command | output |
|---|---|---|
| tests (1 min) | `python3 test_wp4.py` | |
| WP3 regression | copy the repo elsewhere, run `wp3/run_scatter.py` for all cases there, `python3 regress_wp3.py COPY` | out/regression_wp3.txt |
| width scans (~1.5 h) | `sh run_scans.sh` (one per core; delete out/scan/.lock_* first) | out/scan/ |
| diagnostics | `python3 diagnostics.py` | out/scan_diagnostics.csv |
| coupled-mode model | `python3 mechanism.py` | out/mechanism.txt, out/mech/ |
| convergence | `python3 converge.py CASE H0` | out/conv/ |
| radiation from fluxes | `python3 radiation.py; python3 radiation_wide.py` | out/radiation*.txt |
| independent solver | `python3 run_indep.py`; maxima: `python3 run_indep.py liu075 0.3 12 x12 0.3 6.75 x34 0.3 6.75 x34 0.1 17` | out/independent* |
| edge study (~1 h) | `python3 edge.py` | out/edge.txt, out/edge.csv |
| figures | `python3 figures.py` | figs/ |

Core modules: `core.py` (solver, parameters SCAN and FINE), `reduced.py` (coupled modes), `indep.py` (independent FEM).
Run one memory-heavy job at a time on an 8 GB machine.
