# WP3: PZT4C dispersion, mode tracking, multimode scattering by the parabolic dip, thermal trends

Report: `docs/13_WP3_report.md`. Branch `wp1-solver-validation`.

**Data set:** every WP3 script uses the layer data set `PZT4_CLEVITE` (consistent PZT-4, approved 2026-12-13,
docs/12) on CoFe2O4. The historical mixed set `PZT4` (called PZT4_HIST here) is unchanged in `materials.py` and is
used only to reproduce WP1/WP2. The first line of every output file names the data set; every figure title does too.
Thermal constants and the MGT K* are assumed inputs (see the report, section 6).

| file | purpose | outputs (out/) |
|---|---|---|
| `common3.py` | data-set selection (`DATASETS`, `media3`, `header`) on top of `../wp1/common.py` | |
| `gamma_crossings.py` | A1: gamma 0 -> 45 continuation of Liu's mode (MAC tracking); A2: avoided crossings 1-2, 3-4 | `gamma_crossings.txt`, `crossings_tracks.csv`, `../wp3/fig_A_*.png` |
| `fe2d.py` | 2D GLL spectral-element dip solver, SAFE modes of the flat section, exact modal radiation conditions, PML, Schur cascade, residuals | |
| `run_scatter.py CASE` | scattering for CASE in iso05, liu075, x12, liu10, x34; `convergence` for refinement and closed-guide checks | `scatter_<case>.txt/.csv`, `scatter_convergence.txt` |
| `pml_study.py CASE` | truncation (PML, substrate depth) study, x12 and x34 | `pml_study_<case>.txt` |
| `conv_extra.py CASE` | p/h refinement at liu10 and x34 | `conv_extra_<case>.txt` |
| `thermal_trends.py` | delta = -Im c/Re c through the 1-2 crossing, Fourier, LS, MGT, sets A and B | `thermal_trends.txt/.csv` |
| `make_figs.py` | figures B and C | `fig_B_scatter.png`, `fig_C_thermal.png` |

`out/before_fix/` keeps the first scattering runs made before the mode-direction fix of report section 4.6.
Run with `OMP_NUM_THREADS=1`; more than three scattering jobs at once can run out of memory (16 GB) on the largest
PML variant.
