# WP4 verification addendum (report: docs/16_WP4_addendum.md)
Reads wp4/ modules, writes only to out/ and figs/.  Same environment as wp4/requirements.txt, OMP_NUM_THREADS=1.
Times are for 2 cores.

| check | command | output |
|---|---|---|
| reduced-model audit (~9 min) | `python3 audit.py` (liu075 alone: `python3 audit_liu.py`) | out/audit*.txt |
| edge estimate at large widths (~20 min) | `python3 edge_asym.py` | out/edge_asym.* |
| frequency scan (~7 min each) | `python3 freq.py x12`, `python3 freq.py x34` | out/freq_* |
| new off-frequency maximum | `python3 verify_new.py` | out/verify_new.txt |
| reciprocity defect (~10 min) | `python3 gain.py` | out/gain.txt |
| negative radiation (near cut-off) | `python3 cutoff.py` | out/cutoff.txt |
| figures | `python3 figures_add.py` | figs/ |

out/audit.txt, out/gain.txt: the runs that produced them hit a 10-minute limit just before the last line(s).
audit.txt lacks only liu075 (in audit_liu075.txt); gain.txt lacks only the last mesh of x34 H0 0.1 s/l 100.
out/freq_x12.txt: one column label was corrected by hand after the run; numbers unchanged.
