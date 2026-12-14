# WP5 closure checks (report: docs/19_closure.md)
Run from this folder with OMP_NUM_THREADS=1.
- tc_corrected.py: temperature scenario with the corrected Tang-Cao table -> out/tc_corrected.*
- dataset2.py <case>: second PZT-4 data set (levels A-D, mode identity) -> out/ds2_*
- liu_local.py: local frequency/width search for liu075 -> out/liu_local.txt
- extra.py: strongest point, both sets -> out/extra.txt; extra2.py: width patterns at each set's crossing -> out/extra_nodes.txt
- edge2.py: sharp vs rounded edges -> out/edge2.*
- verify2.py: convergence and independent solver for the TC20 x12 optimum -> out/verify2.txt
