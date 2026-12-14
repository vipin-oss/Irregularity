#!/bin/sh
# usage: sh run_scans.sh   (start it once per CPU core; workers share the job list through lock files)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 scan.py x34 0.3 x34 0.1 x12 0.1 liu075 0.3 liu10 0.3 x12 0.3 iso05 0.3 liu075 0.1 liu10 0.1 iso05 0.1 >> out/scan_log.txt 2>&1
