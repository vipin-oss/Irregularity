# Temperature pilot (report: docs/27_temperature_pilot.md, branch temp-sweep-pilot)
Set-B PZT-4 layer at the 11 temperatures (20-120 C) of the corrected Tang and Cao table; substrate and all other
constants fixed (no temperature data). materials.py and wp5_closure/common6.py are not changed.
Run from this folder (single thread is set by common_t.py):
- step1_flat.py: flat-guide (SAFE) b1-b2 gap and trapped-mode count at r = 1.0847 -> out/step1_flat.*
- step2_sem.py: one-dip SEM at 20, 70, 120 C (paper-1 width, s(T) rule, width scan) -> out/step2_* (stops if Step 1 failed)
Input: tang_cao_tableI_full_corrected.csv (unchanged copy of the owner's file; units c 1e10 N/m2, e C/m2, eps^S/eps0).
