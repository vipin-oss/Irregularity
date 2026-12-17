# Temperature as a tuning knob for the one-dip conversion (pilot, set B layer)

Branch `temp-sweep-pilot`, made from `paper2-lit-check` at 3e5d356. Not merged. Date 2026-12-17.

Note on numbering: docs/27 is also used on branch `paper2-closure` (`docs/27_paper2_closure_report.md`, the paper 2
closure report). This file is a different report; the number is shared, the names differ.

All numbers below are dataset-specific local numerical results for the paper-1 structure (inclined-poled PZT-4 layer
at 45° on CoFe2O4, parabolic dip H0/h = 0.3, heat off in the solver), copied from the output files named in each
section. They are not experimental results. No device is claimed and no optimum found here is claimed to be global.
No independent verification was run for this pilot: every number comes from the paper-1 SAFE/SEM code (one
discretisation), with one finer-mesh check of the flat-guide gap only.

## 1. Input and what is held fixed

* **Table.** `code/thermo_inclined/temp_pilot/tang_cao_tableI_full_corrected.csv`, copied byte for byte from the
  owner's Drive file of the same name (11 rows, 20–120 °C in steps of 10 °C; columns T, c11, c12, c13, c33, c44,
  e15, e31, e33, eps33, eps11; e31 negative; permittivity labels as in the erratum). SHA-256
  7d4577db5463dbf8ae219c765539bf15584523eee025e49e8e916bf515c244e0. The numbers were not changed.
  Source: Tang and Cao, Appl. Phys. Lett. 106, 052902 (2015), doi 10.1063/1.4907412, Table I as corrected by the
  erratum, Appl. Phys. Lett. 106, 199901 (2015), doi 10.1063/1.4921128.
* **Units assumed.** The file gives no units. They were taken as those of the table that paper 1 reads for set B
  (`wp5_closure/tang_cao_tableI.csv`): c in 10^10 N/m², e in C/m², eps33 and eps11 as ε^S/ε0. The 20 °C and the
  120 °C rows of the new file are identical, value by value, to the two rows of that table (checked by an assertion
  in `temp_pilot/common_t.py`). So the 20 °C row is set B of paper 1 exactly as paper 1 defines it (Table "mat":
  c11 139.1, c12 75.44, c13 77.61, c33 126.4, c44 27.84, c66 31.83 GPa; e31 −5.496, e33 15.08, e15 11.33 C/m²;
  ε11 7.71, ε33 6.62 nF/m). No difference was found.
* **Layer construction.** The paper-1 function `wp5_closure/common6.tang_cao` is called unchanged; only the table it
  reads is swapped for the duration of the call. So at every T: c66 = (c11 − c12)/2, density 7609.2 kg/m³,
  μ11 = μ33 as in set A. `materials.py` and `common6.py` are not changed.
* **Fixed, because there are no temperature data for them:** all substrate (CoFe2O4) constants, the layer density
  and permeability, the reference speed c_L and density ρ0 of set A used for the scaling, Ω0 and λ0 of set A (x12).
  Temperature enters only through the ten layer constants of the table. There is no thermal stress, thermal
  expansion of the geometry or heat conduction in this pilot.
* **Operating point** (the paper-1 lower pair for set B): M1 → M2 (b1 → b2) at the set-B local optimum of paper 1,
  Table "opt", row 2: r = Ω/Ω0 = 1.0847314614 (Ω = 5.910818, Ω0 = 5.449107, λ0 = 1.078167 h) and
  s/λ0 = 9.707198, partner power 0.9089 (exact values read from `wp5_closure/out/ds2_x12.csv`, TC20, level C).
  Branch labels are counted from the largest wavenumber (b0 = largest k), as in `wp5_closure/dataset2.py`. Scan mesh
  `wp4/core.SCAN`, as paper 1 used for Table "opt".

## 2. Step 1: flat guide only (SAFE), 11 temperatures

Output: `code/thermo_inclined/temp_pilot/out/step1_flat.txt`, `.csv`, `.json` (run time 7.4 s).

| T (°C) | trapped modes | k_b1 h | k_b2 h | Δk h | Δk(T)/Δk(20 °C) |
|---|---|---|---|---|---|
| 20 | 4 | 6.599655 | 6.148622 | 0.451032 | 1.000000 |
| 30 | 4 | 6.585724 | 6.132922 | 0.452802 | 1.003924 |
| 40 | 4 | 6.571887 | 6.115650 | 0.456237 | 1.011541 |
| 50 | 4 | 6.557843 | 6.096621 | 0.461222 | 1.022592 |
| 60 | 4 | 6.540400 | 6.070153 | 0.470248 | 1.042604 |
| 70 | 4 | 6.516219 | 6.036532 | 0.479687 | 1.063533 |
| 80 | 4 | 6.500740 | 6.011733 | 0.489006 | 1.084194 |
| 90 | 4 | 6.485524 | 5.988502 | 0.497022 | 1.101967 |
| 100 | 4 | 6.472203 | 5.968461 | 0.503743 | 1.116866 |
| 110 | 4 | 6.460030 | 5.950931 | 0.509098 | 1.128741 |
| 120 | 4 | 6.449520 | 5.936831 | 0.512689 | 1.136701 |

**Pass rule (the author's, applied as written):**

1. Δk changes by at least 2 % between 20 and 120 °C: Δk(120)/Δk(20) − 1 = **+13.670 %**. **Pass.**
2. The number of trapped modes does not change over 20–120 °C: 4 at every temperature. **Pass.**

**Step 1 verdict: pass.** Step 2 was run.

Supporting checks (from the same output file):

* The identity of b1 and b2 is kept from one temperature to the next (MAC > 0.9 with the same index; smallest MAC
  0.999877).
* Margin of the count: the trapped modes have a PML fraction of at most 3.89e-5 (limit 0.05). The forward mode
  nearest to being counted as trapped has |Im k|/Re k between 2.6e-3 and 6.2e-3 (limit 1e-4) and a PML fraction
  0.10–0.52 at all T; from 50 °C on this is a different mode (k h ≈ 4.7) than at 20–40 °C (k h ≈ 5.11).
* Finer mesh (`wp4/core.FINE`, context only): Δk h 0.451024 (20 °C) and 0.512679 (120 °C), change +13.670 %, the same
  as on the scan mesh to the digits shown.
* Context only, no pass mark: at r = 1 (Ω0 of set A) the same table gives Δk(120)/Δk(20) = 1.108743 with 4 trapped
  modes at every T.
* Δk grows by 0.4 % between 20 and 30 °C and by 2.3 % already at 50 °C; the growth is steepest between 50 and 80 °C
  (2.0–2.1 % of Δk(20 °C) per 10 °C) and slows above 90 °C.

## 3. Step 2: one-dip SEM at 20, 70 and 120 °C

Output: `code/thermo_inclined/temp_pilot/out/step2_sem.txt`, `.csv`, `step2_width_scan.csv` (run time 377.6 s).
Solver `wp4/core.solve` (parabola, H0/h = 0.3, scan mesh), unchanged. "Outside" is 1 − ΣT − ΣR over the trapped
modes for incident b1 (the paper-1 "radiated" column).

| T (°C) | width | s/λ0 | partner power T_b1→b2 | left in b1 | reflected | outside |
|---|---|---|---|---|---|---|
| 20 | (a) paper-1 width | 9.7072 | 0.908915 | 0.086266 | 6.78e-08 | 0.002239 |
| 20 | (b) s(T) rule | 9.7072 | 0.908915 | 0.086266 | 6.78e-08 | 0.002239 |
| 70 | (a) paper-1 width | 9.7072 | 0.869771 | 0.125432 | 8.27e-08 | 0.002064 |
| 70 | (b) s(T) rule | 9.1273 | 0.845373 | 0.150376 | 1.43e-07 | 0.002326 |
| 120 | (a) paper-1 width | 9.7072 | 0.788699 | 0.206904 | 7.39e-08 | 0.001815 |
| 120 | (b) s(T) rule | 8.5398 | 0.715290 | 0.281279 | 7.18e-08 | 0.002820 |

(b) uses s(T) = s(20) Δk(20)/Δk(T) with Δk from Step 1. 4 trapped modes in every solve.

Checks: the 20 °C solve at the paper-1 width gives 0.9089145782, the stored paper-1 value is 0.9089145782
(difference +6.0e-13). Largest reciprocity defect |T − Tᵀ| over all solves 2.5e-9.

**Additional diagnostic (not asked in the brief).** To judge rule (b), each temperature was also scanned over
s/λ0 = 4–16 (step 0.25) and the local maximum nearest to the paper-1 width was refined. Each scan has one local
maximum in that range:

| T (°C) | local best s/λ0 | partner power |
|---|---|---|
| 20 | 9.7076 | 0.908915 |
| 70 | 10.5730 | 0.883375 |
| 120 | 11.3516 | 0.827551 |

(A first version of this diagnostic searched only s(T) ± 1 λ0 and stopped on the edge of that window at 70 and
120 °C. It was replaced before any output was committed; the outputs above are from the corrected script.)

**What Step 2 shows, at this one operating point and with this data set:**

1. At the fixed paper-1 width the partner power falls from 0.909 (20 °C) to 0.870 (70 °C) and 0.789 (120 °C).
2. The re-tuned width s(T) **lowers** it further: 0.845 (70 °C) and 0.715 (120 °C). The rule shortens the dip,
   while the local best width grows (9.71 → 10.57 → 11.35 λ0). So the simple phase rule s Δk = const does not hold
   here.
3. Even at the local best width the partner power is lower at higher temperature (0.883 at 70 °C, 0.828 at 120 °C).
   The frequency was not re-tuned in this pilot.
4. Reflection stays below 1.5e-7 and the power outside the trapped modes stays between 0.0017 and 0.0029.

A possible reading of item 2, not tested here: Δk at the operating point is the wavenumber gap of the flat guide,
while the conversion of this pair takes place near an avoided crossing (paper 1: set-B crossing at about 1.21 Ω0).
A larger gap then means a weaker local mode mixing in the dip, which needs a longer dip, so the accumulated-phase
argument alone gives the wrong direction. This is an interpretation only.

## 4. Comparison with `wp5_closure/out/tc_corrected.txt`

That earlier result is **not** the same calculation. It used another base set (set A, PZT4_CLEVITE, scaled
constant by constant by the 120/20 °C ratios of the same corrected table), another frequency (x12 at r = 1) and
another width (6.6631 λ0). Its line for x12 reads: fixed width 0.8498 → 0.8524; re-optimised width (±5 λ0) 0.9566
at 8.485; trapped modes 4 → 3.

In that scenario the partner power at the fixed width hardly changed and one trapped mode was lost at 120 °C. In
the present pilot (set B constants at each tabulated temperature, r = 1.0847) the count stays at 4 and the partner
power at the fixed width falls by 0.12. The two results do not contradict each other because the base data,
frequency and width differ; they show that the temperature effect depends on the data set and operating point.

## 5. What is and is not established

* Established (within this code and data set): with the corrected Tang and Cao table, the b1–b2 wavenumber gap of
  the set-B layer at r = 1.0847 grows by 13.7 % from 20 to 120 °C without a change in the number of trapped modes;
  at this point the one-dip partner power decreases with temperature for the paper-1 width, for the s(T) rule and
  for the locally best width.
* Not established: anything at other frequencies (no frequency re-tuning was done), the effect of temperature on
  the substrate, density, permeability or geometry (no data), thermal stress, and any independent verification
  (no second code was run for Step 2). Paper 1 (`paper/`) is not touched.
* Temperature lowers the conversion at this point rather than raising it. At the paper-1 width it changes the partner
  power by −0.039 from 20 to 70 °C and by −0.081 from 70 to 120 °C; whether it can be used to tune towards a higher value at another operating
  point is open.

## 6. Files

`code/thermo_inclined/temp_pilot/`: `tang_cao_tableI_full_corrected.csv` (input, unchanged copy), `common_t.py`,
`step1_flat.py`, `step2_sem.py`, `README.md`; outputs in `out/`: `step1_flat.txt/.csv/.json`,
`step2_sem.txt/.csv`, `step2_width_scan.csv`. Run from that folder: `python3 step1_flat.py`, then
`python3 step2_sem.py` (Step 2 stops if Step 1 did not pass). Python 3.13, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5.
No earlier output file was overwritten; no PDF is committed.
