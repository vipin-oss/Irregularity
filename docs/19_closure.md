# WP5 closure report (checks before manuscript preparation)

Date: 2026-12-15. Branch `wp1-solver-validation`. Code and outputs: `code/thermo_inclined/wp5_closure/`.
Older code, outputs and reports are unchanged. No manuscript text was written.

All percentages below are **numerical** results (fraction of incident modal power leaving in the partner mode) for the stated
data set, geometry (45 deg PZT-4 layer on CoFe2O4, parabolic dip H0/h = 0.3, sharp edges), frequency and boundary conditions.
None is experimentally validated, and none is a global optimum.

## 1. Source-data correction

Tang & Cao, APL 106, 052902 (2015), doi:10.1063/1.4907412 has an erratum: APL 106, 199901, doi:10.1063/1.4921128.
It was read on the publisher's site. Its corrected Table I is transcribed for 20 and 120 C in `tang_cao_tableI.csv`.

- The elastic and piezoelectric values are identical to the ones used before.
- **The eps11 and eps33 column labels were swapped.** `wp5_addendum/tempdep.py` used the superseded labels.
- The erratum also corrects the c13 fit (Eq. 6). The fits are not used here.

| ratio 120 C / 20 C | used in WP5 addendum | corrected |
|---|---|---|
| eps11 | 1.3128 | **1.2641** |
| eps33 | 1.2641 | **1.3128** |
| c11, c12, c13, c33, c44 | 1.0385, 1.0172, 1.0169, 1.0434, 1.0761 | unchanged |
| e15, e31, e33 | 1.1059, 1.0781, 1.1392 | unchanged |

**Docs/18 temperature-scenario numbers are superseded** (rerunning with the old ratios reproduces them, so the difference is
due to the labels only):

| case | reference | fixed width: docs/18 -> corrected | width re-optimised (+-5 lambda0): docs/18 -> corrected |
|---|---|---|---|
| x12 | 0.850 | 0.811 -> **0.852** | 0.962 -> **0.957** |
| x34 | 0.817 | 0.476 -> **0.524** | 0.619 -> **0.628** |
| liu075 | 0.884 | 0.493 -> **0.580** | 0.494 -> **0.580** |
| strongest | 0.988 | 0.801 -> **0.855** | 0.916 -> **0.948** |

The statement "up to 0.4 change in partner power" becomes "up to about 0.33". For x12 the trapped-mode count now changes 4 -> 3.
These remain scenarios using property **ratios** from another specimen. They do not show thermal tunability.

## 2. Second PZT-4 data set, heat off

Set "TC20": the Tang-Cao 20 C matrix, all elastic, piezoelectric and dielectric constants and density from one specimen.
No constant is taken from PZT4_CLEVITE, except the layer magnetic permeability (5e-6), which that source does not give.
The substrate is unchanged. PZT4_CLEVITE stays the reference.

TC20 relative to CLEVITE: c11 +0.1 %, c12 -3.1 %, c13 +4.5 %, c33 +9.6 %, c44 +8.7 %, c66 +4.1 %, e15 -10.8 %, e31 +5.7 %,
e33 -0.1 %, eps11 +19 %, eps33 +18 %, density +1.5 %.

**Mode identity.** Modes are identified by branch index counted from the largest k. Continuing the material from CLEVITE to
TC20 with a MAC check keeps the index of the incident and partner modes in all three pairs. Trapped-mode counts are equal.
Polarisation fractions do change (e.g. x12 partner u3 share 0.51 -> 0.45).

### 2.1 Fixed frequency and width, then limited re-optimisation

A = same frequency and width. B = same frequency, width re-optimised in s/lambda0 = 2-40. C = local optimum in frequency and width.

| case | set | A | B | C (r, s/lambda0) |
|---|---|---|---|---|
| x12 | CLEVITE | 0.850 | 0.850 | 0.988 (0.910, 9.91) |
| x12 | TC20 | 0.493 | 0.812 | 0.909 (1.085, 9.71) |
| x34 | CLEVITE | 0.817 | 0.817 | 0.887 (0.905, 39.4 **at window edge**) |
| x34 | TC20 | 0.266 | 0.892 | 0.954 (1.029, 17.9) |
| liu075 | CLEVITE | 0.884 | 0.884 | 0.988 (1.103, 8.02) |
| liu075 | TC20 | 0.083 | 0.179 | 0.909 (1.316, 7.85) |
| strongest (x12 at r = 0.910) | CLEVITE | 0.988 | 0.988 | = x12 C |
| strongest (x12 at r = 0.910) | TC20 | 0.433 | 0.455 | = x12 C: 0.909 |

r is the frequency divided by the case's reference frequency. liu075 is the same mode pair as x12, referred to a lower frequency,
so its C row is the same physical point as x12 C and is not independent evidence.

### 2.2 Each set at its own avoided crossing

| pair | set | r of minimum gap | minimum gap (k h) | best partner power (width re-optimised) |
|---|---|---|---|---|
| x12 | CLEVITE | 1.002 | 0.312 | 0.843 |
| x12 | TC20 | 1.208 | 0.382 | 0.722 |
| x34 | CLEVITE | 1.003 | 0.173 | 0.801 |
| x34 | TC20 | 1.236 | 0.284 | 0.624 |

At these frequencies partner power against width (2-40) oscillates for both sets. x12 has minima below 0.002 in both. x34
minima are 0.03-0.20 (CLEVITE) and 0.00-0.12 (TC20).

### 2.3 Edge sharpness (x12 pair, partner power at s/lambda0 = 20, 28, 36, 45, 58)

Edges rounded over half-width f*s/2. Largest value over these five widths:

| set, frequency | sharp | f = 0.25 | f = 0.5 |
|---|---|---|---|
| CLEVITE, r = 1.000 | 0.597 | 0.445 | 0.001 |
| TC20, r = 1.000 | 0.252 | 0.215 | 0.154 |
| TC20, r = 1.208 | 0.388 | 0.277 | 0.001 |

This agrees with WP4: wide-dip conversion depends strongly on edge sharpness. Moderate rounding only reduces it, and the
reduction is not monotonic at every width.

### 2.4 Verification

The TC20 x12 optimum (0.9089) agrees across three spectral-element discretisations (within 4e-5) and the independent FEM
solver (0.9091). Other TC20 points were **not** checked with the independent solver.

Run notes: the first liu075 and x12 runs hit a time limit. liu075 TC20 level C comes from a local Nelder-Mead search started at
the x12 optimum (`liu_local.py`), and there is no `ds2_liu075.csv`. The CLEVITE x12 level C line is in
`out/ds2_x12_interrupted.txt`.

## 3. Which conclusions survive material variation

Evidence: two data sets (above), the corrected temperature scenario (section 1) and the +-1 % sensitivities of docs/18
(layer elastic and piezoelectric constants dominate: up to 0.04 in power and 3 % in optimum width; piezomagnetic and
permeability effects about 0.001 or less).

**Survive (both data sets):**
1. The sharp dip converts a large share of one trapped mode into its partner in a conservative system. After re-optimising
   frequency and width, the local optimum is 0.89-0.99 in the pairs studied.
2. The mode pairs have avoided crossings.
3. Conversion oscillates with width (coherent interference), with near-complete cancellation for x12.
4. Wide-dip conversion is sensitive to edge sharpness.

**Do not survive as numbers:**
- Any value at a stated frequency and width (0.85 -> 0.49, 0.82 -> 0.27, 0.88 -> 0.08, 0.99 -> 0.43).
- Optimum frequencies and widths, and crossing positions (about 21-23 % higher in TC20).
- The 98.76 % figure. It holds for PZT4_CLEVITE only; the TC20 counterpart is 90.9 %.

Two data sets show sensitivity. They do not give a statistical bound over all published PZT-4 data.

## 4. Remaining limitations

- No experimental or COMSOL verification.
- Coupled-mode model is approximate, with no rigorous global error bound. Its remaining errors are not proven to be only
  continuum radiation.
- The 1/s^2 edge envelope is a leading-order asymptotic prediction, not an upper bound at finite width.
- TC20 layer permeability is borrowed; substrate data were not varied as a whole set.
- Re-optimisation was local, in limited windows. CLEVITE x34 level C sits at the width limit.
- The coupled-mode model and edge asymptotics were not rerun for TC20.
- Temperature results are labelled scenarios. No heat-law discrimination is claimed, and no Fourier/LS/DPL/MGT comparison
  is recommended for the paper.
- Open author questions: electroded or open surface in the intended device, and availability of measured material data.

## 5. Can manuscript drafting begin?

**Recommended: yes, for a heat-off paper**, after the author approves. Suggested conditions:
- Centre it on conservative multimode conversion, coherent interference, avoided crossings and edge sensitivity.
- State the data set with every number; show the two-data-set table (2.1) in the paper.
- Call 98.76 % a numerical single-partner result at a specified frequency and geometry.
- Keep temperature to a short, labelled scenario using the corrected table, or leave it out.

Reference entries: `references.bib` (`TangCao2015`, `TangCao2015Erratum`).
