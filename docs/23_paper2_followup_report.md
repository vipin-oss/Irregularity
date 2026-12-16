# Paper 2 follow-up: power outside the trapped modes, and the upper-pair prediction

Branch `paper2-array-pilot2`, made from `paper2-array-pilot` at 52d4f67. Not merged. Date 2026-12-16.

All values below are local numerical results for dataset set A (PZT-4, Clevite constants PZT4_CLEVITE, on CoFe2O4),
poling at 45°, parabolic dip H0/h = 0.3, computed with one discretisation (the paper-1 scan mesh p = 5, epu = 2,
substrate Ls = 3 h and PML Lp = 2 h unless stated). They are not global optima and not experimental results. The
two-path and multimode models are approximate and have no rigorous error bound. The meshes are not self-similar, so no
convergence order or error bound is claimed. Every method in this report (direct cascade, reduced models, power
accounting) uses the same element matrices, so their agreement tests the cascade algebra and the model reduction,
not the discretisation. No COMSOL or other independent code was run. No material constant was changed.

Notation as in AMM 2026 and docs/22: s is the dip width, H0 the dip depth, ε = H0/s, g the edge-to-edge gap, λ0 the
reference wavelength (1.078167 h for the lower pair, 0.883002 h for the upper pair). b0, b1, … are the guided branches
of the layered half-space (wp2 branch map), and "trapped" means |Im k| < 1e-4 |Re k| with less than 5 % of |W|² in
the PML. P_out(g) is the power outside the trapped modes b0, b1, b2 (forward and reflected) after two identical dips,
the quantity called "rad" in docs/22.

## 0. Summary

1. **The g-dependent power outside b0, b1, b2 (lower pair) is not radiation in the sense of the model.** Its main period
   is 10.96 λ0 (low) and 15.44, 11.01, 6.38 λ0 (low_half), which are the beats of the trapped modes with a fourth mode
   s (k h = 4.3210 + 0.0028i at Ls = 3 h). The mode s is the guided branch b3 of the layered half-space near its
   cut-off (wp2 map: k h = 4.32173; at Ls = 12 h the code gives 4.321716 − 7e-7 i and counts it as trapped). Its field
   decays into the substrate over 3.75 h, so the 3 h substrate of the scan mesh cuts it off and gives it the small
   attenuation. Adding s to the forward model reproduces the oscillation (peak-to-peak ratio 0.93 and 1.01, against
   0.07 and 0.65 without it).
2. **Direct power accounting** (PML absorption from the element matrices plus the non-guided flux through the end planes)
   closes to 1e-12 at every tested gap. At Ls = 3 h the PML takes 11–63 % of P_out and the right end plane the rest;
   the hypothesis H2 written beforehand (PML below 50 % everywhere) is refuted at the minima. With a deeper substrate
   (Ls = 12 h) the PML share drops to 3–11 % of P_out, so most of the PML absorption at Ls = 3 h is a truncation effect.
3. **Substrate depth Ls = 3, 6, 9, 12 h.** The period does not change (10.922 → 10.938 λ0 for b2−s), P_out changes by at
   most 6.7e-4 (low_half) and 4.2e-4 (low) over 5–50 λ0, and s becomes trapped for Ls ≥ 6 h. At the low_half maximum
   g = 14.33 λ0 with Ls = 12 h, P_out = 0.0501 splits into 0.0250 in b3 and 0.0251 left in other modes.
4. **Upper pair (b3 → b4), written first and checked on a fresh range.** The forward multimode prediction D P D over the
   five trapped modes, committed at 7511681 before any new two-dip run, found all 6 maxima and 5 minima in 100–140 λ0
   within 0.002 λ0 and 1.5e-4 in power. The two-path model M0 fails there, as predicted.
5. **Lower pair on a fresh range.** low_half, 50–80 λ0: M0 within 0.09 λ0 (maxima) and 0.012 λ0 (minima). A new
   frequency r = Ω/Ω0 = 0.95 with the half-conversion width s/λ0 = 4.195 chosen from a one-dip width scan: M0 within
   0.10 λ0 and 0.06 λ0; computed maxima 0.944 and 0.932, minima ≤ 1.5e-4. Both pass the written criteria.
6. **Reflection bound corrected.** docs/22 sections 0 and 4.3 give |r|² ≤ 2e-6. The largest two-dip reflection in the
   docs/22 sweeps is R_M3 = 3.85e-6 (`sweep_up.csv`), and 3.85e-6 also in the new up sweep. The correct statement is
   R ≤ 4e-6 for the upper pair and ≤ 7e-7 for the lower pair. The conclusion (no Fabry–Perot effect) does not change.
7. **Wording.** "Power outside the trapped modes b0, b1, b2" is kept. The word "radiation" is not justified for the
   lower pair: in deeper models about half of P_out at the tested maximum goes into the guided mode b3.
8. **Point for paper 1 (not edited).** The paper-1 set A optimum (M1 → M2, Ω/Ω0 = 0.910, s/λ0 = 9.91, partner 0.9876,
   "radiated" 0.0082) was computed with Ls = 3 h. With Ls = 6 or 12 h the partner value is unchanged to six digits,
   but 0.0047 of the 0.0082 goes into the guided mode b3 and 0.0035 remains outside the guided modes. The manuscript
   is not changed; this is left to the author (open question 2).

## 1. Hypotheses written before the runs

| file | content | written (UTC) | commit (UTC) |
|---|---|---|---|
| `out/followup/prediction_A.txt` | H1–H4 for task A with refutation criteria and the wording rule | 2026-12-16 17:27:15 | efe581f, 17:27:19 |
| `out/followup/prediction_B.txt`, `prediction_B.json`, `B_width_scan_r095.csv`, `predict_B.py` | task B predictions from one-dip data only, expected accuracy, failure criteria; width for r = 0.95 | 2026-12-16 17:37:06 | 7511681, 17:39:28 |

No two-dip run for task B was made before 7511681 was pushed. The one-dip width scan for r = 0.95 is part of that
commit. Before efe581f only the docs/22 data were read; the reproduction check of the docs/22 sweeps (max difference
4.7e-12 for the lower pair, 3.7e-11 for the upper pair) was made after it.

Verdicts:

| hypothesis | written expectation | result | verdict |
|---|---|---|---|
| H1 period | low: one period 10.92 ± 0.5 λ0; low_half: 10.92 or 6.39 present; M2f+s peak-to-peak within 30 % | low 10.961; low_half 15.442, 11.013, 6.378; ratios 0.925 and 1.008 | confirmed for the lower pair |
| H1 (up) | dominated by b4−s, 7.71 λ0 | dominant period 7.328 λ0 = b4−b2 beat (7.313); M2f+s ratio 0.586 | expectation failed for up |
| H2 destination | PML < 25 % of the deficit, refuted if > 50 % at any gap | 11–63 % at Ls = 3 h; above 50 % at the low and up minima | refuted as written |
| H3 truncation | Re k_s changes < 0.5 %, s trapped for Ls ≥ 6, P_out change < 1e-4, period change < 2 %; refuted if period > 5 % or P_out > 1e-3 | Re k change 0.017 %, trapped for Ls ≥ 6, P_out change 6.7e-4, period change 0.15 % | not refuted; P_out change above the expected 1e-4 |
| H4 nature of s | guided branch of the layered half-space near cut-off | wp2 branch 3 at k h 4.32173, c/cL 1.146880; profile settles for Ls ≥ 6 | confirmed |

## 2. Power accounting (task A2)

Method as in paper 1 (`paper/programs/rad_chain.py`, `data/radiation_chain.json`): the power absorbed in the PML
elements is −½ Ω Im(wᴴ A_pml w), with A_pml assembled from the element matrices with the non-PML material set to zero.
In the dips it is summed column by column from the back-substituted field. In the gap it is integrated analytically
from the modal field (forward modes referred to the left gap plane, backward modes to the right gap plane). The
non-guided flux through an end plane is the total flux minus the trapped-mode flux. Code `followup_power.py`,
`followup_A.py power`; output `out/followup/A_power.txt`, `A_power.json`. Fractions of the incident power; gaps at
maxima and minima of P_out from the docs/22 sweeps; Ls = 3 h.

| case | kind | g/λ0 | P_out | PML dip 1 | PML gap | PML dip 2 | end R | end L | closure | PML share | end R share |
|---|---|---|---|---|---|---|---|---|---|---|---|
| low | one dip | – | 0.008161 | 0.000069 | – | – | 0.008090 | 2.2e-6 | −7e-15 | 0.8 % | 99.1 % |
| low | min | 9.86 | 0.004816 | 0.000069 | 0.000836 | 0.001644 | 0.002265 | 2.5e-6 | 1.3e-13 | 52.9 % | 47.0 % |
| low | max | 14.92 | 0.026725 | 0.000069 | 0.001459 | 0.001529 | 0.023666 | 2.5e-6 | 2.0e-13 | 11.4 % | 88.6 % |
| low | min | 20.60 | 0.006273 | 0.000069 | 0.002148 | 0.001702 | 0.002351 | 2.1e-6 | 2.8e-13 | 62.5 % | 37.5 % |
| low | max | 26.42 | 0.025082 | 0.000069 | 0.002755 | 0.000914 | 0.021341 | 2.4e-6 | 3.5e-13 | 14.9 % | 85.1 % |
| low_half | one dip | – | 0.014390 | 0.000089 | – | – | 0.014292 | 9.3e-6 | −1e-15 | 0.6 % | 99.3 % |
| low_half | min | 6.10 | 0.013946 | 0.000093 | 0.001040 | 0.003155 | 0.009649 | 9.7e-6 | 9.5e-14 | 30.7 % | 69.2 % |
| low_half | max | 8.44 | 0.021718 | 0.000095 | 0.001966 | 0.002930 | 0.016717 | 9.6e-6 | 1.2e-13 | 23.0 % | 77.0 % |
| low_half | min | 9.88 | 0.018579 | 0.000091 | 0.002629 | 0.002491 | 0.013357 | 1.1e-5 | 1.2e-13 | 28.0 % | 71.9 % |
| low_half | max | 14.46 | 0.050134 | 0.000088 | 0.004821 | 0.001657 | 0.043558 | 1.0e-5 | 2.3e-13 | 13.1 % | 86.9 % |
| up | one dip | – | 0.048633 | 0.000904 | – | – | 0.047705 | 2.4e-5 | −7e-15 | 1.9 % | 98.1 % |
| up | max | 8.54 | 0.110703 | 0.000909 | 0.011835 | 0.022269 | 0.075665 | 2.4e-5 | −5.6e-13 | 31.6 % | 68.3 % |
| up | min | 12.24 | 0.071425 | 0.000899 | 0.025527 | 0.014281 | 0.030694 | 2.3e-5 | −7.8e-13 | 57.0 % | 43.0 % |
| up | max | 16.12 | 0.109773 | 0.000906 | 0.035571 | 0.006784 | 0.066489 | 2.4e-5 | −1.0e-12 | 39.4 % | 60.6 % |
| up | min | 19.80 | 0.076394 | 0.000905 | 0.040224 | 0.003814 | 0.031427 | 2.4e-5 | −1.3e-12 | 58.8 % | 41.1 % |

The deficit 1 − ΣT − ΣR equals the docs/22 value rad_M3 to 1e-15, and PML + end L + end R − deficit is at most 1.4e-12.

Where the end-plane flux goes (non-guided flux at distance x behind dip 2, continued along the flat guide of the model;
"slow" is the own flux of s alone):

| case | g/λ0 | x = 0 | 5 | 20 | 100 | 300 λ0 |
|---|---|---|---|---|---|---|
| low, max | 14.92 | 0.0237 (s 0.0190) | 0.0227 (0.0184) | 0.0188 (0.0168) | 0.0104 (0.0104) | 0.0031 (0.0031) |
| low, min | 9.86 | 0.0023 (s 0.0001) | 0.0020 | 0.0006 | 0.00007 | 0.00002 |
| low_half, max | 14.46 | 0.0436 (s 0.0283) | 0.0406 | 0.0284 | 0.0155 | 0.0047 |
| up, max | 8.54 | 0.0757 (s 0.0064) | 0.0656 | 0.0121 | 0.0003 | 0.0000 |

For the lower pair, at the maxima of P_out 62–80 % of the end-plane flux is carried by s and travels hundreds of λ0.
At the minima of case low s carries about 5 % (low_half: 16 % and 51 %) and the rest dies within about 20 λ0. For the upper pair the end-plane flux is almost
gone by 20 λ0; it is not carried by one slowly decaying mode.

## 3. Periods and forward models (task A, H1)

Free single-period scan and joint fit with the candidate beat periods, P_out from the full-trace cascade M3 on a
0.05 λ0 grid, 5–50 λ0 (up: 5–40 λ0). M2f is the forward product D P D over the trapped modes; M2f+s adds s. Output
`A_spectrum.txt`, `A_spectrum.json`, `A_spectrum_<case>.csv`.

| case | strongest periods (λ0, amplitude) | candidates | M2f peak-to-peak ratio | M2f+s ratio | M2f+s max error |
|---|---|---|---|---|---|
| low | 10.961 (0.0092), 8.124 (0.0023) | b2−s 10.922, b1−s 6.393, b1−b2 15.415 | 0.068 | 0.925 | 0.0012 |
| low_half | 15.442 (0.0166), 11.013 (0.0105), 6.378 (0.0069) | same | 0.654 | 1.008 | 0.0044 |
| up | 7.328 (0.0136), 8.150 (0.0039) | b4−b2 7.313, b4−s 7.712, b4−b3 41.16 | 0.544 | 0.586 | 0.0224 |

For up the main period is a beat between trapped modes, and one extra mode does not explain the rest. The up mode with
the smallest attenuation outside the trapped set (k h = 6.0201 + 0.0178i) has phase speed Ω/k = 1.261 c_L, above the
substrate limiting speed 1.1496 c_L, so unlike s it is not a subsonic guided mode. Whether the up remainder is
substrate radiation in the half-space was not tested (no Ls study for up).

## 4. Substrate depth study (task A3)

Ls = 3, 6, 9, 12 h, PML Lp = 2 Ls / 3, same element size (nS = 4 Ls / 3, nP = Ls). Sensitivity study of one
discretisation, not a convergence proof. Output `A_Ls.txt`, `A_Ls.csv`, `A_Ls.json`.

| Ls (h) | modes | k h of s | s trapped | period b2−s (λ0) | max \|ΔP_out\| vs Ls 3, low_half / low (5–50 λ0) |
|---|---|---|---|---|---|
| 3 | 225 | 4.32097 + 2.78e-3 i | no | 10.922 | – |
| 6 | 400 | 4.32181 + 1.32e-4 i | yes | 10.939 | 6.73e-4 / 4.24e-4 |
| 9 | 575 | 4.32173 − 8.3e-7 i | yes | 10.938 | 6.73e-4 / 4.24e-4 |
| 12 | 750 | 4.32172 − 7.2e-7 i | yes | 10.938 | 6.73e-4 / 4.24e-4 |

The k h of b0, b1, b2 do not change (6.57070, 5.23259, 4.85453). The P_out difference grows with g, because s decays
in the Ls = 3 h model and does not in the deeper ones; over 0–20 λ0 it was 4.4e-6 in docs/22.

Accounting with the deeper substrate, low_half. "deficit" is now 1 − ΣT − ΣR over b0, b1, b2 and b3.

| Ls (h) | g/λ0 | P_out | T into b3 | deficit | PML | end R |
|---|---|---|---|---|---|---|
| 3 | 6.38 | 0.014333 | – | 0.014333 | 0.004595 | 0.009725 |
| 3 | 14.33 | 0.050068 | – | 0.050068 | 0.006498 | 0.043561 |
| 3 | 30.00 | 0.030566 | – | 0.030566 | 0.009118 | 0.021438 |
| 6 | 14.33 | 0.050067 | 0.025022 | 0.025045 | 0.003376 | 0.021654 |
| 12 | 6.38 | 0.014333 | 0.002574 | 0.011757 | 0.000498 | 0.011239 |
| 12 | 14.33 | 0.050067 | 0.024963 | 0.025103 | 0.001587 | 0.023498 |
| 12 | 30.00 | 0.030619 | 0.001868 | 0.028750 | 0.003263 | 0.025470 |

So with Ls = 12 h the PML takes 3–11 % of P_out. Between 6 % (g = 30) and 50 % (g = 14.33) of P_out goes into b3 (18 % at g = 6.38);
the rest leaves through the right end plane in modes that are not guided by the deeper model. The slowest of those
(k h 3.9401 + 0.0016i, 4.3088 + 0.0031i at Ls = 12 h) have k below k_lim = 4.3115 /h, that is phase speed above the
substrate limiting speed, and their attenuation falls as Ls grows. This is what a discretised substrate continuum
looks like, but whether this part is radiated into a true half-space was not shown.

One dip at the paper-1 lower-pair point (case low), `followup_onedip_Ls.py`, `A_onedip_Ls.txt`:

| Ls (h) | T b2 | T b1 | T b0 | T b3 | rest | PML |
|---|---|---|---|---|---|---|
| 3 | 0.987555 | 0.002944 | 0.001340 | (not trapped) | 0.008161 | 0.000069 |
| 6 | 0.987555 | 0.002944 | 0.001340 | 0.004671 | 0.003490 | 0.000020 |
| 12 | 0.987555 | 0.002944 | 0.001340 | 0.004660 | 0.003501 | 0.000010 |

## 5. The slow mode s (task A4)

Computed SAFE eigenvectors of the flat guide at Ω = 4.956508 for each Ls, `A_slow.txt`, `A_slow_profiles.csv`,
`A_slow_profiles.png`. The profile |u|(x2) (x2 = −1 free surface, 0 interface, Ls start of the PML) is the same for
Ls = 6, 9, 12 h; with Ls = 3 h it is cut off at the PML.

| Ls (h) | k h | c/cL | layer share of \|u\|² | substrate | PML | decay length of \|u\| in the substrate | \|u\|(Ls)/\|u\|(0) |
|---|---|---|---|---|---|---|---|
| 3 | 4.320971 + 2.78e-3 i | 1.147082 | 0.364 | 0.559 | 0.0765 | 3.56 h | 0.44 |
| 6 | 4.321809 + 1.32e-4 i | 1.146860 | 0.333 | 0.636 | 0.0308 | 3.87 h | 0.22 |
| 9 | 4.321727 − 8.3e-7 i | 1.146881 | 0.336 | 0.657 | 0.0071 | 3.79 h | 0.096 |
| 12 | 4.321716 − 7.2e-7 i | 1.146884 | 0.337 | 0.662 | 0.0013 | 3.75 h | 0.042 |

Comparison with the exact secular function of the layered half-space (`wp2/out/pzt4c_map_g45.csv`, not recomputed):
branch 3 at this Ω has k h = 4.32173 (c/cL 1.146880), layer energy fraction 0.282 at the nearest map point; the
branch starts at k̃ = 0.675 and approaches the substrate limiting speed c_lim = 1.149611 c_L, so k_lim h = 4.31146 and
k − k_lim = 0.0095 /h. Branches 0, 1, 2 at this Ω are b0, b1, b2.

Conclusion: s is a feature of the structure, the subsonic guided branch b3 of the layered half-space close to its
cut-off. It is not leaky in the half-space. Its attenuation in the scan model (Im k h = 2.8e-3) is caused by the 3 h
substrate truncation, which is shorter than about one decay length of its field.

## 6. Upper pair b3 → b4 (tasks B1, B2)

Prediction from one-dip data (`predict_B.py`, commit 7511681), compared with the full-trace cascade M3 on a 0.02 λ0
grid with refined extrema (`sweepB.py`, `B_compare.txt`, `B_sweep_up.csv`, `B_sweep.png`). up: Ω = 7.592830,
s/λ0 = 6.75. Absolute errors (computed minus predicted).

| model | maxima predicted / found | minima | max \|Δg\| maxima | minima | max \|ΔP\| maxima | minima | max \|P − P_M3\| on the grid |
|---|---|---|---|---|---|---|---|
| M0 two-path | 1 / 6 | 1 / 5 | 0.54 λ0 | 1.59 λ0 | 7.0e-2 | 6.0e-3 | 7.0e-2 |
| M2f forward multimode (the written prediction) | 6 / 6 | 5 / 5 | 0.002 λ0 | 0.002 λ0 | 1.5e-4 | 3.6e-5 | 4.9e-3 (g ≥ 5 λ0: 4.5e-3; g ≥ 20 λ0: 8.2e-4) |
| M2f+s | 6 / 6 | 5 / 5 | < 0.001 λ0 | < 0.001 λ0 | 3.2e-5 | 4.6e-6 | 4.4e-3 |
| M2 trapped cascade (not predicted) | – | – | – | – | – | – | 4.9e-3 |

M2f predicted and M3 extrema, 100–140 λ0 (g/λ0, P):

| kind | M2f | M3 |
|---|---|---|
| max | 100.646, 0.1364 | 100.648, 0.1363 |
| min | 104.525, 0.0253 | 104.527, 0.0253 |
| max | 108.188, 0.1066 | 108.190, 0.1065 |
| min | 112.395, 0.0064 | 112.395, 0.0064 |
| max | 115.570, 0.0542 | 115.571, 0.0541 |
| min | 119.108, 0.0000 | 119.107, 0.0000 |
| max | 122.469, 0.0380 | 122.468, 0.0379 |
| min | 125.310, 0.0005 | 125.311, 0.0005 |
| max | 129.609, 0.0786 | 129.607, 0.0786 |
| min | 132.611, 0.0135 | 132.611, 0.0135 |
| max | 137.096, 0.1266 | 137.095, 0.1266 |

Count over 0–100 λ0: M3 13 maxima and 14 minima, M2f 13 and 14. This range was already swept in docs/22, so the count
is not blind. Verdict against the written criteria (expected within 0.1 λ0 and 2e-3; failure beyond 0.5 λ0 or 5e-3,
or a different number of maxima): passed, within the expected accuracy. M0 fails, as written beforehand.

## 7. Lower pair on fresh ranges (tasks B3, B4)

**low_half** (b1 → b2, Ω = 4.956508, s/λ0 = 5.0), 50–80 λ0:

| model | maxima (pred → M3) | minima (pred → M3) | max \|Δg\| max / min | max \|ΔP\| max / min | max \|P − P_M3\| |
|---|---|---|---|---|---|
| M0 | 60.278 (0.9493) → 60.184 (0.9499); 75.692 (0.9493) → 75.734 (0.9579) | 52.570 → 52.558 (2e-6); 67.985 → 67.978 (3e-4) | 0.094 / 0.012 | 8.6e-3 / 2.4e-4 | 1.9e-2 |
| M2f | 60.068 → 60.184; 75.823 → 75.734 | 52.579 → 52.558; 67.973 → 67.978 | 0.116 / 0.021 | 3.2e-3 / 1.7e-4 | 1.1e-2 |
| M2f+s | 60.189 → 60.184; 75.731 → 75.734 | 52.558 → 52.558; 67.977 → 67.978 | 0.005 / 0.001 | 3.4e-4 / 4.9e-6 | 4.7e-4 |

**r = 0.95** (B4, b1 → b2, Ω = 0.95 × 5.449107 = 5.176652; one-dip width scan s/λ0 = 2–12, first crossing of
T_b1→b2 = 0.5 at s/λ0 = 4.1949, rounded to 4.195, written before the two-dip run). One dip: T b2 0.500018, b1 0.467097,
b0 0.008734, rest 0.024151. Range 0–50 λ0. Run time of the added case about 5 minutes.

| model | maxima (pred → M3) | minima (pred → M3) | max \|Δg\| max / min | max \|ΔP\| max / min | max \|P − P_M3\| (all g / g > 20 λ0) |
|---|---|---|---|---|---|
| M0 | 15.641 (0.9249) → 15.643 (0.9441); 33.013 (0.9249) → 32.918 (0.9320) | 6.955 → 7.016; 24.327 → 24.345; 41.699 → 41.681 | 0.095 / 0.062 | 1.9e-2 / 1.3e-4 | 4.1e-2 / 2.2e-2 |
| M2f | 15.637 → 15.643; 32.829 → 32.918 | 6.968 → 7.016; 24.312 → 24.345; 41.660 → 41.681 | 0.089 / 0.048 | 7.7e-3 / 1.5e-4 | 2.7e-2 / 1.4e-2 |
| M2f+s | 15.706 → 15.643; 32.919 → 32.918 | 6.982 → 7.016; 24.344 → 24.345; 41.686 → 41.681 | 0.063 / 0.034 | 5.4e-3 / 5.3e-5 | 2.6e-2 / 3.4e-3 |

Computed maxima 0.944 and 0.932, minima 2.4e-5, 8.8e-5, 1.5e-4. Verdicts against the written criteria (minima within
0.5 λ0, maxima within 1.5 λ0, maximum values within 0.06, minima below 1e-2): both cases pass, within the expected
accuracy (0.2 λ0, 0.6 λ0, 0.03, 1e-3). The half-conversion rule (maxima above 0.9 and minima below 1e-2 at the
predicted gaps) holds at r = 0.95. At r = 0.95 the near-gap error of every reduced model is larger (2.6e-2 at
g = 0); the a-priori estimate of the omitted paths written in prediction_B.txt was 2.9e-2 in amplitude at g = 0.

## 8. Reflection bound (correction to docs/22)

docs/22 sections 0 and 4.3 state that the two-dip reflection is at most 2e-6. The sweep files give:

| sweep | max R_M1 | max R_M2 | max R_M3 |
|---|---|---|---|
| docs/22 `sweep_low.csv` (0–50 λ0) | 1.1e-8 | 1.6e-8 | 4.5e-8 |
| docs/22 `sweep_low_half.csv` (0–50 λ0) | 1.8e-7 | 1.9e-7 | 3.0e-7 |
| docs/22 `sweep_up.csv` (0–100 λ0) | 2.7e-6 | 3.6e-6 | 3.85e-6 |
| this report, up (0–140 λ0) | – | – | 3.85e-6 |
| this report, low_half (50–80 λ0) | – | – | 2.6e-7 |
| this report, r = 0.95 (0–50 λ0) | – | – | 7.2e-7 |

Correct statement: the two-dip reflection is at most 4e-6 (upper pair) and at most 7e-7 (lower pair, both frequencies).
docs/22 is not edited.

## 9. Wording (task A5)

- Use "power outside the trapped modes b0, b1, b2" (or "outside the trapped modes" for the upper pair).
- Do not call the lower-pair P_out "radiation" or "radiated into the substrate": with a deeper substrate about half of
  it at the tested maximum is in the guided mode b3, and the PML share falls to 3–11 %.
- For the remainder that is not in b3, and for the upper pair, the end-plane flux travels in modes with phase speed above
  the substrate limiting speed. This is consistent with substrate radiation but was not tested in a true half-space;
  call it "power not carried by the guided modes of the model".
- A residual close to a radiated fraction is not a causal attribution; none is made here.

## 10. Open questions

1. docs/22 open question 1 (step 1, 25 % depth, g = 0: 9e-7 against 4e-13) was not looked at; it stays open.
2. Paper 1 set A optimum: the "radiated" 0.0082 contains 0.0047 of conversion into the guided mode b3, which the
   Ls = 3 h scan model cannot hold. The partner value 0.9876 is unchanged. Whether the paper-1 text should say "power
   outside b0, b1, b2" instead of "radiated" is for the author. The manuscript was not changed.
3. The upper-pair remainder: no substrate-depth study was made for up, so its destination beyond the model is not known.
4. At r = 0.95 the slow mode used in M2f+s (k h 4.535 + 0.0007i) does not reduce the near-gap error; which junction
   modes cause it was not analysed.
5. Ls up to 12 h with the scan element size only. P_out agrees within 7e-4 between Ls = 3 and 12 h over 5–50 λ0, but
   no deeper or finer model was run.
6. All methods share the same element matrices. No COMSOL or other independent code was run.

## 11. Files and commits

New code in `code/thermo_inclined/paper2/` (no existing file changed):

| file | purpose |
|---|---|
| `followup_power.py` | unmirrored dip chain, amplitudes, PML-only SAFE matrices, dip and gap PML absorption, balance, downstream flux |
| `followup_A.py` | task A parts: `power`, `spectrum`, `Ls`, `slow` |
| `followup_onedip_Ls.py` | one-dip split at the paper-1 lower-pair point for Ls = 3, 6, 12 h |
| `predict_B.py` | task B prediction from one-dip data, width scan for r = 0.95 |
| `sweepB.py` | task B two-dip sweeps (`up`, `low_half`, `low_r095`) and comparison (`report`) |

Output in `code/thermo_inclined/paper2/out/followup/`: `prediction_A.txt`; `A_power.txt`, `.json`;
`A_spectrum.txt`, `.json`, `A_spectrum_low.csv`, `_low_half.csv`, `_up.csv`; `A_Ls.txt`, `.csv`, `.json`;
`A_slow.txt`, `.json`, `A_slow_profiles.csv`, `.png`; `A_onedip_Ls.txt`; `prediction_B.txt`, `.json`;
`B_width_scan_r095.csv`; `B_sweep_up.csv`, `_low_half.csv`, `_low_r095.csv` and `.json`; `B_compare.txt`, `.json`;
`B_sweep.png`.

Run times (4 cores, one case per core): power accounting 3–6 s per case; Ls study about 12 minutes in total;
prediction 50 s; task B sweeps 3–8 minutes per case. No single run exceeded 20 minutes.

Commits on `paper2-array-pilot2`:

| commit | time (UTC) | content |
|---|---|---|
| efe581f | 2026-12-16 17:27:19 | `prediction_A.txt` (hypotheses before any run) |
| 7511681 | 2026-12-16 17:39:28 | `predict_B.py`, `prediction_B.txt`, `.json`, `B_width_scan_r095.csv` (before any new two-dip run) |
| 4dcfb0e | 2026-12-16 17:51:18 | task A code and outputs, `sweepB.py`, task B outputs |
| d456159 | 2026-12-16 17:53:25 | this report, README status row, Decision log line (this row added in the next commit) |

Python environment: numpy 2.5.3, scipy 1.18.1, pandas, matplotlib installed with pip in the run container. No new
references were used; no DOI was added.
