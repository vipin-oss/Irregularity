# Material-provenance decision report: PZT-4 data (before WP3)

Branch `wp1-solver-validation` (not merged into main). Code: `code/thermo_inclined/wp2/pzt4_provenance.py`; outputs in `code/thermo_inclined/wp2/out/` (`pzt4_checks.txt`, `pzt4_heat.txt`, `pzt4c_map_g0.*`, `pzt4c_map_g45.*`, `pzt4c_fine45.*`).
Every number below is copied from those outputs. `code/thermo_inclined/materials.py` is **unchanged**; the historical results of WP1 and WP2 are not overwritten. No WP3 scattering run, no manuscript change.

## 0. Decision in short

1. **The code's PZT-4 is a mixed data set.** Its in-plane stiffness c11, c12, c13, c33, c66 (135, 67.9, 68.1, 113, 33.4 GPa) equals **PZT-2** to within 0.26 %. Its c44, e31, e33, e15, ε11, ε33 and ρ are **PZT-4**. The independent GPT literature check is confirmed.
2. **TP-226 could not be located**, so its content cannot be checked. The comment in `materials.py` that TP-226 gives c44^E = 22.2 GPa itself points to PZT-2 (PZT-2 has c44 = 22.2, PZT-4 has 25.6).
3. **A consistent PZT-4 set exists in two independent printed sources** that agree to the printed digits: the Clevite (1965) compliances reprinted in NASA CR-4350 [N91] and the stiffnesses in Yang (2006) [Y06]. Called **PZT4C** below.
4. **Recommendation: use PZT4C for all γ ≠ 0 work (WP3 onward). Keep the historical set (HIST) only to reproduce WP1/WP2 and the earlier results.** The Liu (2008) limit is identical with both sets, so the validation case does not change.
5. All thermal constants (p3, K, C of both media) and the MGT K* stay **assumed parameters**; results are to be shown as dimensionless trends.

## 1. Sources (exact citations)

- **[N91]** J.A. Fabunmi, *Control of Helicopter Rotorblade Aerodynamics*, NASA CR-4350, AEDAR Corp., July 1991 (contract NAS2-13095). Appendix, citing "Piezoelectric Technology – Data for Designers", Clevite Corporation, 1965. Table III (PZT-4): s^E11 12.3, s^E12 −4.05, s^E13 −5.31, s^E33 15.5, s^E44 39.0 (10⁻¹² m²/N); d31 −123, d33 289, d15 496 pC/N; ε33^T/ε0 1300; ε^S/ε0 730 (11), 635 (33); k33 0.70, kp 0.58 (printed −0.58); ρ 7.5 g/cm³. Table VI: pyroelectric coefficient of PZT-4 −0.025 to −0.028 ×10⁻⁶ C/(cm² °C); thermal expansion 3.8 / 1.7 ×10⁻⁶ /°C (⊥ / ∥ poling, subsequent heating); thermal conductivity about 1.8 W/(m °C) for "PZT" (no PZT-4-specific value); specific heat about 420 J/(kg °C) for "PZT". Contains no PZT-2. https://ntrs.nasa.gov/api/citations/19910020766/downloads/19910020766.pdf
- **[Y06]** J. Yang, *Analysis of Piezoelectric Devices*, World Scientific, 2006, Appendix 2 (citing its ref. [131]). PZT-4: c11 13.9, c12 7.78, c13 7.40, c33 11.5, c44 2.56, c66 3.06 (10¹⁰ N/m²); e31 −5.2, e33 15.1, e15 12.7 C/m²; ε11 0.646, ε33 0.562 (10⁻⁸ F/m); ρ 7500 kg/m³. No PZT-2. (Read from a reprint of the appendix; the minus sign of e31 was lost in that copy.)
- **[eF]** eFunda, "Properties of Piezo Material" pages (printed copy dated 12.06.2004; no original source named). PZT-2: s^E 11.6, −3.33, −4.97, 14.8, 45.0, 29.9 (s66) ×10⁻¹² m²/N; d31 −60, d33 152, d15 440 pC/N; ε^T/ε0 990 (11), 450 (33); ρ 7600. PZT-4: same as [N91], plus ε11^T/ε0 1475. Secondary source, used only to identify PZT-2.
- **[L08]** H. Liu et al., J. Sound Vib. 315 (2008) 146–156, Table 1, PZT-4 column, cited to **[J06]** S.N. Jiang, Q. Jiang, X.F. Li, S.H. Guo, H.G. Zhou, J.S. Yang, "Piezoelectromagnetic waves in a ceramic plate between two ceramic half-spaces", Int. J. Solids Struct. 43 (2006) 5799–5810. Gives only the anti-plane constants c44 25.6 GPa, e15 12.7 C/m², ε11 6.46 nF/m, μ11 5 µH/m (assumed), ρ 7500. All agree with [N91] (1/s44 = 25.64 GPa). **Liu 2008 gives no in-plane constants**, so it cannot decide between PZT-2 and PZT-4 in-plane values.
- **TP-226** (Morgan Electro Ceramics technical publication, cited in `materials.py`): **not located.** Web searches found only references to it; one hosted copy could not be read. Its values are therefore unverified.
- **[Lu16]** X. Lu, Y. Gao, Q. Ma, Z. Xu, X. Wang, E.V. Rebrov, "Structural, magnetic and thermal properties of one-dimensional CoFe2O4 microtubes", J. Alloys Compd. 665 (2016) 428–434. Cp = 140.81 J/(mol K) at 395 K for microtubes (Kopp estimate 141.81).
- **[M23]** Mitarov et al., Phys. Solid State 2023, doi 10.21883/PSS.2023.02.55423.526 (Russian original FTT 65(2) 361–364, doi 10.21883/FTT.2023.02.54314.526): CoFe2O4 heat capacity measured 150–820 K. **The numerical value could not be read**; not used.

## 2. Is the code stiffness PZT-2? (item 2; `out/pzt4_checks.txt`, P1)

c^E obtained by inverting the published s^E (GPa):

| | c11 | c12 | c13 | c33 | c44 | c66 |
|---|---|---|---|---|---|---|
| code (HIST) | 135.00 | 67.90 | 68.10 | 113.00 | 25.60 | 33.40 |
| PZT-4 [N91] (= [eF], = [Y06] to printed digits) | 139.00 | 77.84 | 74.28 | 115.41 | 25.64 | 30.58 |
| PZT-2 [eF] | 134.87 | 67.89 | 68.09 | 113.30 | 22.22 | 33.44 |
| code vs PZT-4 (%) | −2.88 | −12.77 | −8.32 | −2.09 | −0.16 | +9.22 |
| code vs PZT-2 (%) | +0.10 | +0.02 | +0.02 | −0.26 | +15.20 | −0.13 |

- The five in-plane values match PZT-2 to ≤ 0.26 %, which is rounding of the printed compliances. They differ from PZT-4 by up to 12.8 %. This is not "an alternative PZT-4 data set": no PZT-4 source found gives c12 ≈ 68 GPa, and [N91] and [Y06] agree with each other exactly.
- c44 = 25.6 GPa is PZT-4 (PZT-2: 22.2).
- HIST also violates transverse isotropy slightly: c66 − (c11 − c12)/2 = −0.150 GPa (P4). PZT4C satisfies it exactly. This is a further sign that HIST was transcribed from two tables.

## 3. Consistency of the whole set and the electrical convention (item 3; P2–P5)

- **Convention.** The solver uses the strain (e-) form: σ = c^E S − e^T E, D = e S + ε^S E + p θ. So c must be the short-circuit c^E and ε the clamped ε^S. Both HIST and PZT4C satisfy this (c from s^E; ε33 = 635 ε0 = printed ε^S).
- **Piezoelectric and dielectric constants.** e = d c^E from [N91] gives e31 −5.20, e33 15.08, e15 12.72 C/m², the values in the code. PZT-2 would give e31 −1.82, e33 9.05, e15 9.78 and ε33^S/ε0 270. So the code's e and ε are PZT-4, not PZT-2.
- **Mixed set check.** Back-computing d = e s^E with each set's own stiffness:
  - HIST: d31 −118.4, d33 276.3, d15 496.1 pC/N; k33 0.683, kp 0.554.
  - PZT4C: d31 −123.1, d33 289.3, d15 496.1 pC/N; k33 0.692, kp 0.571.
  - Published PZT-4: d31 −123, d33 289, d15 496; k33 0.70, kp 0.58.
  
  PZT4C reproduces the published PZT-4 data. HIST is 4–5 % off PZT-4 and far from PZT-2 (d33 152); it matches no published material.
- **One remaining inconsistency inside [N91] itself.** ε^S computed from ε^T − d c^E d^T is 663 ε0 (33) and 763 ε0 (11, with ε11^T 1475 from [eF]), while [N91] prints ε^S 635 and 730. The printed table is consistent only to 4–5 %. PZT4C keeps the printed ε^S (635, and ε11 = 6.46 nF/m = 730 ε0 from [L08]/[J06]), so the Liu anti-plane problem stays exactly Liu's. This 4–5 % is a property of the source data and is noted, not corrected.
- **Positive definiteness (P4).** c^E, ε^S and c^D are positive definite for both sets (smallest eigenvalues: c^E 25.6 GPa, ε^S 635 ε0, c^D 33.4 GPa HIST, 30.6 GPa PZT4C).
- PZT4C keeps c44 = 25.6 GPa, e15, ε11 and ρ exactly as in Liu 2008 (they agree with [N91] to 0.2 %), and replaces only c11, c12, c13, c33, c66.

## 4. Pyroelectric coefficient, K and heat capacity (item 5)

- **PZT-4 pyroelectric sign and conversion (P6).** [N91] Table VI gives p = −0.025 to −0.028 ×10⁻⁶ C/(cm² °C) = −2.5 to −2.8 ×10⁻⁴ C/(m² K). The stress and electrical conditions are not stated; a free, short-circuited sample (p^σ, E = 0) is assumed because that is the usual measurement. The solver needs the strain-form value: p^S = p^σ − e:α = p^σ − (2 e31 α1 + e33 α3) with α1 = 3.8, α3 = 1.7 ×10⁻⁶ /K, e:α = −1.385 ×10⁻⁵, giving **p^S = −2.36 to −2.66 ×10⁻⁴ C/(m² K)**. The sign is quoted relative to the poling direction, which is the solver's +x3 (the axis where e33 > 0), so **p3 < 0** in the solver. The solver's D and entropy equations carry the same p with the Maxwell-consistent sign, so no extra sign change is needed. HIST has p3 = 0 (no pyroelectric coupling in any historical run).
- **PZT-4 thermal conductivity.** No PZT-4-specific measured value was found. The only printed value is about 1.8 W/(m K) for generic PZT [N91]. The code's 1.25 W/(m K) has no traceable source. → **assumed parameter, range 1.25–1.8.**
- **CoFe2O4 heat capacity.** [Lu16] gives Cp = 140.81 J/(mol K) at 395 K; with M = 234.62 g/mol this is **≈ 600 J/(kg K)**, for microtubes at 395 K (room-temperature value slightly lower). The Dulong–Petit limit (7 atoms × 3R / M) is ≈ 744 J/(kg K). The code's 640 J/(kg K) is plausible but not a measured value. → **assumed parameter; 600 is the best-supported estimate.**
- **MGT K\*.** No source; it remains a model parameter. Admissible only for τK*/K ≤ 1 (docs/11 §6). → present as dimensionless τK*/K ∈ [0, 1) and ωτ.

## 5. Branch-tracked comparison, HIST vs PZT4C (item 4)

Heat off, h = 1 µm, same tracker as WP1 (MAC overlap, Hungarian assignment, adaptive step; an unresolved step stops the run). cL is the same for both sets (it depends only on c44, e15, ε11, ρ, which are unchanged). Historical files in `wp1/out/` are untouched; the PZT4C runs are separate files `wp2/out/pzt4c_*`.

**γ = 0 (Liu limit), k~ 0.05–2.0** (`pzt4c_map_g0.txt` vs `wp1/out/map_g0.txt`):
- 81 points, 8 branches (HIST 7), no unresolved step, min accepted MAC 0.906, max smin 9.7e−14.
- All SH (Liu) branches are unchanged: fundamental Love branch 1.1426 → 1.0056, c/cL = 1.025458 at k~ = 0.75 and 1.016983 at k~ = 1.0, exactly as HIST and as in the Liu reproduction. Second and third SH branches also start and end at the same values (1.1487 → 1.0496; 1.1492 → 1.1293).
- Only the in-plane (SH 0) branches move, e.g. the lowest from 0.7586 to 0.7282 c/cL at k~ = 2, and one more in-plane branch appears below the cutoff near k~ = 1.9.
- At γ = 0 SH and in-plane decouple, so their branches really cross (10 index-changing links); the negative "separations" in that file are those crossings, not errors.
- **Conclusion: the Liu benchmark is identical for both sets.**

**γ = 45°** (`pzt4c_map_g45.txt`, `pzt4c_fine45.txt` with step 0.005 on k~ 0.5–1.25, vs `wp1/out/investigate_45.txt`):

| branch (sorted at k~ = 1) | HIST c/cL | PZT4C c/cL | change | SH (HIST → PZT4C) |
|---|---|---|---|---|
| 0 | 0.783230 | 0.755253 | −3.57 % | 0.218 → 0.257 |
| 1 | 0.942693 | 0.921538 | −2.24 % | 0.650 → 0.532 |
| 2 | 0.988150 | 0.969214 | −1.92 % | 0.565 → 0.651 |
| 3 | 1.098346 | 1.091740 | −0.60 % | 0.591 → 0.600 |

- The avoided crossing between branches 1 and 2 stays, but moves: **HIST gap 0.04522 cL at k~ = 1.020; PZT4C gap 0.04291 cL at k~ = 0.925** (grid step 0.005). Gap −5 %, location −0.095 in k~.
- So k~ = 1 is on the opposite side of the avoided crossing with PZT4C: the SH-rich root at k~ = 1 is the lower one (0.650) for HIST and the upper one (0.651) for PZT4C. A WP3 result reported at a fixed k~ near 1 would change its mode character with the data set.
- Branches 3 and 4 show a second avoided crossing inside the window with PZT4C (0.0198 cL at k~ = 1.135); for HIST the smallest 3–4 separation in the window was at its edge (0.0212 at k~ = 1.25).
- Fine scan: 151 points, no unresolved step, min accepted MAC 0.965, max runner-up 0.0008, no index-changing link.
- **Not yet redone for PZT4C:** the tracking in γ from Liu's mode at γ = 0 to γ = 45° (WP1 `investigate_45` part b). It must be repeated before WP3 to identify which 45° branch continues Liu's mode; the SH fraction alone is not used for that.

## 6. Heat on: what the data choice does to thermal damping (`out/pzt4_heat.txt`)

γ = 45°, k~ = 1, ΔT = 0; each root followed from HIST to the new data by continuation (8 steps, MAC ≥ 0.9 per step; final MAC to HIST 0.93). Damping is Im c / Re c (dimensionless). "assumed" = PZT4C with p3 = −2.36e−4 C/(m²K), K = 1.8 W/(mK), C_CFO = 600 J/(kgK).

| h, law (ωτ0) | root | HIST | PZT4C / HIST | assumed / HIST |
|---|---|---|---|---|
| 1 µm, Fourier | 1 | −6.44e−8 | 1.36 | 1.85 |
| 1 µm, Fourier | 2 | −5.29e−8 | 0.65 | 0.44 |
| 10 nm, Fourier | 1 | −3.03e−6 | 1.22 | 1.12 |
| 10 nm, Fourier | 2 | −1.76e−6 | 0.99 | 0.83 |
| 10 nm, LS (≈ 1.5) | 1 | −1.83e−6 | 1.32 | 1.38 |
| 10 nm, LS (≈ 1.6) | 2 | −1.16e−6 | 0.87 | 0.66 |

(1 µm LS equals 1 µm Fourier to 1 %, since ωτ0 ≈ 0.015.)
- Re c changes only through the stiffness (−2.24 % and −1.92 %, as in §5); the thermal inputs change Re c by < 4e−6 relative.
- Damping changes by a factor 0.44 to 1.85, and for root 2 even the direction of change depends on the inputs. **Absolute thermal-damping numbers are therefore not predictive.**
- The dimensionless trend is robust: at h = 10 nm the LS/Fourier damping ratio is 0.60 / 0.66 (HIST), 0.65 / 0.58 (PZT4C) and 0.74 / 0.53 (assumed) for roots 1 / 2. LS lowers the damping at ωτ0 ≈ 1.5 in every case.

## 7. Recommendation

1. **Adopt PZT4C for all γ ≠ 0 work** (WP3 onward): c^E = 139.0, 77.84, 74.28, 115.41, 25.6, 30.58 GPa from Clevite (1965) via [N91], agreeing with [Y06]; e31 −5.2, e33 15.1, e15 12.7 C/m²; ε11 6.46 nF/m, ε33 635 ε0; ρ 7500. Cite [N91] (Clevite 1965) and [Y06]; cite [L08]/[J06] for the anti-plane constants. Do not cite TP-226 unless it is obtained and checked.
2. **Keep HIST** only to reproduce WP1/WP2 and earlier results, and label it in code and docs as "historical mixed set (PZT-2 in-plane stiffness)". If any earlier result with HIST at γ ≠ 0 was shown to anyone, it needs a note.
3. **Liu validation is unaffected** (γ = 0 SH branches identical).
4. **Thermal constants** (all assumed, with ranges): PZT-4 p3 = −2.4e−4 C/(m²K) (range −2.36 to −2.66e−4; sign negative along poling) or 0 to switch it off; PZT-4 K 1.25–1.8 W/(mK); CoFe2O4 C ≈ 600 J/(kgK) (range 600–744); CoFe2O4 m3 = 0 (single unverified source for −36.2e−5); MGT τK*/K ∈ [0, 1) and ωτ as dimensionless inputs.
5. **Present heat effects as dimensionless trends** (ratios to Fourier, ωτ dependence), not as quantitative predictions.
6. If approved, the change in code will be a new named dict (e.g. `PZT4_CLEVITE`) added beside the historical `PZT4`, with WP3 scripts choosing it explicitly; the historical dict stays as it is.

## 8. Also in this step: one more tracking fix in WP1

While checking the WP1 cleanup, one place was found that item 2 of the cleanup had missed: the inline γ-tracking loop in `wp1/investigate_45.py` (part b) still accepted an unresolved link once the γ step was ≤ 0.01°. It now raises `UnresolvedLink` like the other trackers. `investigate_45.py` was rerun: no link was unresolved, and all its outputs (`investigate_45.txt`, `.log`, `_tracks.csv`) are byte-identical to the committed ones. Recorded in docs/10 §16.

## 9. Open items for the review

- TP-226 itself (if the author or the reviewer can obtain it, check which material its table describes).
- A PZT-4-specific thermal conductivity, and the CoFe2O4 room-temperature heat capacity from [M23].
- The 4–5 % internal inconsistency of ε^S in the Clevite table (§3).
- γ-tracking of Liu's mode to 45° with PZT4C (§5), before WP3.
