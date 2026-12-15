# CORRECTNESS AUDIT — commit `a2b2cfac` (branch `q1-presentation-polish`)

- Date: 2026-12-15 (UTC). Auditor branch: `arena/51668165-irregularity` (HEAD `f272824`).
- Scope: read-only audit of numbers, equations and claims in the manuscript baseline `a2b2cfac`.
  Nothing under `paper/manuscript`, `paper/figures`, `paper/data`, `paper/programs` was modified
  (`git status -- paper/` = 0 before and after). Findings only; no repairs.
- Out of scope by instruction: language, formatting, journal style, literature.
- Method: `python3 paper/programs/verify_numbers.py` (14/14 OK, exit 0); independent re-computation
  from `paper/data/*`, `code/thermo_inclined/wp4*/out/*` (numpy 2.4.6); equation re-derivation by hand;
  visual inspection of all figure PNGs `fig02`–`fig14`, `fig16`, `fig17` (15 files; `fig01` out of range).
- Standing caveats honoured: spot checks are stated per item, not exhaustive; verification ≠ validation;
  no number, reference or check was invented; unverifiable items are listed as NOT VERIFIED with reason.

---

## 1. Findings

Severity key: **INCONSISTENCY** = stored evidence disagrees with the text as written;
**UNSUPPORTED** = claim searched for, no stored evidence found (internally consistent or plausible);
**MINOR** = rounding/display-level mismatch, no effect on conclusions.

| ID | Severity | Location | Paper says | Evidence says | How checked |
|----|----------|----------|------------|---------------|-------------|
| F-01 | INCONSISTENCY | `sec4_verification.tex:5` (tension with `sec5_results.tex:53`) | MAC of trapped modes followed along local depth d "stays above 0.9999 for every mode that persists"; the only mode that disappears at larger depth is the highest one | Stored stepwise MACs are all < 0.9999: x12 Ω0 = 0.998925, x34 Ω0 = 0.995301, x34 detuned = 0.991682 (`mech_detuned.json` minmac; `mechanism.txt` same); `reduced.py:52` shows minmac = min over **adjacent-d step** MACs, i.e. the same quantity sec4.1 describes; sec5 itself quotes "above 0.991" for this tracking (consistent with data). The only stored 0.99998 (`mode_identity_TC120.json`, `chk3.py`) is a **material-interpolation** continuation (λ 0→1), not depth. All modes persist to d = 0.3h in stored runs (`k` finite 41/41), so no disappearance is shown | grep/read `reduced.py`, `chk3.py`; dump all `minmac`; npz finiteness |
| F-02 | INCONSISTENCY (marginal, +4 %) | `sec5_results.tex:49` (Fig. 8c) and `sec6` item 3 | all-mode model differs from full solution "below 3×10⁻³ for s/λ0 > 14" (lower pair) | max \|all − SEM\| for s > 14 = **0.003122 at s = 16.5** (SEM 0.27729, all 0.27417); two-mode = 0.002624 (within bound); s ≤ 14 max = 0.0081 ≤ 10⁻² ✓ | `mech/x12_H0.3.npz` two/all vs `scan/x12_H0.3.csv`, exact at shared grid points |
| F-03 | INCONSISTENCY (marginal, +4 %) | `sec5_results.tex:49` (Fig. 8d) | "With all trapped modes the agreement is within 0.004 for s/λ0 ≥ 14" (upper pair) | max \|all − SEM\| for s ≥ 14 = **0.004168 at s = 42.5** (SEM 0.54986, all 0.55403) | `mech/x34_H0.3.npz` vs `scan/x34_H0.3.csv` |
| F-04 | INCONSISTENCY | `sec5_results.tex:25` (Fig. 14d) | second-pair radiated "between 0.002 and 0.05 at the widths 13 and 18.5" | `freq_x34.csv` s = 13: radiated 0.0129–**0.0664** (max at r = 0.90) > 0.05; s = 18.5: 0.0017–0.0486 ✓; Fig. 14(d) visibly shows the 0.066 point; the following sentence ("larger at the lower frequencies") does not restore the stated bound | parse `wp4_addendum/out/freq_x34.csv`; Fig. 14 PNG |
| F-05 | INCONSISTENCY (boundary label) | `sec5_results.tex:33` (Fig. 6c) | "white area below Ω/Ω0 = 0.896 marks frequencies at which M4 is below its cut-off, according to Fig. 3(a)" | `disp.npz`: M4 (col 4) first valid at Ω = 6.775, NaN at 6.750 → r_cut ∈ **(0.889, 0.892]** with Ω0(x34) = 7.59283; 0.896 → Ω = 6.803 lies outside the bracket (one disp grid step = 0.025 in Ω). Fig. 3(a) shows M4 starting at ≈ 6.775. Map grid Δr = 0.0167 cannot resolve the boundary, so the map itself neither confirms nor refutes 0.896 | `disp.npz` validity scan; `make_figs.py` f3; Fig. 3/6 PNGs |
| F-06 | INCONSISTENCY | `sec5_results.tex:79` | "at the width s/λ0 = 6.75 … the partner power of set A is 0.8498" | `chk12.log`: `T_at_6p75 = 0.849403`; 0.8498 is the **refined maximum at s = 6.663** (`refined_T = 0.849772`) — the parenthetical in the same sentence states the max is at 6.66, so the value at 6.75 is 0.8494 (→ 0.85) | `chk12.log` |
| F-07 | MINOR | `table_S3.tex`, row M1, s/λ0 = 58.6 | Radiated = 1.0×10⁻¹² | `port_checks.json` `flat_x12_s58.6.radiated` = **8.65×10⁻¹³** (→ 8.7×10⁻¹³ at 2 s.f.) | `port_checks.json` vs table |
| F-08 | MINOR | `sec6_conclusions.tex`, Appendix B (`app:asym`) | maxima at Δφ/π = 3.3, 5.5, 7.5, 9.7, **11.7**, 13.8, 15.8, 17.8, 19.8 | `edge_analysis.json`: 11.6466 → **11.6** at 1 d.p.; the other eight values round correctly (3.328→3.3, 5.491→5.5, 7.487→7.5, 9.650→9.7, 13.810→13.8, 15.806→15.8, 17.803→17.8, 19.799→19.8) | `edge_analysis.json` |
| F-09 | MINOR | `sec5_results.tex:33` (Fig. 6c) | "the largest value on the map is at the edge of the width range, s/λ0 = 40, at the lowest frequency for which both modes are trapped" | `map_x34_CLEVITE.npz` ch0: grid max = **0.87538 at (r = 0.9167, s = 36)**; (r = 0.90, s = 40) = 0.87498 — interior higher by 4×10⁻⁴ (visually indistinguishable). The star is the Table-optimum (0.9046, 39.42) = 0.8869, which is at the edge ✓ | full argmax over map npz |
| F-10 | MINOR | `sec5_results.tex:18` | x34 radiated "about 0.23 at s/λ0 = 2 to 4" and "about 0.06 for s/λ0 = 8 to 10" | scan: s = 2–4 → **0.225–0.260** (mean 0.25); s = 8–10 → **0.060–0.073** (mean 0.067); quoted figures sit at the lower edge of each range | parse `scan/x34_H0.3.csv` |
| F-11 | MINOR | `sec5_results.tex:18` | "partner M4 takes 0.82 at s/λ0 = **6.7**" | grid maximum at **s = 6.75** (0.817403 → 0.82 ✓ value correct); position 6.75 stated as 6.7 at 1 d.p. (`chk12` refined 6.764 → "6.76" elsewhere) | scan + `chk12.log` |
| U-01 | UNSUPPORTED | `sec5_results.tex:81` | metallised wavenumbers (7.2388, 6.2636, 5.6321, 4.8884) and "M2 changes by up to 8 %" | tuple absent from the entire repo (grep `6.2636`/`5.6321`/`7.2388` → manuscript + ledger only); internally self-consistent (5.8276→6.2636 = 7.5 %; open tuple (7.2385, 5.8276, 5.5155, 4.8063) = `mech` npz k[0] ✓). The scattering-level metallised results are verified separately (0.153/0.116, searches, penalty) | repo-wide grep; npz cross-check |
| U-02 | UNSUPPORTED | `sec4_verification.tex:8` | 3×3 grid with p = 6, Ls = 4.5h, β = 6: 0.9711 centre, neighbours 0.9349–0.9682 at ±0.001 in r or ±1 in s | no stored output anywhere (grep `0.9349` → manuscript + ledger only); `0.9682` occurs coincidentally in the Fig. 16b zoom at a different point (0.917, 60); `0.9349` absent | repo-wide grep; zoom npz |
| U-03 | UNSUPPORTED | `sec5_results.tex:51` (ablation) | at s/λ0 = 13: SEM 0.0434, pair 0.1964, **+M2 0.0473**, **omit-M2 0.2089**; at 30: 0.2602, 0.0090, 0.2578, **0.0106**; complex errors **0.4684 / 0.0029 / 0.4648** | verified: SEM 0.043435/0.260156 ✓, pair 0.196415/0.009043 ✓ (npz `two`), +M2@30 = 0.2578 ✓, complex pair 0.4684 ✓ and +M2 0.0029 ✓ (`mech_detuned.dt`); **not stored**: "+M2 only" @13 (0.0473), omit-M2 model (0.2089, 0.0106, 0.4648) — `mech` npz has only `two`/`all`, `mech_detuned` only pair/M2M3M4/all | npz + `mech_detuned.json` + grep for omit-variant |
| U-04 | UNSUPPORTED | `sec5_results.tex:79` | set B, same geometry/frequency, M1→M2 at s/λ0 = 6.75 = **0.49** | no direct stored value: `chk12.log` has no x12-TC20 row (only x34-TC20: 0.265 ✓ for the paired 0.27); width grid (0.5 step): 0.4757 @ 6.5, 0.5283 @ 7.0 → linear 0.502; 0.49 plausible (curve concave) but unverified | `chk12.log`; `ds2_x12_TC20_width.csv` |
| U-05 | UNSUPPORTED | `sec5_results.tex:56` | first maximum displaced from odd multiples of π by "about 0.1π" | `edge_analysis.json` starts at s = 20 (offset 0.328π from 3π); extrapolating the measured mean slope 0.1664π/λ0 back to s = 6.75 gives ≈ 0.12π — consistent, but not stored; eighth maximum (s = 95): 0.806π ✓ stored | `edge_analysis.json` + linear extrapolation |
| U-06 | UNSUPPORTED | `sec4_verification.tex:20` | "the radiated power lies between 0.0194 and 0.0200 on **all** meshes" (Table longfem, 5 rows) | the four `chk9` meshes: 0.01996, 0.01997, 0.01954, 0.01939 → [0.01939, 0.01997] ✓; the **coarse** mesh radiated is not stored (`indep.json` coarse has partner/same/ndof only; coarse partner + same = 0.9723 leaves 0.0277 for radiation + other modes, cannot be closed) | `indep.json` keys; `chk9.log` |

No **ERROR**-severity finding: no broken equation, wrong sign/factor, or fabricated dataset was found.

---

## 2. Checked and found correct

### 2.1 Equations (Sec. 2, 3, appendices A–C) — hand re-derivation
- Sec. 2: index symmetry Q_ab^T = Q_ba; e^(−iωt) convention and the balance equation; time-averaged
  power formula; eq:map / eq:chain chain rule; eq:safe re-derived from the weak form with λ = ik and
  †-conjugation → exactly λ²K11 + λ(K12 − K12^T) − (K22 − Ω²M_h) = 0 (K21 = K12^T proven); eq:F =
  (λK11 + K12)W boundary flux; eq:dtnR/dtnL on the modal basis; PML ζ-stretching inside the integrals.
- Sec. 3: eq:local A = H + d′H₁ + d′²H₂ matches Appendix A3–A5 (A3 second form = A·y, A4 = A3 minus
  d′∂_dΦ, A5 D_nm with the same J denominator); eq:cm denominator J(Φ̃_n,Φ_n) via vanishing cross-J;
  eq:asymT edge boundary term −4H₀C/(isΔk)·(1 + e^{iΔφ}) equals Appendix B4; |t| = 8H₀|C|/(s|Δk|)
  and the envelope (E/(s/λ0))² with E = 8H₀|C|/(λ0|Δk|) — factors 2/π and units checked.
- c_L formula re-derived from the TI rows (D₁ couples S₁₃ via e₁₅, ε₁₁ not ε₃₃): 2596.6 m/s vs paper
  2597 ✓; λ0 = 2π/5.8276 = 1.0782 (→1.078) and 2π/7.1157 = 0.883 ✓ (two reference frequencies,
  Ω0 = 5.4491 and 7.59283, confirmed in `disp.npz` scalars and `freq_*.csv`).
- Appendix C rounded profile: value and slope continuous at both junctions, support = a²/x0 > a ✓.
- The "reduces to AMM eq. (54)" chain does **not** appear anywhere in the manuscript ✓.

### 2.2 Programmatic verification
- `verify_numbers.py`: 14/14 OK (exit 0). `git status -- paper/` = 0 (unchanged by this audit).

### 2.3 Tables (all rows traced to raw data)
- `table_opt` 5 rows ✓ (incl. w40 0.905/39.4/0.8869/0.0570; long 0.921/58.6).
- `table_mech` full grid ✓ from `chk10.log` + `mech_detuned.json` (r1.0, brackets, r0.9206, x12 rows;
  dT/dt incl. pair 0.4684, +M2 0.0029, 0.015486→0.015; radiated column 0.060/0.005/0.003/0.003/0.002
  and 0.024/0.008/0.020/0.015/0.020 ✓; min MAC → ">0.991" ✓).
- `table_rad` (= S2) 8 rows ✓: PML + flux = direct = deficit (rows 1–4 from `radiation.txt`,
  rows 5–8 from `radiation_chain.json`); max direct−deficit difference 4.52×10⁻¹³ ≤ 5×10⁻¹³ ✓
  (supplement S2 claim "5×10⁻¹³ or better in all rows" ✓; "first four production, last four scan" ✓).
- `table_mat` %-differences ✓ (19.4/10.8→11, 9.5→10, 8.75→9); `table_longfem` 5 rows ✓
  (coarse 0.9327/−3.8×10⁻², finest 0.9711/+5.4×10⁻⁴, ndof 2.1×10⁵…6.3×10⁵; coarse mesh config
  hx 0.170, 4/7/4 = `chk2.py`); `table_S1` 6 rows ✓; `table_S3` (a,b,c) ✓ except F-07.

### 2.4 Abstract and Conclusions — item-by-item
- 0.988 (0.987556) and ≈0.97 (0.970573) ✓; 0.91 of crossing frequency (0.9103/1.0016 = 0.909 → 0.91) ✓,
  width 9.9 (9.9098) ✓; 58.6 ✓; reopt moves 3×10⁻⁴ (2.97×10⁻⁴) and 0.1 (0.126 → 0.1 at 1 d.p.) ✓;
  FEM finest 0.9711 ✓; two-/three-mode 0.999 (0.998620) and 0.991 (0.990677) vs 0.971 (0.970570) ✓;
  excess 0.028 (0.02805) → 0.020 (0.02011) ✓; radiated 0.0196 = `radiation_chain.direct` 0.019648 ✓;
  reflected < 10⁻⁴ (max 4.78×10⁻⁵) ✓; model bound 10⁻²/3×10⁻³ see F-02; 10 and 60 wavelengths ✓;
  independent FEM "about 10⁻³" ✓ (differences 5×10⁻⁶…5.4×10⁻⁴, amplitude 2.2×10⁻³).
- Sec. 6 statements of locality ("local maxima, not global optima"; "no convergence order … no error
  bound"; "proximity does not establish that radiation causes the discrepancy") are consistent with
  the data and were **not** recommended for removal (per instruction).

### 2.5 Sec. 4 verification numbers
- 55-point dispersion: max rel. diff 8.1×10⁻⁵ < 10⁻⁴ ("8×10⁻⁵") ✓ (`bench.csv`).
- Biorthogonality 1.45×10⁻¹³ ("10⁻¹³") ✓; cross-power 4.66×10⁻⁷ ≤ 5×10⁻⁷ ✓; ±k pairing 9.6×10⁻¹⁴ ✓
  (`audit_modes.json`); mode identity min MAC 0.99998 (material scenario) ✓.
- p5→p7 at two optima: 3.2×10⁻⁶ and 5.0×10⁻⁵ < 10⁻⁴ ✓ (`conv.json`, Fig. 2c).
- Long-dip sensitivity: 0.9706 / 0.9705 / 0.9705 / 0.9711 (Ls 4.5) / 0.9719 (β6) ✓; "truncation
  ≈6×10⁻⁴" and "absorbing ≈1.4×10⁻³" ✓ with the p6 reference (5.65×10⁻⁴, 1.37×10⁻³).
- FEM vs SEM amplitudes 9×10⁻³ / 2.2×10⁻³, phases −0.53° / −0.13° ✓; finest vs SEM-refined
  (0.9711209 − 0.971116 = 5×10⁻⁶) ✓; two finest vs SEM scan +3.1×10⁻⁴ / +5.4×10⁻⁴ ✓.
- Ports: |T−1| ≤ 4×10⁻⁷ (3.9×10⁻⁷) ✓; port move 0.5/2 → 3×10⁻⁶ (3.02×10⁻⁶) ✓.
- Reciprocity ≤ 8×10⁻⁶ (max 7.82×10⁻⁶ over all scans; `gain.txt` 7.8×10⁻⁶) ✓ and < 10⁻⁷ in the
  coupled-model comparison scans (max 2.8×10⁻⁸) ✓; min radiated −6×10⁻⁶ (−6.43×10⁻⁶) with exactly
  one point < −10⁻⁶ ✓ (`gain.txt`).
- Metallised scattering: 0.153 / 0.116 (0.152895 / 0.115688) ✓; penalty agreement 2×10⁻⁴ (1.80×10⁻⁴) ✓;
  local searches 0.996 @ (1.223, 10.2) and 0.988 @ (1.022, 19.5), nfev 50 ✓; ratios "one third in
  frequency" (1.344) and "factor three in width" (58.59/19.53 = 3.00) ✓.
- Gaps: 0.31/0.17 (set A) and 0.38/0.28 (set B) ✓ (`ds2_*.csv`: 0.31215, 0.17271, 0.38181, 0.28384);
  crossings at r = 1.0016/1.0028 vs 1.2084/1.2363 ✓.

### 2.6 Sec. 5 numbers (beyond the findings above)
- Width scans: x12 first max 0.8494 @ 6.75 → 0.85 ✓, node 13.5 (0.0001) ✓, 0.5968 @ 19.75 → 0.60 ✓,
  0.434/0.321/0.241 → 0.43/0.32/0.24 ✓; radiated 0.0504 @ s = 2 → 0.05 ✓, max 0.0067 for s ≥ 6 < 0.01 ✓;
  x34: 0.8174 → 0.82 ✓, node 0.0434 (not zero) ✓, second max 0.338 → 0.34 ✓, third mode 0.641 → 0.64 ✓,
  0.683 @ 40.3 → 0.68 ✓, 0.777 @ 54.4 → 0.78 ✓, node 47.5 ✓, radiated < 0.02 for s > 12 (0.0181) ✓;
  H0 = 0.1: 0.345 → 0.35 and 0.745 @ 17 → 0.75 ✓; "other trapped negligible" for x12 (max 0.019) ✓.
- Frequency scans (Fig. 14): 0.9227 @ r = 0.97 → 0.92 ✓; > 0.8 from 0.917 to 1.009 → "0.92 to about
  1.01" ✓; x34 0.8444 @ 0.99 → 0.84 ✓ with half (0.423/0.38) at 0.92/1.04 ✓; node set: 0.799 @ 0.90
  → 0.8 ✓; first-pair radiated ≤ 0.0069 < 0.01 ✓; second pair 0.048–0.096 → "0.05 to 0.1" ✓ (the
  s = 13 bound is F-04).
- Maps: 0.984 at (0.90, 10) ✓; search 0.9876 @ (0.910, 9.91), radiated 0.008, same 0.003 ✓;
  set B 0.907 map / 0.909 search @ (1.085, 9.71) ✓; set B M3M4 0.952 map / 0.954 search @ (1.029,
  17.9) ✓; long map 0.9586 → 0.959 @ (0.92, 58), width step 2λ0 ✓; local max 0.9706 @ (0.9206, 58.6)
  with 0.020 radiated ✓; zoom > 0.95 span: two adjacent grid points (step 1.5) with both neighbours
  below → ≈ 3λ0, consistent with "about 3λ0" ✓ (grid-limited).
- Materials (Fig. 13): 0.8498 max @ 6.66 and 0.8174 @ 6.76 ✓; set B same-geometry 0.265 → 0.27 ✓
  (0.49 is U-04); width redesign 0.8122 → 0.81 @ 12 and 0.8921 @ 21.4 → 0.89/21.4 ✓; adjusted
  0.909/0.954 ✓; own-crossing 0.8429 @ (1.0016, 6.62), 0.8014 @ (1.0028, 6.71) ✓; set B 0.72 and
  0.6237 @ 26.5 "not the first maximum" ✓; plotted maximum 0.8125 @ 7 ✓; "up to 0.01 lower" ✓
  (0.8174 − 0.8125 = 0.005).
- Couplings (Fig. 7 / `mechanism.txt` / `couplings_detuned.json`): M1: |C| 4.042 → 4.0 at d = 0 and
  0.673 → 0.7 at 0.3 ✓; Δk 0.3122 → 0.31 to max 0.6005 → 0.60 ✓; others ~13× smaller ✓;
  M3: 7.864 → 7.9 at d = 0 ✓, C(b3,b2) max 7.1145 @ 0.245 → "7.1 at ≈0.25" with dk-min at 0.25 ✓;
  detuned: C(b3,b2) 0.0259 → 0.03, 4.658 → 4.7 at 0.3 ✓; C(b3,b4) 7.379 @ 0.095 → "7.4 at ≈0.1" ✓.
- Detuned comparison at s = 58.6: full 0.971 / two-mode 0.999 / +M2 0.991 / all 0.991 ✓; complex
  errors 0.0224 → 0.022 and 0.0148 → 0.015 ✓; "errors 0.02–0.06 vs 0.2–0.5" ✓ (stored ranges
  0.022–0.052 and 0.179–0.471). The d ≈ 0.36h crossing depth is a qualitative extrapolation
  (couplings grid ends at 0.3 with dk still decreasing: 0.2435) — see §3.
- Rounding/equal-support (Fig. 11, `edge.npz`): first maxima 0.8443 → 0.84 and 0.7971 → 0.80 ✓;
  s ≥ 20 maxima 0.5968/0.5515/0.3596/0.0423 → 0.60/0.55/0.36/0.04 ✓ and 0.769/0.7073/0.4887/0.2426
  → 0.77/0.71/0.49/0.24 ✓; equal support 20λ0: 0.597→0.025, 0.294→0.054 ✓; 30λ0: 0.260→0.367 ✓.
- Phase/edge analysis (Fig. 17, `edge_analysis.json`): nine maxima Δφ/π = 3.328…19.799 (one rounding
  issue, F-08); offsets below 2πN: 0.672π @ s = 20 → 0.7π ✓, 0.201π widest → 0.2π ✓; sampling step
  0.1664π → "0.17π" ✓; remainder/edge ranges read off Fig. 17(d): 0.19–0.35 (claimed 0.19–0.37),
  0.24–0.53 ✓, 3.6–5.6 ✓; edge-term maxima displaced ≈ 3λ0 for s ≤ 70 (computed 4.0, 3.1, 3.1,
  2.1 λ0), ≈ 1.2λ0 for s ≥ 83 — the uniform "about 3λ0" is only representative for s ≲ 70 (noted,
  not elevated to a finding: figure panel and text refer to the shown range).
- Power balance / reciprocity figures (Fig. 9): transmitted ≈ 1, radiated matches scan (0.05 → 10⁻⁴),
  reflected ≤ 10⁻⁴; |T_mn − T_nm| panels match computed 1×10⁻⁹ (x12) and 2.8×10⁻⁸ (x34) ✓.

### 2.7 Figures — visual audit (all 15 PNGs, fig02–fig14, fig16, fig17)
- fig02: closed-form overlap; max rel. diff just below 10⁻⁴; |T_p − T_7| curves match `conv.json`;
  FEM-vs-SEM scatter consistent with table rows. fig03: branch onsets (M2 3.775, M3 5.250, M4 6.775)
  match `disp.npz`; panel (d) energy shares match `P_CLEVITE` (0.77/0.56 @ Ω = 4; 0.71 > 0.45 @ 7).
- fig04: panel structure matches `make_figs.py` f4 (r = 0.85, 1.0, 1.15; M1 top, M2 bottom).
- fig05: all quoted peaks/nodes/radiated values visible (see §2.6). fig06: stars and labels
  0.988/0.909/0.954 at Table-optimum positions; 0.5/0.9 contours; white regions present; panel (c)
  star at the edge ✓ (grid-max nuance = F-09). fig07: |C| curves match couplings (4.0→0.7, 7.9,
  7.1 @ 0.245). fig08: (a) three curves indistinguishable; (b) two-mode failure visible (~0.7);
  (c,d) error envelopes consistent with F-02/F-03 magnitudes. fig09: balance and reciprocity as above.
- fig10: panel titles match Table/text (0.99 @ 0.91/9.9; 0.85 @ Ω0; node T = 0.00; set B 0.95 @
  1.03/17.9). fig11: rounding curves match `edge.npz` (eyeball; data values in §2.6). fig12:
  inverse-square slopes; leading-order vs period maxima consistent with `edge_asym` ratios
  (0.78/1.21); M3M4 H0 = 0.3 dashed far above until s ~ 10³ ✓ "approached slowly". fig13: curves
  match §2.6 incl. set-B red first peak ≈ 0.50 (`chk12` 0.4996) and global 0.62 @ 26.5. fig14: as
  §2.6 (incl. F-04 visible). fig16: star (0.92, 58), white box, 0.95 contours, scan/refined diamonds,
  7×7 dot grid. fig17: as §2.6.

---

## 3. Not verified (and why)

1. **U-01 metallised wavenumber tuple** — no stored run exists in the repo (exhaustive grep); the
   open-surface half of the sentence is verified. Not verifiable without the author's raw output.
2. **U-02 3×3 neighbour grid** — no stored output; 0.9349 appears nowhere but the manuscript.
3. **U-03 ablation omit-M2 / +M2@13 values and two complex errors** — model variants not stored;
   every other number in that paragraph is verified.
4. **U-04 x12-TC20 @ 6.75 = 0.49** — no direct evaluation stored; bracketed by 0.476–0.528.
5. **U-05 first-maximum offset 0.1π** — data start at s = 20; extrapolation consistent only.
6. **U-06 coarse-mesh radiated** — not stored; four of five meshes verified.
7. **F-01 sub-claim "only the highest mode disappears at larger depth"** — stored tracking stops at
   d = 0.3h with all modes present; a deeper continuation was not found.
8. **d ≈ 0.36h crossing depth (sec5.7)** — `couplings_detuned` grid ends at 0.3 (dk still falling,
   0.2435); the value is a plausible extrapolation but not stored. Qualitative claim ("crossing
   outside the dip") is supported.
9. **Fig. 17 "first-order differs by at most 7 % beyond s ≈ 58"** — curves overlap visually; the
   exact 7 % needs the underlying numeric series (not found in `paper/data` or `wp4*` outputs).
10. Literature, language, formatting: excluded by instruction (not verified, not attempted).

---

## 4. Adversarial review — three strongest objections and whether the data answers them

1. **"The optima are grid artifacts / 'global' language oversells local searches."**
   *Data answers it:* yes, largely. The paper itself never claims global optima ("local maxima … not
   global optima", "no higher value was found within the region sampled", "global maximum is not
   established"); the grid-vs-local gap (0.959 sampled vs 0.9706 refined) is explicitly explained;
   the refined value moves only 2.97×10⁻⁴ / 0.13 under re-discretisation and is reproduced by an
   independent FEM to 5×10⁻⁶. Residual exposure: no multi-start global search — acknowledged in text.
2. **"Coupled-mode accuracy claims are overstated: two bounds fail and the ablation is not
   reproducible from the deposited data."**
   *Data answers it:* partially — this is the audit's main gap. Absolute errors are small (≤ 10⁻² /
   ≈ 3–4×10⁻³) and the model has no fitted constants (`audit`: C-block identity 0.0, J-defect
   10⁻¹⁵), but F-02 and F-03 exceed their stated bounds by ~4 %, F-01's 0.9999 is contradicted by
   every stored MAC, and the omit-M2/+M2@13 ablation numbers (U-03) are not recoverable. Not fully
   answered; needs text correction or deposited data.
3. **"Quantitative boundary-condition and cut-off claims lack stored backing."**
   *Data answers it:* partially. All scattering-level metallised results (0.153/0.116, 0.996/0.988,
   penalty agreement, ratio 1.34/3.0) verify exactly, but the wavenumber tuple (U-01) has no source
   file, and the white-edge 0.896 sits outside the stored dispersion bracket (0.889, 0.892] (F-05).
   Needs the author's raw run or a text adjustment.

---

## 5. Scope statement

- This is a **verification** of internal consistency against deposited data, not a validation of the
  physics against experiment (no measurements exist; stated in the manuscript).
- Every item above was checked exactly as described; grouped "checked correct" items list their
  source file or derivation. Spot checks of figure PNGs are visual (resolution-limited) and are
  marked as such. Nothing outside §1–§4 was audited (literature, language, style).
- No manuscript, figure, data or program file was modified; this file is the only new artefact,
  together with the AD-002/AD-003 replacements in `AUTHOR_DECISIONS.md`.
