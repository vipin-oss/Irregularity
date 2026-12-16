# Paper 2, validation step: the solver against the Kubrusly et al. (2019) SH wall-thinning benchmark

Branch `paper2-validation`, created from `q1-language-pass` at 64a897537b2dae5b944e5a51f413b108d9fa8b56. Date: 16 Dec 2026.
No N-dip array work was started. No existing file or result was changed.

## 1. Result in one paragraph

The elastic scalar-SH part of the solver, run as a free aluminium plate with a one-sided linear thinning, reproduces the
published numerical values of Kubrusly et al. (2019) Figs 12 and 13 (SH1 incident, 25% and 75% depth) to within 0.046
absolute on all eight plotted quantities (R11, R10, TT11, TT10 at two depths), when the paper's signal processing is
modelled: an 8-cycle tone burst, the 10 mm probe filter and time gating. This agreement depends on one input the paper
does not state, the time window of the burst. With a plain (rectangular) 8-cycle burst, which is the literal reading of
the paper, all eight quantities agree to within 0.046. With a Hann-windowed burst, seven agree to within 0.044 and TT11 at
25% depth is off by up to 0.126. A single-frequency (367 kHz) solution alone does not reproduce the figures: it is off by
up to 0.20 (TT11, 25%), because the paper's quantities are peak-to-peak amplitudes of gated, probe-filtered, dispersive
signals. The benchmark therefore checks the elastic SH scattering part of the solver together with a model of the
measurement, not the scattering coefficients alone. Results for PZT-4/CoFe2O4 remain predictions of the coupled model.

## 2. Source and data

| Item | Reference | How checked |
| --- | --- | --- |
| Benchmark paper | Kubrusly, Freitas, von der Weid, Dixon, "Interaction of SH guided waves with wall thinning", NDT & E Int. 101 (2019) 94–103, doi:10.1016/j.ndteint.2018.10.007 | Authors, title, volume, pages and DOI on the WRAP record (eprint 110381); read in full from the accepted manuscript there. PDF not committed. |
| Authors' tabulated values | Kubrusly, Freitas, von der Weid, Dixon, "Dataset on reflection and transmission coefficients of ultrasonic shear horizontal guided waves in plates with wall thinning", Data in Brief 21 (2018) 2179–2191, doi:10.1016/j.dib.2018.11.053 | Read on the official PMC record PMC6265498 (CC BY 4.0). Tables 9, 10, 15, 16 transcribed for 25% and 75% depth. |
| Second check candidate | Kubrusly, Dixon, "Application of the reciprocity principle to evaluation of mode-converted scattered shear horizontal (SH) wavefields in tapered thinning plates", Ultrasonics 117 (2021) 106544, doi:10.1016/j.ultras.2021.106544 | Title, authors, volume, article number and DOI checked on Crossref. Not read: see section 8. |

The Data in Brief tables were found during this step. They are the authors' own numbers at the machined taper angles,
so the quantitative comparison below uses them. The digitised curves (section 3) are used only between those angles.

## 3. Definitions used (details and page references in `paper/verification/kubrusly2019/definitions.md`)

| Quantity | Paper's definition | What the solver computes for the comparison |
| --- | --- | --- |
| Plate | Al, h = 8 mm, ρ = 2698 kg/m³, c_T = 3111 m/s (p. 6). Confirmed. | Same values. Lengths scaled by h, Ω = ωh/c_T. |
| Thinning | One-sided (Fig. 2, not said in words), linear tapers, ℓ = d cot α (Eq. 3), 150 mm long in total (p. 7) | One-sided, top surface; trapezoid or single edge (see section 5) |
| A_j | Maximum peak-to-peak amplitude of the time-gated signal of mode j; SH0 = symmetric part, SH1 = antisymmetric part (p. 10) | Peak-to-peak of the synthesised surface u_3 of each gated path |
| R_ij | A_j^(1)− / A_i^(1)+ (Eq. 5a) | Ratio of surface u_3 at position (1), first-edge echo only |
| T_ij | (A_j^(2)+ / A_i^(1)+)·√((h − d)/h) (Eq. 5b). Confirmed. | Not used (Figs 12 and 13 plot R and TT) |
| TT_ij | A_j^(3)+ / A_i^(1)+ (Eq. 5c), a "figure of merit", not a transmission coefficient (p. 10). Confirmed. | Ratio of surface u_3 at position (3), first pass through the thinned region, summed over its modes |
| Positions | (1) 69 mm before the first taper, (3) 73 mm after the second (Fig. 2) | Same |
| Excitation | 3-cycle sine force profile, λ = 10 mm (Eq. 4); "8 cycle tone burst", 311 or 367 kHz; no window stated (p. 7) | 367 kHz centre (SH1 figures); plain and Hann 8-cycle bursts; probe filter on excitation and reception |
| Normalisation | Surface displacement amplitudes | The solver's modal amplitudes are normalised to unit power flux. For j ≠ i, |r_ij| differs from the surface-amplitude ratio by √(k_i c_i /(k_j c_j)), c_0 = 1, c_n = ½. So surface-u_3 ratios are compared, not |r|², |t|² or flux amplitudes. |

Single frequency used: 367 kHz, the SH1 burst centre, where SH1 has λ ≈ 10 mm in the 8 mm plate. Approximation: one
frequency instead of the burst band (first spectral zeros at about ±46 kHz), no dispersion over the paths, no gating.

## 4. Solver extension and checks before the benchmark

**What was added.** `code/thermo_inclined/paper2/shplate.py`: an elastic scalar-SH free-plate option (u_3 only;
piezoelectric and piezomagnetic couplings off, γ = 0; traction-free bottom; no substrate and no PML) with a one-sided
linear (trapezoidal) thinning or a single thinning edge, and geometric mesh refinement at the corners. It reuses
`wp3/fe2d.py` (GLL nodes, SAFE modes, scattering with modal Dirichlet-to-Neumann ports) without changing it, and adds
`scatter2`, the same port condensation for ports of different thickness.

**How "off" reduces to the existing path.** The switch is not a flag inside `wp4/core.py`. `core.py` hard-wires the
clamped bottom, the substrate, the PML and the interface mapping, so a switch inside it would have meant editing the
paper-1 code. The free-plate option is a separate module. With it not used, the code path is exactly the existing one,
because no existing file was edited. Check (a2) below shows the new module and the existing `fe2d` route give the same
SH wavenumbers for a clamped strip. This was a modest change, not a larger one than expected; it is stated here because
it is not an in-file switch as the plan said.

Checks (`paper2/check_free_plate.py`, output in `paper2/out/check_free_plate.txt`):

| Check | Result |
| --- | --- |
| (a) Flat-plate SH dispersion vs ω² = c_T²(k² + (nπ/h)²), 14 propagating modes, Ω ≤ 12, n ≤ 3 | Max relative error 2.3e-6 (p = 6), 2.7e-11 (p = 8, used), 1.4e-13 (p = 10). SH0 and SH1 at 367 kHz: 2e-15 and 4e-15. |
| (a2) Clamped-bottom strip: new module vs existing `fe2d.safe_matrices` (5 fields, e = h = 0) | Max relative difference 1.3e-13; both equal (n + ½)π to machine precision |
| (b) Power balance Σ|r|² + |t|² − 1, both depths, ℓ/h = 0, 0.175, 1, 4.25, at 270, 367, 450 kHz, trapezoid and single edge | Worst 2.3e-12 |
| (b) Reciprocity ||S_mn| − |S_nm||, same cases | Worst 3.0e-12 |
| (c) Mesh and polynomial order, single edge at 367 kHz, against p = 12, hx = 0.25 h, corner level 5 | p = 8, hx = 0.4 h, corner level 3 (used): differences ≤ 5e-6 |
| (c) Corner refinement, sharpest case (step, 25% and 75%) | Max change from the reference: 6.8e-4 (no refinement), 1.3e-4 (1 level), 2.7e-5 (2), 5e-6 (3, used), 1.6e-7 (5). Element size and order matter much less than corner refinement. |
| Step limit | Tapers ℓ/h = 0.05, 0.01, 0.002 approach the step values; slowest is R10 at 75% (0.2136, 0.2370, 0.2432 vs 0.2446) |

These numbers show the discretisation error is far below the benchmark differences. They are not a convergence order or
an error bound.

## 5. How the paper's quantities were reconstructed

The paper gates each arrival (p. 7, ll. 149–152: the 150 mm defect is long enough that reflections from the two ends do
not mix). So the comparison builds the gated arrivals from single-edge solutions:

- R_1j: the echo from the first edge only, propagated to position (1).
- TT_1j: first edge → thinned region (each propagating mode m, phase over the flat thin part) → second edge (thin-side
  incidence) → position (3), summed over m. Internal reverberations arrive at least about 32 µs later, more than the
  22 µs burst, and are taken as gated out.
- Tone burst: 61 frequencies, 250–490 kHz at 4 kHz; excitation spectrum × probe filter P(k_1) × SH1 excitability 1/k_1;
  the received mode j is filtered by P(k_j); peak-to-peak of the inverse transform; ratio to the incident signal treated
  the same way.
- "full" (for illustration only): the whole 150 mm trapezoid at 367 kHz, ungated, so all echoes interfere.

`paper2/kubrusly_benchmark.py` computes 139 taper lengths (both depths, ℓ/λ = 0–5, plus every machined angle) in about
10 minutes on 4 processes; output `paper2/out/kubrusly_benchmark.csv`.

## 6. Comparison

Figures: `paper/verification/kubrusly2019/figs/fig12_comparison.png` and `fig13_comparison.png` (solver variants as
lines, digitised paper curves as dots, the paper's tabulated FEM values as ×, its tabulated experiments as open symbols).
Full point-by-point table: `paper2/out/compare_table.csv`.

Maximum absolute difference at the machined angles (8 for FEM; 4 at 25% and 7 at 75% for the experiment):

| depth | quantity | 367 kHz only | 367 kHz + probe | Hann burst + probe vs paper FEM | plain burst + probe vs paper FEM | plain burst + probe vs experiment | paper FEM vs experiment |
|---|---|---|---|---|---|---|---|
| 25% | R11 | 0.026 | 0.026 | 0.012 | 0.017 | 0.036 | 0.052 |
| 25% | R10 | 0.060 | 0.042 | 0.022 | 0.034 | 0.029 | 0.062 |
| 25% | TT11 | 0.198 | 0.198 | **0.126** | 0.022 | 0.037 | 0.025 |
| 25% | TT10 | 0.132 | 0.086 | 0.022 | 0.032 | 0.020 | 0.030 |
| 75% | R11 | 0.075 | 0.074 | 0.028 | 0.020 | 0.207 | 0.222 |
| 75% | R10 | 0.113 | 0.051 | 0.033 | 0.046 | 0.042 | 0.076 |
| 75% | TT11 | 0.036 | 0.036 | 0.044 | 0.028 | 0.087 | 0.100 |
| 75% | TT10 | 0.108 | 0.041 | 0.029 | 0.038 | 0.013 | 0.042 |

Uncertainty of the reference values: the tabulated values are given to 4 decimals (rounding ±5e-5). The digitised curves
carry ±0.004 (Fig. 12a), ±0.006 (12b), ±0.006 (13a), ±0.004 (13b) in value and ±0.02 in ℓ/λ; the digitised symbols agree
with the tabulated experiments with median difference 0.001 and worst 0.014 (41 of 44 within 0.005). So every difference
in the table above is much larger than the reference uncertainty: the differences come from the model, not the data.

## 7. What matches and what does not

Matches:
- Both depths, all four quantities, with the plain 8-cycle burst and the probe filter: within 0.046 of the paper's FEM at
  every machined angle, and the shape over ℓ/λ = 0–4 follows the digitised curves (minima of R11 near ℓ/λ ≈ 0.45 at 25%
  and ≈ 0.3 at 75%, the rise of R11 to ≈ 1 at 75% when SH1 is cut off in the 2 mm section, the decay of TT11 at 75%).
- Experiments: within 0.087 except R11 at 75%, where the paper's own FEM is 0.22 above its experiment at ℓ/λ = 3.4 and the
  solver agrees with the paper's FEM, not the experiment.

Does not match, or depends on an unstated input:
- **Single frequency alone fails.** At 367 kHz without the burst and gating, TT11 (25%) is off by up to 0.198 and TT10 and
  R10 by up to 0.13. The plotted quantities are not |r| or |t| at one frequency.
- **TT11 at 25% depends on the burst window.** With a Hann window it is low by up to 0.126 (for example 0.82 against 0.94
  at ℓ/λ = 1.13). With the thinned flat part shortened to 0.08 mm the same Hann model gives 0.94, so the loss is dispersion
  of SH1 over about 103 mm of the 6 mm section, where SH1 is close to its 259 kHz cut-off. The paper says only "8 cycle
  tone burst". The plain burst is the literal reading and matches; this is a modelling assumption, not a fitted parameter,
  but the agreement for this one quantity rests on it.
- **R10 and TT10 at 75% sit below the paper's FEM at every machined angle**, by 0.010–0.033 with the Hann burst and by
  0.016–0.046 with the plain burst. The sign never changes, so this is a systematic offset. These are the
  mode-converted (SH0) signals, so the most likely cause is how the probe filter is applied (it reduces SH0 relative to
  SH1 by about 0.59 at 367 kHz). The paper says the simulated fields are convolved with the probe profile (p. 17) but not
  exactly how, so this offset is left open.
- The paper's gate times are not given; the path model is an approximation of them.

## 8. Open questions

1. Burst window and probe-filter implementation in the paper's FE post-processing. The authors could be asked; otherwise
   both windows should be shown whenever this benchmark is cited.
2. The SH2 cut-off (389 kHz) lies inside the burst band; the path model carries no SH2. Its effect is not assessed.
3. Kubrusly and Dixon (2021): I could not read it. It is not on WRAP (checked the WRAP list of the second author's
   outputs; the 2021 WRAP item found, eprint 146910, is a different paper, doi:10.1016/j.ultras.2020.106334), the
   publisher's page is subscription only, and no other open copy was found. I therefore do not describe its content or
   name a figure from it.
4. Whether to cite this as validation in paper 1 or paper 2. The wording that the data support: published aluminium FEM
   values and measurements reproduce for the elastic SH scattering part of the solver, together with a model of the
   tone-burst measurement. It says nothing about the piezoelectric or piezomagnetic coupling, the inclined poling, the
   substrate or the PML.

## 9. Files and commits

New files (nothing existing was modified apart from the README status table and the decision log):

- `code/thermo_inclined/paper2/shplate.py`: free-plate scalar-SH option, trapezoid and single-edge geometry.
- `code/thermo_inclined/paper2/check_free_plate.py` and `out/check_free_plate.txt`: checks (a), (a2), (b), (c).
- `code/thermo_inclined/paper2/kubrusly_benchmark.py` and `out/kubrusly_benchmark.csv`, `out/kubrusly_benchmark.log`.
- `code/thermo_inclined/paper2/compare_kubrusly.py`, `out/compare_table.csv`, `out/compare_summary.md`.
- `paper/verification/kubrusly2019/definitions.md`: definitions with page references.
- `paper/verification/kubrusly2019/dib2018_tables_9_10_15_16.csv`: authors' tabulated values (transcribed).
- `paper/verification/kubrusly2019/fig12_fig13_curves_digitised.csv`, `fig12_fig13_symbols_digitised.csv`: digitised from the published figure, not the authors' data.
- `paper/verification/kubrusly2019/figs/fig12_comparison.png`, `fig13_comparison.png`.
- `paper/verification/kubrusly2019/digitisation_scripts/`: digitisation scripts (provenance; figure images not included).
- `docs/21_paper2_validation_report.md`: this report.

Commits on `paper2-validation` (pushed, not merged):

- `39a9947637c9f317d8b25fc5b041d9dbc127a08c`: solver extension, checks, benchmark, data, plots, this report, README row, decision log line.
- The next commit: adds this commit list.
