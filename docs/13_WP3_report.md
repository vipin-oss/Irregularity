# WP3 report: PZT4C dispersion, mode tracking, multimode scattering by the parabolic dip, thermal trends

Branch `wp1-solver-validation` (not merged into main). Code: `code/thermo_inclined/wp3/`; outputs in
`code/thermo_inclined/wp3/out/`. Every number below is copied from those outputs. Historical results
(`wp1/out`, `wp2/out`) are untouched; the historical PZT-4 data set is unchanged. No manuscript text was written.

**Data set of every WP3 number: layer = PZT4_CLEVITE, substrate = CoFe2O4** (first line of every output file and
the title of every figure says so). The historical mixed set is called PZT4_HIST and is used only where a line says so.

## 0. Results in short

1. `PZT4_CLEVITE` added to `materials.py` as a separate dict; the historical `PZT4` dict is byte-for-byte unchanged.
2. γ-continuation of Liu's Love mode (0° → 45°, MAC tracking, no SH-fraction rule): at k̃ = 0.75 it ends on sorted
   root 1 (c/cL 0.953464, SH 0.747); at k̃ = 1.0 it ends on sorted root 2 (c/cL 0.969214, SH 0.651, but interface SH
   only 0.048). The γ = 0 roots equal Liu's closed form to 1.7e-16.
3. Avoided crossings at 45° with PZT4C: branches 1–2 at k̃ = 0.9266 (gap 0.04291 cL), branches 3–4 at k̃ = 1.1334
   (gap 0.01980 cL). Mode character exchanges only partly across the 1–2 window (same-branch MAC 0.77) and about
   half across the 3–4 window (0.45–0.48).
4. New 2D multimode scattering solver for the dip (spectral elements + exact modal radiation conditions + PML).
   Verified by: flat-guide floor 3e-10–1e-4, closed-guide energy balance ≤ 1.1e-12, reciprocity ≤ 1.1e-12,
   Schur cascade = direct solve to 2e-11, p/h refinement ≤ 3e-5 in power, PML/substrate insensitivity ≤ 5e-5 in
   power for all modes not close to cut-off.
5. **Single-mode WKB is not valid near the avoided crossings.** When the dip moves the local operating point
   (k times local thickness) through a crossing, up to 92 % of the incident power leaves the incident mode, almost
   all of it into the partner branch, and the transmitted phase differs from WKB by up to 1.7 rad. Away from crossings (k̃ = 0.5) WKB holds to 0.007 rad and ≥ 97.7 % transmission.
   Reflection is negligible (≤ 7.4e-6) in all cases.
6. A bug was found by the PML study and fixed (section 4.6): a guided mode just below cut-off was given the wrong
   propagation direction. All scattering runs were repeated after the fix; the first runs are kept in `out/before_fix/`.
7. Thermal damping through the 1–2 crossing, as dimensionless trends with **assumed** thermal constants:
   δ_Fourier is of order 1e-8–1e-7 (ppm level). The branches exchange their thermal damping along with their
   character. Non-Fourier/Fourier ratios lie in 0.23–1.10, and for MGT with τK*/K = 0.9 even the sign of the
   correction (ratio above or below 1) depends on the assumed constant set. No damping magnitude is claimed.

## 1. The nine conditions and where each is handled

| # | Condition | Done in | Status |
|---|---|---|---|
| 1 | separate PZT4_CLEVITE, HIST unchanged | `materials.py`, `wp3/common3.py` | done |
| 2 | PZT4C in all new WP3 calculations | all `wp3/*.py` (`DS = "PZT4_CLEVITE"`) | done |
| 3 | γ-continuation of Liu's mode at k̃ 0.75 and 1.0, not by SH fraction | `gamma_crossings.py` A1 (§2) | done |
| 4 | avoided crossings near 0.925 and 1.135: separation and character | `gamma_crossings.py` A2 (§3) | done |
| 5 | HIST vs PZT4C labelled in every output and figure | `header()` line, figure titles | done |
| 6 | thermal inputs as documented assumptions | §6, `thermal_trends.py` docstring, `materials.py` comment | done |
| 7 | thermal results as dimensionless trends | §6 (δ and ratios only) | done |
| 8 | scattering validated by BC residuals, energy flux, reciprocity, convergence | §4 | done, with limitations in §7 |
| 9 | reassess the dip near crossings by multimode scattering, not single-mode WKB | §5 | done for 5 frequencies |

## 2. A1: γ-continuation of Liu's Love mode (`out/gamma_crossings.txt`, `wp3/fig_A_profiles.png`)

Heat off, h = 1 µm, ΔT = 0. Start: Liu's closed-form root at γ = 0; continuation in γ with the MAC overlap and
Hungarian assignment of WP1 (adaptive step, stop on an unresolved link). The SH fraction is printed only as a
description; it is not used to pick the root.

| k̃ | Liu c/cL (γ = 0) | PZT4C rel. diff | steps / halvings | min MAC / max runner-up | sorted root at 45° | c/cL at 45° | SH | interface SH |
|---|---|---|---|---|---|---|---|---|
| 0.75 | 1.0254578835 | 0 | 18 / 0 | 0.9979 / 0.0014 | 1 | 0.9534642097 | 0.747 | 0.970 |
| 1.0 | 1.0169827868 | 1.7e-16 | 18 / 0 | 0.9957 / 0.0018 | 2 | 0.9692135861 | 0.651 | 0.048 |

At k̃ = 1.0 the followed mode is SH-dominated in the layer as a whole (0.651) but almost purely in-plane at the
interface (0.048). Its SH fraction falls monotonically 1.000 → 0.923 (15°) → 0.755 (30°) → 0.651 (45°).

## 3. A2: avoided crossings at γ = 45° (`out/gamma_crossings.txt`, `out/crossings_tracks.csv`, `wp3/fig_A_crossings.png`)

| window | points | min MAC / max runner-up | min separation (grid) | parabolic estimate | cross-MAC (ends) | same-branch MAC |
|---|---|---|---|---|---|---|
| branches 1–2, k̃ 0.85–1.0 | 61 | 0.9732 / 0.0001 | 0.042910 cL at 0.92750 | 0.042909 cL at 0.92658 | 0.223 / 0.218 | 0.768 / 0.767 |
| branches 3–4, k̃ 1.05–1.22 | 69 | 0.9998 / 0.0002 | 0.019804 cL at 1.13250 | 0.019803 cL at 1.13338 | 0.504 / 0.485 | 0.478 / 0.450 |

Character at the closest approach: 1–2 at k̃ 0.9275: lower c/cL 0.935043 (SH 0.606), upper 0.977953 (SH 0.577).
3–4 at k̃ 1.1325: lower 1.067052 (SH 0.569), upper 1.086856 (SH 0.296). With HIST the 1–2 crossing was at
k̃ 1.020 (gap 0.04522, docs/12); the crossing has moved and is not the one seen in WP1/WP2.

Both are broad and weak interactions. The separation at the window ends is 0.04970 / 0.04768 cL (1–2, at k̃ 0.85 /
1.0) and 0.02654 / 0.02652 cL (3–4, at k̃ 1.05 / 1.22), against the minima 0.04291 and 0.01980. The 1–2 exchange is
partial over this window: the branches keep 77 % self-overlap end to end. The word "crossing" here means the minimum
of the branch separation, not a full swap of modes.

## 4. Multimode scattering solver and its verification

### 4.1 Model
- Same physics as the dispersion solver, heat off, γ = 45°: piezo/piezomagnetic layer (PZT4C) on CoFe2O4,
  free and electrically/magnetically open surface (J2 = 0, D2 = 0, B2 = 0), perfect interface.
- Geometry of AMM 2026: flat surface at x2 = −h, interface at x2 = H0(1 − 4x1²/s²) for |x1| ≤ s/2, flat elsewhere.
  Lengths in units of h. The interface has slope jumps (kinks) at x1 = ±s/2.
- Unknowns per node: u1, u2, u3, φ, ψ (5 fields). Weak form with the symmetric generalized coefficients
  Q^{pq}_{ab}; flux J = (σ_{·a}, D_a, B_a).

### 4.2 Discretization
- Dip region and a margin on each side: 2D Gauss–Lobatto–Legendre spectral elements (p = 6), mapped to follow
  the curved interface. Base mesh: 2 elements per unit length, 2 layer elements, 6 substrate elements to depth 3h,
  4 PML elements over 2h (stretching γ(z) = 1 + iβ z², β = 3), bottom clamped and grounded.
- Both ends: exact semi-discrete radiation condition. All 2N modes of the flat cross-section (SAFE eigenproblem on
  the same 1D mesh) give the Dirichlet-to-Neumann maps DL = Fb Wb⁻¹, DR = Ff Wf⁻¹. Because the same 1D mesh is used,
  a flat guide is reproduced to round-off apart from the interior discretization.
- Long dips (s/λ ≥ 20): Schur-complement cascade over sub-domains; flat sub-domains are reused.

### 4.3 Quantities
- Power of mode n: P = (Ω/2) Im(W^H F). Power fractions |T_mn|² P_n / P_m, same for R.
- "radiated" = 1 − Σ(trapped T) − Σ(trapped R): power that goes into the substrate continuum (absorbed in the PML).
- Phase reported as arg(T_mm / e^{i k_m L}), i.e. the extra phase relative to the flat guide over the same length.
- Single-mode WKB: phase s ∫₀¹ (k_loc(t) − k_0) dt with k_loc the local flat-guide wavenumber at layer thickness
  1 + H0(1 − t²), followed along the same branch by MAC in steps of 0.01 in d (stops if ambiguous); WKB means |T_mm|² = 1.

### 4.4 Verification evidence

| check | what | result |
|---|---|---|
| SAFE vs partial-wave root | Ω for b1 at k̃ 1.0 | SAFE k̃ 1.0000002 (p 6 and p 8 agree to 1e-7) |
| flat-guide floor | H0 = 0, same mesh, all trapped modes in | spurious amplitude 3.2e-10 (k̃ 0.5), 2.7e-7 (0.75), 1.6e-6 (0.9275), 5.1e-6 (1.0), 1.0e-4 (1.1325); phase error ≤ 2.5e-4 rad |
| energy, conservative limit | PML replaced by ordinary substrate (closed guide), all propagating modes, 3 frequencies × H0 0.1, 0.3 | max |Σ outgoing power − 1| = 1.1e-12 (23–32 propagating modes) |
| reciprocity | R(a,b) between mirror-paired modes, every production run | 5e-14 – 4.9e-13 (open), ≤ 1.1e-12 (closed) |
| Schur cascade vs direct | same dip | 2.1e-11 |
| BC residuals away from the kinks, p = 6 | interface jump of J and surface J, relative to max |J| on the interface | interface 2.8e-5 – 8.2e-3, surface 6.3e-5 – 8.3e-3 (larger at higher Ω); p = 8: 4.7e-5 / 7.9e-5 (x12) |
| BC residual at the kinks | same, within one element of x1 = ±s/2 | 1.0e-2 – 1.5e-1, does **not** decrease with p or h (field singularity at a slope jump) |
| p/h refinement of S | x12, liu10, x34; p 8, 3 el/unit | power fractions change ≤ 2.9e-5, phases ≤ 6.6e-4 rad (`scatter_convergence.txt`, `conv_extra_*.txt`) |
| truncation (PML β 0.75–12, nP 4–16, Lp 2–4, Ls 3–6) | x12 and x34, H0 0.3, s/λ 5 | modes not near cut-off: power fractions identical to 5 decimals, phases to 5 decimals; near-cut-off mode b3 of x12: 0.00247–0.00253 (`pml_study_*.txt`) |
| margin 2 instead of 1 | x12 | ≤ 1.4e-4 in power (largest over all incident modes) |

Discretization by itself is therefore not limiting the S-matrix entries to the digits quoted in §5.

### 4.5 Kink singularity
The parabola meets the flat interface with a slope jump. The exact fields are singular there, so a pointwise
residual near ±s/2 cannot converge. The S-matrix (an integral quantity) does converge (4.4). This is a property of
the AMM geometry, not of the solver; a C¹ edge would remove it but changes the problem.

### 4.6 Bug found and fixed during WP3
The PML study first showed two plateaus at x12 (radiated 0.0194 for β ≤ 3, 0.0135 for β ≥ 6). Cause: at this
frequency there is a fourth guided mode just below cut-off (k̃ 0.7649, c/cL 1.1337 vs c_lim 1.1496). Its decay
into the substrate is slow, so the truncation gives it a tiny Im k (±1e-5 relative) whose **sign depends on β**.
The old rule "outgoing if Im k > 0" for any mode with |Im k| > 1e-7 |Re k| then flipped this mode to "incoming"
for β ≥ 6; for β ≤ 3 it was outgoing but not counted as guided, so its power was booked as "radiated".
The same happened at liu10 (mode k̃ 0.8697, c/cL 1.1144).

Fix (`fe2d.Modes`): a weakly attenuated mode (|Im k| < 1e-3 |Re k|) is outgoing when its x1 power is positive;
a mode counts as guided when |Im k| < 1e-4 |Re k| and less than 5 % of |W|² lies in the PML.

Effect, rerun vs `out/before_fix/`:
- iso05, liu075, x34: identical (no such mode).
- x12: the b0, b1, b2 power fractions and phases are identical; 0.0005–0.0025 of the power formerly called
  "radiated" is now the transmitted power into the near-cut-off mode b3.
- liu10: entries for b0–b2 moved by ≤ 1.3e-3 (e.g. H0 0.3, s/λ 5: T_b2b2 0.67617 → 0.67511), radiated by ≤ 7.5e-4.
- After the fix, all β/Lp/nP/Ls variants agree (4.4).

The near-cut-off mode itself depends on truncation at the 1e-2 level (its k moves by 4e-5 between variants and
its own radiated fraction by up to 0.011). Rows with a near-cut-off mode **as the incident mode** are therefore not
used for any conclusion.

## 5. Scattering near the avoided crossings vs single-mode WKB (condition 9)

Five frequencies, each fixed by one point of a PZT4C branch at 45°: k̃ 0.5 on b1 (far from crossings, `iso05`),
Liu's mode at k̃ 0.75 (b1, `liu075`) and k̃ 1.0 (b2, `liu10`), and the two closest approaches, k̃ 0.9275 on b1
(`x12`) and k̃ 1.1325 on b3 (`x34`). Dip depth H0 = 0.1h and 0.3h; width s/λ = 5, 20, and 100 for two cases.
All trapped modes are sent in; the table gives the incident mode of the WKB comparison. Full tables: `out/scatter_*.txt`.

| case (incident) | H0 | s/λ | T into same mode | main conversion | radiated | Δphase full − WKB (rad) |
|---|---|---|---|---|---|---|
| iso05 (b1) | 0.1 | 5 / 20 | 0.99857 / 0.99997 | none (≤ 1e-5) | 0.00142 / 0.00003 | +0.0008 / +0.0002 |
| iso05 (b1) | 0.3 | 5 / 20 | 0.97677 / 0.99955 | none (≤ 4e-5) | 0.02319 / 0.00044 | +0.0072 / +0.0025 |
| liu075 (b1) | 0.1 | 5 / 20 / 100 | 0.95790 / 0.99988 / 0.99994 | to b2: 0.03984 / 0.00007 / 0.00006 | 0.00222 / 0.00004 / 0.00000 | −0.012 / +0.012 / +0.002 |
| liu075 (b1) | 0.3 | 5 / 20 / 100 | 0.64334 / 0.70200 / 0.99913 | to b2: 0.34215 / 0.29718 / 0.00084 | 0.01331 / 0.00079 / 0.00002 | −0.372 / +0.611 / +0.072 |
| x12 (b1) | 0.1 | 5 / 20 / 100 | 0.84724 / 0.95528 / 0.99471 | to b2: 0.15027 / 0.04464 / 0.00529 | 0.00060 / 0.00003 / 0.00000 | −0.090 / +0.123 / +0.019 |
| x12 (b1) | 0.3 | 5 / 20 / 100 | 0.25249 / 0.40157 / 0.99255 | to b2: 0.72019 / 0.59672 / 0.00741 | 0.01692 / 0.00044 / 0.00003 | −0.360 / +0.181 / +0.106 |
| liu10 (b2) | 0.1 | 5 / 20 | 0.92593 / 0.97345 | to b1: 0.07185 / 0.02651 | 0.00210 / 0.00003 | +0.018 / −0.007 |
| liu10 (b2) | 0.3 | 5 / 20 | 0.67511 / 0.99751 | to b1: 0.28971 / 0.00147 | 0.03103 / 0.00082 | −0.031 / −0.025 |
| x34 (b3) | 0.1 | 5 / 20 | 0.80788 / 0.31461 | to b4: 0.14688 / 0.68312 | 0.03225 / 0.00187 | −0.198 / +0.327 |
| x34 (b3) | 0.3 | 5 / 20 | 0.07783 / 0.08198 | b4 0.597, b1 0.114, b2 0.045 / b2 0.620, b4 0.293 | 0.16627 / 0.00467 | −0.699 / −1.746 |

Δphase is wrapped to (−π, π]. Reflected power into any trapped mode is ≤ 7.4e-6 in every row (all incident modes except the near-cut-off ones of 4.6).

What this shows (only for the computed points):
1. **Away from crossings WKB is adequate.** At k̃ 0.5 the full solution keeps ≥ 97.7 % of the power in the
   incident mode and the phase agrees with WKB to ≤ 0.007 rad; the loss is radiation into the substrate, which
   falls from 2.3 % to 0.04 % when the dip is made four times wider.
2. **Near a crossing the dip converts the incident mode into its partner branch.** Conversion reaches 72 % (x12,
   H0 0.3, s/λ 5) and 68 % (x34, H0 0.1, s/λ 20). WKB, which predicts |T|² = 1, is then wrong in magnitude and
   its phase is off by up to 1.7 rad.
3. **What matters is where the local operating point goes.** The relevant variable is k times the local layer
   thickness, k(h + d)/2π. For Liu's mode at k̃ 0.75 a dip of 0.1h keeps it below 0.83, far from the 1–2 crossing
   (0.927): conversion 4 % → 0.007 %. A dip of 0.3h takes it to about 1.01, through the crossing: 34 % and 30 %
   conversion at s/λ 5 and 20, and only 0.08 % at s/λ 100. So a mode that starts far from a crossing can still be converted if the dip is deep.
4. **Wider dips are more adiabatic, but not monotonically.** x12: conversion 72 % → 60 % → 0.7 % for s/λ 5, 20, 100
   (H0 0.3). x34 at H0 0.1 goes the other way between s/λ 5 and 20 (15 % → 68 %). The wave passes the crossing twice
   (going in and coming out), so the two passages can interfere. A fine scan in s/λ would be needed before calling
   this a Landau–Zener/Stückelberg effect; that scan has not been done.
5. **Reflection is negligible** (≤ 7.4e-6); the dip acts as a forward mode converter plus a weak radiator.
   Radiation is largest at the highest frequency and the deepest, shortest dip (x34, H0 0.3, s/λ 5: 17 %).

Consequence for the AMM 2026 type of analysis: a single-mode local (WKB) treatment of the dip at γ = 45° is reliable
only when k(h + d)/2π stays away from the avoided crossings over the whole dip, or when the dip is wide enough to be
adiabatic. The computed points show s/λ = 100 brings conversion below 1 % at H0 ≤ 0.3 for x12 and liu075; no general criterion has been derived.

Figure `out/fig_B_scatter.png`: power leaving the incident mode and |Δphase| vs s/λ for all five cases.

## 6. Thermal damping through the 1–2 crossing (dimensionless trends, assumed inputs; `out/thermal_trends.txt`)

Inputs that are **assumed, not measured** for these materials (also stated in `materials.py` and the script):

| quantity | set A (materials.py) | set B (docs/12 best estimates) |
|---|---|---|
| PZT4C pyroelectric p3 | 0 | −2.36e-4 C/m²K |
| PZT4C conductivity K | 1.25 W/mK | 1.8 W/mK |
| PZT4C heat capacity C | 420 J/kgK | 420 J/kgK |
| CoFe2O4 C | 640 J/kgK | 600 J/kgK |
| CoFe2O4 K | 3.2 W/mK | 3.2 W/mK |
| relaxation times | set by ωτ0 = 0.1, 1 (LS) and ωτ = 1 (MGT) | same |
| MGT K* | τK*/K = 0, 0.5, 0.9 (admissible ≤ 1) | same |

δ = −Im c / Re c on branches b1, b2 at seven k̃ in 0.85–1.0; each heat-on root starts from the tracked heat-off root
and is accepted only with MAC ≥ 0.99 (all 336 roots accepted).

- **Size:** δ_Fourier is 2.3e-8 – 6.3e-7 over h = 1 µm and 100 nm. These are ppm-level numbers and depend on the
  assumed constants; they are not claimed as physical damping.
- **Exchange through the crossing:** h = 1 µm, set A: δ_Fourier of b2 falls from 1.05e-7 (k̃ 0.85) to 3.4e-8 (1.0)
  while b1 rises from 6.5e-8 to 8.7e-8. The thermal damping follows the mode character across the crossing.
- **Non-Fourier/Fourier ratios:** LS ωτ0 = 0.1: 1.005–1.035; LS ωτ0 = 1: 0.608–0.975; MGT τK*/K = 0.5: 0.412–1.036;
  MGT τK*/K = 0.9: 0.228–1.101.
- **Sensitivity to the assumed set:** at h = 1 µm on b1, MGT τK*/K = 0.9 gives ratios 0.60–0.69 with set A but
  0.97–1.10 with set B. So not even the direction of the MGT correction is fixed by the present data.
- Consistency check: LS with ωτ0 = 1 equals MGT with K* = 0 and ωτ = 1 to all printed digits (as it must, since MGT
  with K* = 0 is the time derivative of the LS law at a single frequency).

Figure `out/fig_C_thermal.png`.

## 7. Unresolved issues (for the independent review)

1. **Kink singularity** at x1 = ±s/2: pointwise interface residual stays at 1e-2 – 1.5e-1 near the kinks. S converges.
2. **Heat is not in the 2D scattering solver.** Thermal effects are shown only through dispersion damping. Given the
   ppm level this should not change the S-matrix, but it has not been demonstrated.
3. **Near-cut-off guided modes** (x12, liu10) are sensitive to truncation at the 1e-2 level; their own rows are not used.
4. **No independent second code** (e.g. COMSOL or FEniCS) has been compared. All checks are internal: conservation,
   reciprocity, flat-guide floor, refinement, truncation, SAFE vs partial-wave roots.
5. s/λ = 100 was run only for liu075 and x12; the other cases stop at s/λ 20. No fine scan in s/λ (see §5 item 4).
6. The WKB baseline is phase-only with |T| = 1; an amplitude (energy-flux) WKB factor was not added, because for
   a lossless guide it equals 1 for the transmitted mode.
7. ΔT = 0 throughout; uniform-temperature effects (route A) not included.
8. Thermal constants and MGT K* are assumptions (§6); thermal magnitudes are not validated.
9. HIST is not run through the 2D solver; it is kept only for reproducing WP1/WP2.

## 8. Files and how to reproduce

```
cd code/thermo_inclined/wp3
python3 gamma_crossings.py            # A1, A2 -> out/gamma_crossings.txt, out/crossings_tracks.csv, fig_A_*.png
python3 run_scatter.py iso05          # also liu075, x12, liu10, x34 -> out/scatter_<case>.txt/.csv
python3 run_scatter.py convergence    # -> out/scatter_convergence.txt
python3 pml_study.py x12              # also x34 -> out/pml_study_<case>.txt
python3 conv_extra.py liu10           # also x34 -> out/conv_extra_<case>.txt
python3 thermal_trends.py             # -> out/thermal_trends.txt/.csv
python3 make_figs.py                  # -> out/fig_B_scatter.png, out/fig_C_thermal.png
```
Run times on one core: 25–40 s per direct dip solve (s/λ 5), 100–170 s per cascade at s/λ 20, about 500 s at s/λ 100.
`out/before_fix/` holds the first scattering runs (before the fix of 4.6) for audit.
The first after-fix run of `pml_study.py x12` was killed (out of memory, four jobs at once) at its last variant; the
study was then run again alone, and `out/pml_study_x12.txt` is that complete run.

## 9. Questions for the reviewer

1. Is the evidence in 4.4 enough, or is a comparison with an independent FEM code required before WP4?
2. Should the dip edge be kept with a slope jump (AMM geometry) or smoothed (C¹), given 4.5?
3. Should the next step add heat to the 2D scattering solver, or first scan s/λ finely around the crossings (§5 item 4)?
