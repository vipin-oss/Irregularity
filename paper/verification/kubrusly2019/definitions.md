# Kubrusly et al. (2019): facts and definitions used for the benchmark

Source: A. C. Kubrusly, M. A. Freitas, J. P. von der Weid, S. Dixon, "Interaction of SH guided waves with wall thinning",
NDT & E International 101 (2019) 94–103, doi:10.1016/j.ndteint.2018.10.007 (DOI, title and authors checked on the
WRAP record, eprint 110381). Read in full from the author's accepted manuscript on WRAP. The PDF is not in this
repository. Page and line numbers below are those of the accepted manuscript (manuscript page = PDF page − 1).

Companion data: A. C. Kubrusly, M. A. Freitas, J. P. von der Weid, S. Dixon, "Dataset on reflection and transmission
coefficients of ultrasonic shear horizontal guided waves in plates with wall thinning", Data in Brief 21 (2018)
2179–2191, doi:10.1016/j.dib.2018.11.053 (checked on the official PMC record PMC6265498; open access, CC BY 4.0).
Its Tables 9, 10, 15 and 16 give R11, R10, TT10 and TT11 for SH1 incidence, numerical (FEM) and experimental, at the
machined taper angles. The 25% and 75% rows are copied in `dib2018_tables_9_10_15_16.csv`.

| Item | What the paper says | Where |
| --- | --- | --- |
| Plate | Aluminium, h = 8 mm, density 2698 kg/m³, shear speed c_T = 3111 m/s. Summary received: confirmed. Experimental plate 8 × 800 × 250 mm. | p. 6, ll. 134–137; p. 16, ll. 327–328 |
| One-sided or symmetric thinning | One-sided. Fig. 2 shows the thinning on one surface only; the text does not say it in words. The R10 and T10 conversions are consistent with this (a symmetric thinning cannot convert SH1 to SH0). | Fig. 2, p. 7 |
| Geometry | Thinned region 150 mm long including both tapers, starting at x = 182 mm in the FE model; depth d (given as % of h); linear tapers at edge angle α; taper length ℓ = d cot α (their Eq. 3). | p. 7, l. 148 and Fig. 2 |
| SH1 cut-off in the thin section | 4.2 mm remaining thickness, i.e. 48% depth, at 367 kHz. So at 25% depth SH1 propagates in the thin section, at 75% it does not. | p. 13, ll. 288–290 |
| Excitation | Surface force f = sin(2πx/λ) for −Nλ/2 ≤ x ≤ Nλ/2 with N = 3, λ = 10 mm (their Eq. 4); "an 8 cycle tone burst with a centre frequency of either 311 kHz or 367 kHz". No time window (Hann or other) is stated. | p. 7, ll. 155–165 |
| Gating | "The adopted defect total length is long enough so that the reflection from both ends do not mix in the time domain signal, so that there is no interference phenomenon on the coefficients." | p. 7, ll. 149–152 |
| Probe filter on simulated fields | The simulated displacement is convolved with the same 10 mm, 3-cycle spatial profile on reception, to mimic the EMAT. | p. 17, ll. 354–370 |
| Mode separation | SH0 = symmetric part of the surface displacements (top and bottom), SH1 = antisymmetric part. Below the SH1 cut-off in the thin section the whole antisymmetric signal is used. | p. 10–11, ll. 224–236 |
| Amplitude A | Maximum peak-to-peak amplitude of the time-gated received signal of each mode. Confirmed. | p. 10, ll. 224–227 |
| R_ij | R_ij = A_j^(1)− / A_i^(1)+ (reflected mode j at position 1 over incident mode i at position 1). | Eq. 5a, p. 9, ll. 188–200 |
| T_ij | T_ij = (A_j^(2)+ / A_i^(1)+) · √((h − d)/h), position 2 inside the thinned region. The factor compensates the energy increase in the thinner section. Confirmed. (The text refers to "Eq. (3b)"; from context this is Eq. 5b.) | Eq. 5b, p. 9; p. 10, ll. 229–231 |
| TT_ij | TT_ij = A_j^(3)+ / A_i^(1)+, position 3 after the thinning. Called a "figure of merit", not a true transmission coefficient. Confirmed. | Eq. 5c, p. 9; p. 10, ll. 218–223 |
| Fig. 12 | SH1 incident, 25% depth: (a) R11, R10; (b) TT11, TT10; versus ℓ/λ; lines = FEM, symbols = experiment. | Caption p. 22, ll. 431–433; discussion p. 21, ll. 419–429 |
| Fig. 13 | Same for 75% depth. | Caption p. 22, ll. 433–435 |
| Experiments | Machined taper angles 90°, 55°, 45°, 10° (25%) and 90°, 55°, 45°, 35°, 30°, 25°, 10° (75%). | p. 16, ll. 328–333; Data in Brief Tables 9–16 |

## Positions used for the reconstruction

Fig. 2 (p. 7) marks position (1) 69 mm before the start of the first taper and position (3) 73 mm after the end of the
second taper; position (2) is in the thinned region. These distances are used as given. They enter as propagation phases
and, for the tone burst, as dispersion over a fixed path.

## Frequency choice and what it approximates

- **Single frequency:** 367 kHz, the centre of the SH1 burst. This is where SH1 has λ ≈ 10 mm in the 8 mm plate, matching
  the probe. It ignores the burst bandwidth (8 cycles: about ±46 kHz to the first spectral zero), the gating and the
  probe's wavenumber filter.
- **Tone-burst synthesis (added):** 8-cycle burst at 367 kHz, plain (rectangular) and Hann-windowed,
  61 frequencies from 250 to 490 kHz at 4 kHz spacing, peak-to-peak of the synthesised surface signal of each path.
  The 389 kHz SH2 cut-off (8 mm) lies inside this band; SH2 is not excited by this path model, so its effect near cut-off
  is not represented. The paper does not state a window (p. 7, l. 164 says only "8 cycle tone burst"). Both a plain
  (rectangular) 8-cycle burst, the literal reading, and a Hann-windowed one are computed and both are reported.

## Gating, as modelled

The paper's time gate keeps one arrival per mode. Without the authors' gate times, the gate is modelled by paths:
R_1j is the echo from the first edge only, and TT_1j is the first pass through both edges summed coherently over the
propagating modes of the thinned section. Internal reverberations arrive at least about 32 µs later, longer than the
22 µs burst, so they are taken as gated out. Exactly where the authors placed their gates is not known.

## Normalisation (unit-flux amplitudes versus the paper's quantities)

The solver returns modal amplitudes normalised to unit power flux. The paper uses peak-to-peak surface displacement.
For j = i these coincide; for j ≠ i the two differ by √(k_i c_i / (k_j c_j)) with c_0 = 1, c_n = ½ (SH mode shapes
cos(nπ x2/h)). The comparison therefore uses ratios of surface u_3 on the plate surface x2 = 0, which do not depend on the eigenvector phase or normalisation. |t|² is not the plotted quantity.

Surface: in the solver the thinning is on the top surface x2 = 0 and u_3 is read there at the reading positions, which
are on the full-thickness plate, so the surface choice matters only through the sign of the antisymmetric mode, which a
peak-to-peak amplitude ignores. In the paper, SH0 and SH1 are separated by symmetric/antisymmetric parts; for the free
plate the surface value of each mode is the same up to sign on both faces, so the two approaches agree.
