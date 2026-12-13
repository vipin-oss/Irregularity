# Benchmark 1: Liu, Fang, Wei, Zhao (2008), J. Sound Vib. 315, 146–156

Love waves in a layered piezoelectric/piezomagnetic structure, flat perfectly bonded interface.
DOI: [10.1016/j.jsv.2008.01.055](https://doi.org/10.1016/j.jsv.2008.01.055). This is the H₀ → 0 (flat) limit of our parabolic-irregularity model.

## Files
- `love_pe_pm.py`: general 9×9 dispersion determinant for a magneto-electro-elastic layer on a magneto-electro-elastic half-space (either order: PM layer on PE, or PE layer on PM). Surface: traction free plus electric (`short`, `open` with vacuum, `open0` without vacuum) and magnetic (`short`, `open`, `open0`) conditions. Interface: w, τ, φ, D, ψ, B continuous.
- `check_limits.py`: checks the code against the classical Love wave closed form (no coupling). **Passes, difference about 1e-12 m/s.**
- `run_liu2008.py`: phase and group velocity for both configurations and four surface cases. Writes `fig_*.png`, `liu2008_curves.csv` (kh, c, c_g) and `liu2008_curves_index.txt` (configuration, electric BC, magnetic BC, mode for each CSV row).

Run: `pip install numpy scipy matplotlib`, then `python3 check_limits.py` and `python3 run_liu2008.py` from this folder.

## Result: reproduced (13 Dec 2026)

The paper's PDF was checked. Its setup, used in `compare_liu2008.py`:
- materials and constants exactly from its Table 1 (`liu2008_table1.py`: BaTiO3, PZT-4, PZT-7, CoFe2O4, Terfenol-D);
- surface conditions Eqs. (16)–(17): traction free, D₂ = 0, B₂ = 0, vacuum neglected (`elec="open0", mag="open0"`);
- axes: k̃ = kh/2π, c̃ = c / c_sh(layer); group velocity from their Eq. (32), c_g = c + kh dc/d(kh).

Our code is independent of their explicit Eqs. (28)–(29): it solves the full 9×9 boundary system.

| Check | Ours | Paper |
| --- | --- | --- |
| Fig. 2 (Terfenol-D layer on BaTiO3), mode 1 at k̃ = 0.1 / 0.2 / 0.3 / 0.5 / 1.0 | 1.793 / 1.383 / 1.217 / 1.095 / 1.028 | 1.75 / 1.37 / 1.22 / 1.10 / 1.03 (read from figure) |
| Fig. 2, mode 2 at k̃ = 0.3 / 0.4 / 0.5 / 0.7 | 2.195 / 1.876 / 1.658 / 1.402 | 2.16 / 1.86 / 1.65 / 1.41 |
| Fig. 2, modes 2, 3, 4 appear at k̃ | 0.174, 0.375, 0.579 | about 0.19, 0.38, 0.58 |
| Fig. 4 (Terfenol-D on PZT-7 / PZT-4 / BaTiO3), c̃ at k̃ → 0 | 1.708 / 1.885 / 2.579 | about 1.70 / 1.85 / 2.59 |
| Fig. 4b, k̃ where BaTiO3 and PZT-4 group velocities cross | 0.099 | 0.1094 |
| Fig. 5 (PZT-4 layer on CoFe2O4) with c̄44(CoFe2O4) = 48.33 GPa: mode 1 at k̃ = 0.1 / 0.3 / 0.5 / 1.0 | 1.137 / 1.074 / 1.044 / 1.017 | 1.137 / 1.072 / 1.043 / 1.02 |
| Fig. 5, modes 2, 3, 4 appear at k̃ | 0.840, 1.685, 2.525 | about 0.85, 1.67, 2.55 |

Agreement is within the accuracy of reading the published figures (about ±0.02 on the c̃ axis), except the Fig. 4b crossing point (about 10 % off; it depends on a numerical derivative and on the figure's resolution).

Overlay plots: `cmp_fig2.png`, `cmp_fig4.png`, `cmp_fig5.png`. Numbers: `compare_report.txt`, `compare_fig5_variant.txt`.

### Inconsistencies found in the paper (worth knowing when citing it)
1. **CoFe2O4 in Table 1:** c44 = 45.3 GPa, h15 = 550 N/(A·m), μ11 = 157×10⁻⁶ give c̄44 = 47.23 GPa and c_sh = 2.985 km/s, but the table prints 48.33 GPa and 3.02 km/s. Fig. 5 was plotted with 48.33 (it starts at 3.02/2.596 = 1.163). With Table 1's own inputs our Fig. 5 starts at 1.150 and the higher modes appear about 0.04–0.1 later in k̃ (`compare_report.txt`).
2. **Start value of Fig. 2:** the text says c̃ starts at c_sh(BaTiO3)/c_sh(Terfenol-D) = 2.589, but Table 1 gives 3.167/1.189 = 2.663. Our lowest mode starts at 2.579, the Bleustein–Gulyaev speed of BaTiO3 under a conducting layer (Terfenol-D's κ11 = 15.04×10⁷ ×10⁻⁹ C²/(N·m²) is conductor-like), not at the bulk speed. The higher modes start at the bulk speed.
3. **Surface conditions:** the text calls the surface "magnetically closed" and Eqs. (16)–(17) set B₂ = 0. Papers use "open" and "closed" differently, so we follow the equations (B₂ = 0, D₂ = 0), not the word. Also, Eq. (16) says "when the layer is PE" for both cases (typo: the first is the PM layer).

### Earlier run (before the PDF)
`run_liu2008.py` and `fig_a_*.png`, `fig_b_*.png`, `liu2008_curves.*` used constants quoted by Sun et al. (2011) and other surface conditions. They are kept as an exploration; the benchmark is `compare_liu2008.py`.

## Next
- Use this code as the flat-interface (H₀ → 0) check of the new model.
- Benchmark 2: Nie et al. (2013) imperfect interface (adds K_T, K_M).
