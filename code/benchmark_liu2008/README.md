# Benchmark 1: Liu, Fang, Wei, Zhao (2008), J. Sound Vib. 315, 146–156

Love waves in a layered piezoelectric/piezomagnetic structure, flat perfectly bonded interface.
DOI: [10.1016/j.jsv.2008.01.055](https://doi.org/10.1016/j.jsv.2008.01.055). This is the H₀ → 0 (flat) limit of our parabolic-irregularity model.

## Files
- `love_pe_pm.py`: general 9×9 dispersion determinant for a magneto-electro-elastic layer on a magneto-electro-elastic half-space (either order: PM layer on PE, or PE layer on PM). Surface: traction free plus electric (`short`, `open` with vacuum, `open0` without vacuum) and magnetic (`short`, `open`, `open0`) conditions. Interface: w, τ, φ, D, ψ, B continuous.
- `check_limits.py`: checks the code against the classical Love wave closed form (no coupling). **Passes, difference about 1e-12 m/s.**
- `run_liu2008.py`: phase and group velocity for both configurations and four surface cases. Writes `fig_*.png`, `liu2008_curves.csv` (kh, c, c_g) and `liu2008_curves_index.txt` (configuration, electric BC, magnetic BC, mode for each CSV row).

Run: `pip install numpy scipy matplotlib`, then `python3 check_limits.py` and `python3 run_liu2008.py` from this folder.

## Material constants (to be confirmed)
Taken from Sun et al., Ultrasonics 51 (2011) 831–838, which quotes them from Liu et al. (2008). The text copy lost the exponent signs, so standard values were restored:

| | c44 (N/m²) | e15 (C/m²) | h15 (N/(A·m)) | ε11 (C²/(N·m²)) | μ11 (N·s²/C²) | ρ (kg/m³) |
| --- | --- | --- | --- | --- | --- | --- |
| BaTiO3 (PE) | 4.39e10 | 11.4 | 0 | 9.82e-9 | 5.0e-6 | 5700 |
| CoFe2O4 (PM) | 4.53e10 | 0 | 550 | 8.0e-11 | 1.57e-4 | 5300 |

Stiffened bulk shear speeds: BaTiO3 3166.0 m/s, CoFe2O4 2985.1 m/s.

## Results so far (13 Dec 2026, before seeing the PDF)
- **(a) CoFe2O4 layer on BaTiO3 half-space:** phase velocity starts at the half-space bulk speed (3166 m/s) and falls towards the layer bulk speed (2985 m/s) as kh grows. This is the trend Liu et al. state in their abstract. Magnetic surface condition matters (open is about 10 m/s faster at kh = 5); the electric surface condition has no visible effect, consistent with their remark that the PE material's permeability has negligible effect. Second mode appears near kh ≈ 8.6 (short) and 8.9 (open). Sample first-mode values (elec open, mag short): kh = 0.5: 3158.83, 1: 3141.73, 2: 3101.88, 5: 3030.40 m/s.
- **(b) BaTiO3 layer on CoFe2O4 half-space:** with these constants the layer is faster than the half-space, so no ordinary Love wave is trapped; only a weak branch just below 2985 m/s appears for kh < 2.5 with an electrically shorted surface. Liu et al. may have used other materials for this case. **Check against the PDF.**

## Still to do
- Get the Liu 2008 PDF; confirm constants, the exact surface conditions (with or without vacuum) and the figure axes (c/c_bulk vs kh, or vs k with h fixed).
- Overlay our curves on their figures (digitise if needed) and record the agreement here.
