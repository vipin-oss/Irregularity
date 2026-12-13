# Prompt for a second AI: open doubts (13 Dec 2026)

Copy everything inside the block below into another AI. It is self-contained.

```text
You are reviewing a research project on Love-type (SH) waves in a layered piezoelectric/piezomagnetic structure with heat conduction and a parabolic interface irregularity. Target: an SCI Q1 journal. Please read these files in the public repo https://github.com/vipin-oss/Irregularity before answering:

- README.md (overview)
- docs/07_reproduction_benchmark.md (reproduction of Liu et al. 2008, J. Sound Vib., doi 10.1016/j.jsv.2008.01.055)
- docs/08_extended_model_thermal.md, sections 6 to 6.6 (extended model, decisions, results)
- code/thermo_inclined/README.md, solver.py, materials.py, irregular.py
- code/thermo_inclined/scan_irregular.txt, mode_map.txt, scan_dT.txt, compare_laws.txt

Model in short: PZT-4 layer (thickness h) on a CoFe2O4 half-space. Poling axis inclined by angle gamma about the propagation direction x1. Full coupled fields u1, u2, u3, electric potential, magnetic potential and temperature in each medium (12 partial waves in the layer, 6 decaying in the half-space, 18x18 boundary system). Heat conduction laws: Fourier, Lord-Shulman (LS), dual-phase-lag (DPL), Moore-Gibson-Thompson (MGT) in one frequency-domain form. A uniform temperature change dT enters as a thermal initial stress in the layer. The parabolic dip H(x) = h + H0 (1 - 4x^2/s^2) is treated by the slowly varying (local-mode) method. Fields go as exp(i k (x1 - c t)). Liu 2008 is recovered exactly for gamma = 0 (heat on or off), and for H0 = 0.

Please answer each doubt separately. Give journal references with DOIs where you can. If you are not sure, say so; do not invent material constants or references.

1. Mode tracking at gamma = 45 deg. In scan_irregular.txt the effective speed falls from k~ = 0.2 to 0.75 and then rises at k~ = 1.0 (kh/2pi). The mode map shows avoided crossings between SH-like and in-plane-like branches at 30 and 45 deg. Is the k~ = 1.0 point likely on a neighbouring branch? What is a robust way to track a hybrid mode through avoided crossings (e.g. eigenvector overlap, SH-fraction continuity, finer grid)?

2. Reflection and mode conversion at the dip. The local-mode (adiabatic/WKB) method ignores both. Is it acceptable for a Q1 paper if the validity range (s much larger than the wavelength, H0/s small) is stated, or do reviewers expect coupled-mode theory, a boundary-element method or FEM? Which method suits a hybrid quasi-Love mode in a piezo-magneto-thermo-elastic layer, and what are good references?

3. Link to the earlier AMM 2026 paper by the same author (Fourier transform plus first-order perturbation; its dispersion relation, eq. 54, has the form E0(k)[1 - 4 H0 Y(k) / (3 pi (D1 + D2))] = 0, where Y, D1, D2 contain source-depth terms exp(-m d_s)). Is it fair to say that for long dips the leading-order effect in both methods is a thickness change averaged over the dip? How should the two results be compared numerically, and how should the paper describe the difference without overclaiming?

4. Unverified material inputs. Please find reliable measured values with sources:
   - PZT-4: pyroelectric constant p3 (we set 0), thermal conductivity K (we use 1.25 W/m K, generic PZT), specific heat C (420 J/kg K, generic PZT).
   - CoFe2O4: pyromagnetic constant m3 (we set 0; a value of -36.2e-5 appears in some papers without a clear source), specific heat C (640 J/kg K, assumed), and the sign of mu33 (some tables list -590e-6, which looks unphysical; we use 157e-6).
   - Relaxation times for LS (tau0), DPL (tauT, tauq) and the MGT parameter K* for PZT-4 and CoFe2O4. We used tau = 1 ps and K* = 1e11 only as illustrations.

5. Naming. With inclined poling every mode couples SH and in-plane motion. Is "quasi-Love wave" the accepted name, and should we also show SH fraction in the figures?

6. Size of the heat effect. At device scale (h = 1 mm to 1 um) heat conduction changes the speed by at most about 7 ppm, and LS/DPL/MGT differ from Fourier only for h below about 100 nm. Is it honest and still useful to keep heat conduction as a main part of a Q1 paper? At h below 100 nm, would reviewers demand size effects (nonlocal or surface elasticity), and how should we handle that?

7. Thermal boundary conditions. We use a thermally insulated free surface and perfect thermal contact at the interface. Should isothermal or convective (Robin) conditions also be shown?

8. Thermal initial stress. We model a thin layer bonded to a thick stress-free substrate: the layer's in-plane strains follow the substrate's free thermal strain, and only sigma0_11 enters the wave equations. Is this model physically right for Love waves? Is Nie, Liu and Li 2015 (CMC 48(3):133-145) a suitable check, or is there a better paper with numbers to compare?

9. Inconsistencies in Liu 2008 that we found: CoFe2O4 stiffened modulus printed as 48.33 GPa but 47.23 GPa from its own Table 1; Fig. 2 starting value 2.589 vs 2.663 from its constants; text says "magnetically closed" but the equations use B2 = 0 (magnetically open). How should a new paper mention these politely and correctly?

10. Sign convention. With exp(i k (x1 - c t)), we read Im k > 0 as decay along +x1 (and Im c < 0). Please confirm.

11. Novelty. We found no paper that combines inclined poling, LS/DPL/MGT heat conduction, Love-type waves in a PE/PM layered structure and an interface irregularity. Please search (2015 to 2026) and list any close papers with DOIs.

12. Journal fit. Which SCI Q1 journals in applied mathematics or mechanics would suit this work (e.g. Applied Mathematical Modelling, International Journal of Mechanical Sciences, Wave Motion, Journal of Sound and Vibration, European Journal of Mechanics A/Solids)?
```
