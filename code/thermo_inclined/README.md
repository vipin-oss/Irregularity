# Inclined-poling thermo-MEE extension of Liu et al. (2008): flat-interface solver

Layer (PZT-4) on half-space (CoFe2O4), poling axis rotated by gamma about the propagation direction x1.
Six fields per medium (u1, u2, u3, phi, psi, theta), 12 partial waves in the layer, 6 decaying ones
in the half-space, 18x18 boundary system. Heat conduction: Fourier, LS, DPL or MGT (see `solver.py`).
Surface: traction-free, D2 = 0, B2 = 0 (Liu's conditions), thermally insulated.

Root finding uses an analytic secular function, det(A) / (det(W_layer) det(P^T W_half)), which does not
depend on how the eigenvectors are scaled or phased, and Muller's method.

| File | What it does |
| --- | --- |
| `materials.py` | Full tensors and sources. Anti-plane constants are Liu Table 1, so gamma = 0 is Liu. |
| `solver.py` | Partial waves, boundary vectors, secular function, root finder |
| `check_gamma0.py` / `.txt` | gamma = 0 with heat ON gives Liu's root to about 1e-13, all four heat laws |
| `scan_gamma.py` / `.txt` | mode 1 vs gamma (0 to 45 deg), heat off vs on, h = 1 mm, 1 um, 10 nm |
| `check_prestress.py` / `.txt` | gamma = 0, uniform dT: 18x18 solver vs independent 9x9 Liu-type solver with layer initial stress, agree to 1e-14 |
| `scan_dT.py` / `.txt`, `fig_dT.png` | mode 1 vs k~ for gamma = 0, 30, 45 deg and dT = 0, 100 K (LS, h = 1 um), with the SH fraction at the interface |
| `mode_map.py` / `.txt`, `fig_mode_map.png` | all trapped modes for gamma = 0, 30, 45 deg (heat off), coloured by SH fraction |
| `compare_laws.py` / `.txt` | Fourier, LS, DPL, MGT at gamma = 45 deg, k~ = 1, h = 1 mm to 1 nm |

## Results so far (honest sizes)

- gamma = 0: Liu exactly (relative difference below 1e-12), heat on, any heat law.
- Heat off, gamma > 0: Im c is at round-off (about 1e-12), as energy conservation requires.
- Heat on, gamma > 0: the speed rises by at most about 7 ppm (adiabatic stiffening) and the wave decays
  (Im c / c about -1e-9 at h = 1 mm, -5e-8 at 1 um, -2e-6 at 10 nm).
- LS, DPL and MGT differ from Fourier only when h is about 100 nm or less (frequency about 10 GHz and up),
  with relaxation times of 1 ps. MGT also depends on K*, which is unknown for these ceramics.

- Uniform dT (thin-layer thermal mismatch, substrate stress-free): dT = 100 K gives a layer stress of
  about +91 MPa and raises mode 1 by about 0.06 to 0.09 percent (k~ = 0.1 to 2). This is about 100 times
  the LS/DPL/MGT effect, but still small. (An earlier rough estimate of 0.1 to 1 percent was too high.)
- Inclined poling itself changes the speed by several percent (for example k~ = 0.5: 1.042 at 0 deg,
  0.979 at 45 deg) and mixes SH with in-plane motion (SH fraction at the interface down to 0.04 near
  k~ = 1, gamma = 30 deg), which points to avoided crossings with a Rayleigh-type mode. This needs a
  full mode map before any figure is used in a paper.

## Parabolic irregularity (local-mode method)

| File | What it does |
|---|---|
| irregular.py | local k(x) across the dip H(x) = h + H0 (1 - 4x^2/s^2), averaged over the dip |
| scan_irregular.py | c_eff vs k~ for H0/h = 0 to 0.3, gamma 0 and 45 deg, dT 0 and 100 K; check against Liu |
| scan_irregular.txt, fig_irregular.png | results |

H0 = 0 gives Liu exactly. Check A: local root equals Liu's SH root at kH to 3e-14. A dip with H0/h = 0.3
lowers c_eff by 0.4 to 2.1%. Details: docs/08 section 6.6.

## Not yet usable for claims

- Relaxation times and K* are illustrative, not measured.
- Unverified inputs: PZT-4 pyroelectric p3 (set 0), CoFe2O4 pyromagnetic m3 (set 0), CoFe2O4 specific
  heat (640 J/(kg K), assumed), PZT-4 K and C are generic PZT values.
- Irregularity (local-mode method): valid only for long, gentle dips (s >> wavelength); reflection and mode
  conversion are not included. The gamma = 45 deg point at k~ = 1.0 may be on a neighbouring branch (coarse grid).
- The link to the AMM 2026 perturbation result is an interpretation, not yet checked numerically.

## WP1 update (branch wp1-solver-validation)

The files above are kept unchanged as the baseline. WP1 (`wp1/`, report docs/10_WP1_report.md) found that the
gamma = 45 deg curves in `fig_dT.png` and `fig_irregular.png` join points of different adiabatic branches, that
"Im c/c" in these files is temporal attenuation, and that the dip's own loss is <Im k> - Im k_flat. Use the
WP1 outputs for any claim.

## WP2 update

`wp2/` (report docs/11_WP2_report.md) checks every material constant against a source. It also checks the heat laws for
passivity, bulk stability, limits and a closed-form benchmark, and runs sensitivity tests. `materials.py` is
unchanged. Open author decisions on the data are listed in section 7 of the report.

## WP3 update

`materials.py` now also holds `PZT4_CLEVITE` (consistent PZT-4, approved by the author for WP3 onward, docs/12); the
historical dict `PZT4` is unchanged. `wp3/` (report docs/13_WP3_report.md) uses PZT4_CLEVITE throughout: gamma
continuation of Liu's mode, the 45 deg avoided crossings, a 2D multimode scattering solver for the parabolic dip with
its verification, and thermal damping trends with assumed thermal constants.
