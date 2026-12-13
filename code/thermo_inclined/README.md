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
| `compare_laws.py` / `.txt` | Fourier, LS, DPL, MGT at gamma = 45 deg, k~ = 1, h = 1 mm to 1 nm |

## Results so far (honest sizes)

- gamma = 0: Liu exactly (relative difference below 1e-12), heat on, any heat law.
- Heat off, gamma > 0: Im c is at round-off (about 1e-12), as energy conservation requires.
- Heat on, gamma > 0: the speed rises by at most about 7 ppm (adiabatic stiffening) and the wave decays
  (Im c / c about -1e-9 at h = 1 mm, -5e-8 at 1 um, -2e-6 at 10 nm).
- LS, DPL and MGT differ from Fourier only when h is about 100 nm or less (frequency about 10 GHz and up),
  with relaxation times of 1 ps. MGT also depends on K*, which is unknown for these ceramics.

## Not yet usable for claims

- Relaxation times and K* are illustrative, not measured.
- Unverified inputs: PZT-4 pyroelectric p3 (set 0), CoFe2O4 pyromagnetic m3 (set 0), CoFe2O4 specific
  heat (640 J/(kg K), assumed), PZT-4 K and C are generic PZT values.
- The parabolic irregularity is not in this solver yet.
