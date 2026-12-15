# Revision verification

## First pass (historical)

Base: 6f77c3cd8108be26cb2eb21656cc7b609bb082db. The baseline WP4 tests, additional mode ablation, independent right-half assembly and equal-support profile comparisons were run locally with Python, NumPy 2.5.1 and SciPy 1.18.1.

From code/thermo_inclined/wp4, run:

- python test_wp4.py. All three existing checks passed.
- python revision_check.py. Independently assembled right-half Schur matrices agree with the reflected construction to relative Frobenius norm 3.35e-14 (lower pair) and 3.45e-14 (upper pair). The complex-amplitude comparisons use transmitted amplitudes at the common centre reference. The M2 ablation is performed at the flat-guide reference frequency.
- python revision_rounding.py. The following values compare sharp, f=0.3 and f=0.5 profiles at matched support and depth.

| Pair | Support / reference wavelength | Sharp | f=0.3 | f=0.5 |
|---|---:|---:|---:|---:|
| Lower | 20 | 0.596784 | 0.063168 | 0.025031 |
| Lower | 30 | 0.270835 | 0.259640 | 0.230211 |
| Lower | 40 | 0.015745 | 0.124922 | 0.000784 |
| Upper | 20 | 0.293831 | 0.116021 | 0.054257 |
| Upper | 30 | 0.260156 | 0.271209 | 0.367252 |
| Upper | 40 | 0.676890 | 0.195955 | 0.183549 |

- python revision_long.py. Joint SEM settings p=6, Ls/h=4.5 and beta=6. Partner powers:

| Frequency ratio | Width 57.6 | Width 58.6 | Width 59.6 |
|---|---:|---:|---:|
| 0.9196 | 0.938125 | 0.968209 | 0.965369 |
| 0.9206 | 0.955081 | 0.971121 | 0.953451 |
| 0.9216 | 0.965825 | 0.967376 | 0.934879 |

The four radiation flux results reported in the revised manuscript come from the stored WP4 out/radiation.txt at the baseline commit. The check resolves discrete power accounting with PML absorption and lateral non-guided flux. It gives no new near-cutoff or long-dip flux validation.

The independent FEM long-dip result remains at the intermediate mesh; the nine-point SEM check is a local sampling check. The equal-support study samples three widths per pair. Neither study estimates a rigorous numerical error or certifies a maximum over a continuous parameter domain. Exterior-field sensitivity and a fully discrete lead comparison remain open.

Tectonic was available locally, but its required bundle was absent and its network retrieval failed. The revision therefore has no newly compiled PDF from this session.


## Second pass (final technical revision): open items, results, evidence and remaining limitations

All numbers below were produced by scripts in `paper/programs/` (and `code/thermo_inclined/wp4/indep_chain.py`); raw outputs are in `paper/data/`. Set A (PZT4_CLEVITE), H0/h = 0.3, gamma = 45 deg unless stated.

| # | Item | Result | Evidence | Remaining limitation |
|---|---|---|---|---|
| 1 | Compile / inspect | pdflatex + bibtex, no undefined references, no overfull boxes; all pages inspected at readable size; Fig. 6 and Fig. 16 redrawn (filled contours, star at the maximum, enlarged neighbourhood panel (c)); new Fig. 17 (edge/interior phase) | `manuscript/main.log`, `figures/fig06_maps`, `fig16_longmap`, `fig17_edge_phase` | Fonts are Nimbus/STIX, not Times; journal class not installed |
| 2a | Finer independent FEM, long dip (M3->M4, r = 0.9206, s/lambda0 = 58.6) | Memory-efficient column-chain FEM (no global LU). Partner power 0.9327 / 0.9675 / 0.9686 / 0.9709 / 0.9711 on five meshes (214 200 to 627 000 DOF; cross-section 240-330 DOF); chain reproduces the old global result to 3e-12; radiated 0.0194-0.0200. Finest FEM vs refined SEM (0.971121): 5e-6; vs scan SEM (0.970573): +5.4e-4 | `data/indep_long_chain.json`, `data/chk9.log`, `data/chk8_chain_test` output, `programs/chk9_long_fem.py`, `programs/chk8_chain_test.py` | Computed power increases across the reported meshes, which are not self-similar: agreement is not an error bound; FEM shares the model equations |
| 2b | Peak location under refined settings | Local re-optimisation: refined A (p6, Ls 4.5h, beta 6): r = 0.92028, s/lambda0 = 58.72, T = 0.97114; refined B (3 el/unit, Ls 4.5h, Lp 2.5h, beta 6, 5 substrate layers): r = 0.92035, s/lambda0 = 58.70, T = 0.97108; scan optimum under all configs 0.97057 / 0.97112 / 0.97107 | `data/reopt_long.json`, `data/chk11.log`, `programs/chk11_reopt.py`; zoom map `data/map_x34_peak_zoom.npz` | Local search only; "approximately 97 %" kept in abstract and conclusions; no global optimum claimed |
| 3a | SAFE port vs fully discrete lead | Flat guide: |T-1| <= 3.9e-7, reflection <= 3.8e-7, conversion <= 6e-9, radiation <= 4.3e-10; t phase -4e-4 rad (s = 58.6). Port margin 0.5/1/2 h: partner 0.970574/0.970573/0.970571, phase 2.7060 unchanged. FEM Floquet-Bloch lead vs SAFE port: complex partner difference 9.1e-3 (h_x = 0.100) and 2.2e-3 (0.085), phase -0.53 deg and -0.13 deg | `data/port_checks.json`, `data/complex_fem_vs_sem.json`, `data/chk15.log`, `data/chk17.log` | Only the long-dip point; the small same-mode amplitude (|t| ~ 0.02) differs by 5.6e-3 |
| 3b | Reciprocity on complex amplitudes | |t_mn - t_nm|: SEM 1.4e-4 (scan) / 2.3e-5 (refined); FEM 6e-5 (finest) | `data/complex_fem_vs_sem.json` | Same convention/reference plane used for t and powers |
| 3c | Radiation: PML absorption + lateral flux | Direct = deficit for 8 cases (closure <= 5e-13): s = 5, 8 (both pairs, Omega0); r = 0.90, s = 20; long-dip optimum (direct 0.019648); near cut-off r = 0.898 s = 20 (0.04460) and s = 40 (0.08445). Direct, deficit and closure reported separately | `data/radiation_ext.json`, `data/radiation_chain.json`, `programs/rad_ext.py`, `programs/rad_chain.py`, `manuscript/table_rad.tex` | Closure tests the discrete accounting, not the radiation condition; all other radiation values are inferred from the deficit |
| 4a | Mechanism beyond the reference frequency | Upper pair at r = 0.9206: SEM 0.587/0.079/0.560/0.520/0.9706 (s = 10, 20, 30, 40, 58.6); two-mode 0.674/0.083/0.641/0.528/0.9986; M2-M3-M4 0.9907 at 58.6; all trapped modes 0.9906. Complex amplitude errors: pair 0.02-0.06, M2M3M4 0.015-0.016, all modes 0.018-0.026. Modes identified by continuation (min MAC 0.9917) | `data/mech_detuned.json`, `data/couplings_detuned.json`, `data/chk10.log`, `manuscript/table_mech.tex` | Excess ~0.020 of the 3-mode model is of the size of the radiated power (0.0196) but is not attributed to it |
| 4b | Edge asymptotics | Exact amplitude, Born amplitude, edge term and interior remainder carry the common phase i exp(i dphi/2); R/E real. M1M2 R/E at the maxima 0.19-0.37, M3M4 (Omega0) 0.24-0.53, detuned 3.6-5.6 (42 at the first). Maxima lie 0.7 pi (s = 20) to 0.2 pi (s > 85) below 2 pi N | `data/edge_analysis.json`, `data/edge_decomp_*.csv`, `figures/fig17_edge_phase`, `programs/chk13_edge_analysis.py` | Inverse-square envelope kept only for the isolated pair, wide sharp-edge regime |
| 5a | D2 = B2 = 0 idealisation | Metallised surface (phi = 0, penalty 1e5 and 1e6, agree to 2e-4): partner power at the open-surface optima falls to 0.153 (M1M2) and 0.116 (M3M4); local 50-evaluation re-search gives 0.996 at (r, s) = (1.223, 10.2) for M1M2 and 0.988 at (1.022, 19.5) for M3M4. Wavenumbers of M2 change by 7.5 % | `data/surface_condition.json`, `programs/metal.py`, `programs/chk16_metallised.py` | Exterior field not modelled (only metallised phi = 0 tested); metallised searches are local, not tested for convergence; practical-device claims qualified in Sec. 5.9 and conclusions |
| 5b | 0.82 / 0.80 values | 0.82: set A M3->M4 at Omega0, peak 0.8174 at s/lambda0 = 6.76 (plotted 0.8125 at 7.0). 0.80: own crossing Omega/Omega0 = 1.0028, 0.8014 at s/lambda0 = 6.71 (M1->M2: 0.8498 at 6.66; 0.8429 at 1.0016, 6.62) | `data/material_values.json` | Fig. 13 curves sampled every 0.5 lambda0 |
| 5c | Equal-support rounding | Kept (Table in this file); rounding raises conversion at 30 lambda0 (upper pair 0.260 -> 0.271 -> 0.367) and at 40 lambda0 (lower pair 0.0157 -> 0.125) | `programs`/`code/thermo_inclined/wp4/revision_rounding.py` | Three widths per pair only |
| 6 | Package | PDF, Overleaf ZIP (main.tex at root), reproducibility archive, MANIFEST.sha256 regenerated from the final source | `paper/` | Merging and submission left to the author |
