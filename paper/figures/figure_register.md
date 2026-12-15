# Figure provenance register (all figures: `programs/make_figs.py`, shared style `programs/style.py`, STIXGeneral Times-compatible fallback; no Times New Roman font on the build machine; PDF fonts embedded, Type 42)
Every panel was inspected in the rendered PNG/PDF at manuscript size by the assistant (not by the author). Data are the stored numerical outputs listed; nothing is smoothed.

| Fig | file | panels | data | script that made the data |
|---|---|---|---|---|
| 1 | fig01_geometry | (a) 3D dip, (b) cross-section | drawn from Eq. (1), not data | make_figs.geometry |
| 2 | fig02_verification | (a,b) flat-guide dispersion vs closed form (gamma 0), (c) order convergence, (d) SEM vs independent FEM | data/bench.csv, data/conv.json, wp4/out/independent.csv, data/indep.json | figdata2.py bench/conv; wp4; chk2.py, chk2b.py |
| 3 | fig03_dispersion | (a) branches, (b,c) crossings, (d) u3/u2 shares | data/disp.npz | figdata.py disp |
| 4 | fig04_modes | six mode profiles (M1,M2 at 0.85, 1, 1.15 of crossing frequency) | computed in make_figs.f4 (SAFE modes) | make_figs.py |
| 5 | fig05_width | power distribution vs width, 4 cases | wp4/out/scan/*.csv | wp4 |
| 6 | fig06_maps | partner power maps, 4 panels | data/map_*.npz; markers data/optima.json | figdata.py maps |
| 7 | fig14_frequency (printed as Fig. 7) | frequency scans | wp4_addendum/out/freq_*.csv | wp4_addendum |
| 8 | fig07_local | local k and couplings | wp4/out/mech/*.npz | wp4 |
| 9 | fig08_reduced | coupled modes vs full | wp4/out/mech, scan | wp4 |
| 10 | fig09_balance | transmitted/reflected/radiated, reciprocity | wp4/out/scan | wp4 |
| 11 | fig10_fields | 2D fields at max/crossing/node/second pair | data/field.npz | figdata2.py field |
| 12 | fig11_edges | edge rounding | data/edge.npz | figdata2.py edge |
| 13 | fig12_asymptotics | 1/s^2 asymptotics | wp4_addendum/out/edge_asym.csv | wp4_addendum |
| 14 | fig13_materials | set A vs set B | data/materials.npz | figdata2.py materials |
(File names carry the creation order; printed numbers follow the order of appearance in the text.)
13 substantive figures plus geometry. Known limits: Fig. 9 reciprocity panel for M1 is at the 1e-9 storage precision of the CSV; maps are limited to s/lambda0 <= 40 (the 0.971 point is outside, stated in the text); Fig. 4 shows Im u1 because u1 is in quadrature with u2, u3.

## Presentation pass 2026-12-15 (q1-figures-v3)
| fig01_geometry | 2D schematic: scattering geometry, material axes, truncation (PML below the physical substrate, modal radiation ports at x1 = +-L, as in Section 3) | none (schematic) | programs/make_fig01.py |
| fig08_peak_3D (optional, not in the manuscript) | 3D view of the long-dip power ridge, M3->M4, set A; faceted surface through the 7 x 7 computed nodes, nodes and refined SEM optimum marked | data/map_x34_peak_zoom.npz, data/reopt_long.json | programs/make_fig08_3d.py |
