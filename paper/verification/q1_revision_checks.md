# Revision verification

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
