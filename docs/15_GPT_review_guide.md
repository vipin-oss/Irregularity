# Review request: WP4 (for GPT / independent reviewer)

Branch `wp1-solver-validation` (not merged into `main`). Please review this branch, not `main`.

## Read in this order
1. `README.md` (status table)
2. `docs/13_WP3_report.md` (previous stage)
3. `docs/14_WP4_report.md` (stage under review; corrections to WP3 in section 7.5)
4. `code/thermo_inclined/wp4/README.md` (how to rerun), then `core.py`, `reduced.py`, `indep.py`; outputs in `out/`, figures in `figs/`

## Please check in particular
1. Is the derivation and use of the coupled local-mode model (`reduced.py`, report section 4) correct?
2. Is the edge-slope-jump explanation of wide-dip conversion adequately supported (sections 7.3 and 10)?
3. Is the in-house independent solver (section 9) sufficient, or is a commercial-code comparison needed?
4. Are any claims stronger than the evidence?
5. The four questions in section 14 of the report.

## Not done
WP4-G parameter studies, thermal scattering, manuscript changes, literature/novelty check of the edge and interference interpretation.
