# Change log: author-style revision (from commit b203986)
- Manuscript restructured: Introduction, Mathematical formulation, Solution method, Numerical verification, Results and discussion, Conclusions; Appendices A (coupled-mode derivation), B (large-width derivation), C (rounded-edge profile). Abstract rewritten.
- Formulation expanded: constitutive law, rotated material tensors, interface/boundary conditions, matrix form, modes, power flux, orthogonality, scattering matrix and power balance, PML, modal DtN, coupled-mode model.
- Audit/work-package/optimiser/troubleshooting language removed; limitations kept in plain form.
- Asymptotic wording corrected (envelope, not law/bound; amplitude formula with (1+e^{i dphi})).
- Results corrected: radiated-power numbers, frequency-band numbers, set-B statement, removed unsupported claims.
- Extended x34 long-dip map completed; new Fig. 7 (3D surface + long-map contour). Fig. 3, 6, 10, 11 redrawn.
- References: 57 cited, verified at publisher/Crossref/official listings; unverifiable DOIs left out.
- Old version kept: main_stage1.tex, Gupta_multimode_conversion_manuscript_stage1.pdf.

## Final revision (after GPT remaining issues)
- Section 4.3: reciprocity 8e-6 (short dips) and <1e-7 (Fig. 10 scans); radiated power non-negative within accuracy, residual -6e-6 noted.
- Section 4.2/5.4: PML and substrate sensitivity separated (1.4e-3 and 6e-4); independent agreement not a rigorous error estimate (also 4.4, conclusions).
- Conclusions: reduced-model accuracy split by pair; 'compact' replaced by explicit lengths (about 10 and 60 wavelengths).
- Appendix B: reconciled 2*pi*N boundary-term maxima with observed odd-pi maxima; derivation unchanged.
- Duplicate title/author/date removed; Q-matrix equation split to avoid overfull line.
