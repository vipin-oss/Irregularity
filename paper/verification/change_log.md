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

## Final technical revision (branch q1-manuscript-revision)
- Sec. 3.10: column-condensed independent FEM described. Sec. 4.2: local re-optimisation of the long-dip peak under refined discretisations (r = 0.92028 / 0.92035, s/lambda0 = 58.72 / 58.70, T = 0.9711). Sec. 4.3: direct radiation accounting for 8 cases, flat-guide and port-margin checks, Table 4 (direct, deficit, closure reported separately). Sec. 4.4: five-mesh FEM table (Table 3), complex-amplitude comparison, complex reciprocity. Sec. 4.5: scope.
- Sec. 5.4: enlarged map (Fig. 7c), re-optimisation. Sec. 5.6: detuned-frequency mechanism table (Table 6), edge/interior decomposition (new Fig. 13), corrected offset statement (maxima lie below 2 pi N). Sec. 5.9: exact values behind 0.82 / 0.80, fixed geometry vs retuning vs width redesign, metallised-surface sensitivity. Conclusions: items 4-5 and closing paragraph qualified.
- Appendix B: phase-offset paragraph replaced (common phase factor i exp(i dphi/2), remainder fractions); inline integration-by-parts display to remove an overfull box.
- Figures 6 and 16 redrawn (filled contours, star markers, zoom panel). Preserved: data-availability statement, declaration of competing interests, abstract and conclusions value 'approximately 0.97'.

## Editorial and presentation release (q1-presentation-polish)
- Rewrote introduction, abstract and conclusions; condensed Section 4 (supplement.tex, Tables S1-S3); reordered Section 5; rewrote the detuned-frequency paragraph; regenerated Figs. 1, 3, 7, 8, 13, 16; shortened captions. 32 pages. Scientific content and numbers unchanged apart from presentation.

## Audit corrections (q1-audit-corrections)
- Eleven statements corrected where the stored data disagreed with the text (see audit_corrections.md); four previously unstored values recomputed (chk18, chk19, chk20) and added to verify_numbers.py (31 checks). Table S3 display floor removed. Figures, tables other than S3, and all calculations unchanged.

## Applied Mathematical Modelling format (q1-amm-format)
- main.tex converted from article to elsarticle (review, sort&compress, elsarticle-num); front matter, abstract and keywords moved into frontmatter; eq. (scat) and (map) split with aligned, Table longfem set in footnotesize; AI declaration added before the data availability statement; Highlights.txt and AMM_author_items.md added. Text, numbers, figures and tables unchanged. PDF is now 66 pages because the review option sets double spacing and line numbers.

## Single-file layout (q1-amm-single-file)
- Preprint class option, 11 pt, A4, 25.4 mm margins; footer shows page number only; affiliation without label; supplementary Tables S1-S3 moved into Appendix D (numbered S1-S3 locally); supplement removed from the Overleaf ZIP and the manifest. 34 pages.

## Figures v2 (q1-figures-v2)
- fig01 rendered by render_geometry.py (z-buffer point splatting, procedural grain and brushed-metal textures) plus a 2D cross-section; style.py palette set to the MATLAB default order; zoom_inset helper; insets in fig03 (b,c) and fig08 (a); fig13 insets tried and dropped because the stored width grid is 0.5 wide; figure placement macro [!htbp] with placeins; captions of Figs. 1, 3 and 8 updated.

## 2026-12-15 (q1-figures-v3)
- Fig. 1 redrawn: dip depth exaggerated x2.6 in the 3D view (stated in caption), schematic wave pattern on the top face, callouts outside the object; panel (b) is to scale.
- Figs 7 and 8: pure bright MATLAB line colours, thicker lines; Fig. 8(a) inset moved to the window of largest model-vs-full difference (s/lambda0 3.25-4.15), where the lines visibly separate.
- No numerical data changed; verify_numbers.py all OK.
