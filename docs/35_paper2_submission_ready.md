# Paper 2: submission-ready pass (2026-12-19)

Branch `paper2-submission-ready`. Not merged into main, not submitted. Manuscript files only, plus this note, `docs/35_equation_sources.md`, the README status table and the decision log.

## Base
The brief named `paper2-temperature-draft` at commit 1bb3f1b. On 2026-12-19 both `origin/paper2-temperature-draft` and `origin/paper2-refs-style` point to 1bb3f1b2f7df36e5bc390c101257d8f3a0fb2e9b, so the base is 1bb3f1b and it is contained in `paper2-temperature-draft`.

## 1. Report and audit language removed
Removed or rewritten as ordinary prose in all active manuscript files: "stored points", "stored results", "425 stored points", "the amplitudes were not stored", "dataset", "step5/step6/step7", "core.solve", "independent audit", "rotation routine", "the program asserts", "read from output files", "No new full solution", "Solves made for this paper" (with the solve counts 157, 62, 93, 2, the time 37.7 s and the residual 5.5e-10), "candidate rule" and "candidates" (now "flat-guide estimates"), "grid step" (now "grid spacing"), "paper-1 width", "paper-1 point", "paper-1 frequency" (now "the width/frequency of the reference configuration"), "set B of paper 1", "temperatures solved" (now "treated"), the \todo macro, and the audit comment at the head of the introduction. The appendix listing program and output files (`app:files`) is gone.

A final grep of the active files for `.py .csv .out step stored script repository github branch commit audit Duet GPT Arena docs/ "this report" TODO` leaves only physics uses: "along a branch" (dispersion branch), "heat equation not solved", "solved by the method of", "d runs from 0 to H0". These are kept.

## 2. Earlier work (paper 1)
"AMM 2026" as a bare label, "paper 1", "paper-1" and "the previous paper" no longer appear in the text. The published paper remains `Gupta2026AMM`. The earlier model of this project (paper 1, not yet published) is cited as one numbered reference, `Gupta2026P1`, written in `refs.bib` as

`@unpublished{Gupta2026P1, author={Gupta, Vipin}, title={Multimode conversion of guided waves by a parabolic interface dip in an inclined-poled piezoelectric layer on a piezomagnetic substrate}, note={Manuscript in preparation. [AUTHOR TO COMPLETE: author list, journal, status and DOI]}, year={2026}}`

The title and author are copied from `paper/manuscript/main.tex`. No co-authors, journal or DOI were invented. Places that cite it (file:line on this branch): app_checks.tex 5, 7, 16; sec1_intro.tex 10, 18; sec2_formulation.tex 2, 85, 163, 165, 172; sec3_method.tex 2, 15, 38, 59, 67, 88, 107, 117, 127, 138, 140, 188, 192, 245, 275, 280, 283, 287, 291; sec4_verification.tex 4, 10, 11, 13; sec6_conclusions.tex 2, 18, 67; sec_data.tex 3, 5, 7, 11, 13, 20; table_mat.tex 2, 13.

## 3. Data availability
The statement now reads exactly: "The data supporting the findings of this study are available from the corresponding author on reasonable request." No code file, program, CSV, output file or `paper2/programs` path is named anywhere in the manuscript, appendices or captions. The AI declaration now speaks of "numerical computations, their checks and the drafting".

## 4. Tables: 12 to 5
Kept: Table of material constants (tab:mat), operating points before and after re-tuning (tab:operating, new), flat-guide estimates of the width rule (tab:cand), coupled-mode against full solution (tab:cm), reference checks (tab:checks).

| Old table | Fate |
| --- | --- |
| tab:detune (fixed frequency, three widths) | merged into tab:operating, first block; the P_refl column dropped, the text gives its bound (below 1.4e-7) |
| tab:best (best points) | merged into tab:operating, second and third blocks; the P_fixed column dropped (its values are the 20/70/120 °C rows of the first block) and N dropped (the caption says four or five modes are trapped) |
| tab:modes (normal modes against T) | ΔkH and r_x kept in tab:operating; k1H, k2H at r = 1.0847 for 30-110 °C dropped (shown in Fig. 3) |
| tab:rot (rotated constants at 20 and 120 °C) | 20 °C values written in Section "Rotated constants"; 120 °C values dropped (they follow from tab:mat and Eq. 8) |
| tab:worked (worked example) | written inline in Section "Worked example" |
| tab:values (appendix of quoted values) | dropped; every value it repeated is in a kept table, figure or the text |
| tab:notation, tab:symbols | replaced by a two-column nomenclature list in Appendix A |

The unused files were moved with `git mv` to `paper2/manuscript/superseded/` (app_details.tex, table_best.tex, table_detune.tex, table_modes.tex, table_rot.tex), not deleted.

## 5. Section order
Introduction; Formulation (symbols only); Method; Data and calculations (material constants, parameter values, reference configurations, rotated constants, worked numerical example); Verification; Results; Conclusions; Appendix A nomenclature and correspondence with the published model; Appendix B details of the numerical checks; Appendix C benchmark of the scattering method. The worked example now stands after the material constants and before the first results figure. Values removed from the formulation: H0 = 0.3H, the ε example, Ls and Lp, the c66 example, the 45° closed forms, the 20 °C rotated values, cL, e0, h0, the scaled examples, the reference frequency and the phase-speed example; all are in Section "Data and calculations".

## 6. Equation sources
Every numbered equation now carries "following [ref]", "as given by [ref]" or "derived here/defined here"; the full list is in `docs/35_equation_sources.md`.

Citations added on this branch, each checked at api.crossref.org on 2026-12-19 (title, first author and year match; no update-to or retraction notice):

| Key | Reference | DOI | Used for |
| --- | --- | --- | --- |
| Bond1943 | W.L. Bond, Bell Syst. Tech. J. 22 (1943) 1-72 | 10.1002/j.1538-7305.1943.tb01304.x | Voigt form, rotation of tensors |
| Tiersten1969 | H.F. Tiersten, Linear Piezoelectric Plate Vibrations, Springer, 1969 | 10.1007/978-1-4899-6453-3 | constitutive relations, quasi-static fields, power flux |
| Achenbach2004 | J.D. Achenbach, Reciprocity in Elastodynamics, CUP, 2004 | 10.1017/CBO9780511550485 | reciprocity |
| TreyssedeLaguerre2013 | F. Treyssède, L. Laguerre, JASA 133 (2013) 3827-3837 | 10.1121/1.4802651 | power flux, state form, normalisation |
| Biot1957 | M.A. Biot, Phys. Rev. 105 (1957) 1129-1137 | 10.1103/PhysRev.105.1129 | group speed from energy velocity |
| Pastor2012 | M. Pastor et al., Procedia Eng. 48 (2012) 543-548 | 10.1016/j.proeng.2012.09.551 | modal assurance criterion |
| SuliMayers2003 | E. Süli, D. Mayers, An Introduction to Numerical Analysis, CUP, 2003 | 10.1017/CBO9780511801181 | splines, quadrature, bisection, Simpson rule |
| Iserles2000 | A. Iserles et al., Acta Numer. 9 (2000) 215-365 | 10.1017/S0962492900002154 | exponential midpoint step |

Two guessed DOIs (a Benmeddour paper and Davis and Rabinowitz) did not match at Crossref and were not used.

## 7. Generic material names
Title, abstract, introduction, results, conclusions and figure captions use "inclined-poled piezoelectric layer" and "piezomagnetic half-space". PZT-4, CoFe2O4 and the Tang-Cao constants are named only in the material-constants section (one sentence at its end) and in the table of constants. The introduction names Tang and Cao as authors of the temperature data, not as a material.

## 8. Build and the "??" in Overleaf
Causes found: (i) a stale `main.bbl` was committed and is used by Overleaf when present, so new keys showed as [?]; (ii) `\graphicspath` pointed only to `../figures/`, which does not exist in an Overleaf upload of the manuscript folder alone. Fixes: `main.bbl` regenerated from the current `refs.bib` (63 entries) and `\graphicspath{{../figures/}{figures/}{./}}`. For Overleaf, upload the manuscript folder with the figures either in `figures/` or next to `main.tex`.

Checks on a clean copy (aux and bbl deleted; pdflatex, bibtex, pdflatex, pdflatex): 35 pages, 0 undefined references or citations, 0 multiply defined labels, 0 overfull boxes, 0 "??", "(?)" or "[?]" in the PDF text, 0 BibTeX warnings, every \cite key present in refs.bib with no duplicate keys. `latexmk -g -pdf` exits 0. An Overleaf-like copy (manuscript folder only, figures in `figures/`) builds with 0 undefined references and 0 missing figures. No .aux/.log/.out/.blg/.fls/.fdb_latexmk file and no PDF is committed; the committed `main.pdf` is the one from the base and was not rebuilt.

## 9. Numbers
No result number, figure, figure data or material constant was changed. The multiset of numbers in the active manuscript files was compared with the base 1bb3f1b (all old manuscript files, including the five now in `superseded/`).

- Every number in the old abstract and conclusions is still in the paper, except "2026" from the label "AMM 2026" (now a citation).
- 305 occurrences disappear; 153 distinct values no longer appear at all. They come from the removed material: the quoted-value appendix tab:values and the program appendix (95 occurrences), tab:rot (120 °C rotated constants and the 20 °C duplicates, 53 occurrences), tab:modes (k1H, k2H at r = 1.0847 for 30-110 °C, 29 occurrences), the P_refl column of tab:detune (6.8e-08 to 1.4e-07, now one bound in the text), the P_fixed column of tab:best, the solve log (157, 62, 93, 37.7 s, 5.5e-10, 425), the step labels of tab:worked, and repeated mentions of numbers that remain elsewhere (for example 0.0287, 0.9089, 0.7887, 1.81).
- 10 occurrences are new to the active files: the unrounded reference configurations r = 1.0847315, s/λ0 = 9.707198, r = 1.0294129, s/λ0 = 17.875152 (from the old appendix, now in Section "Parameter values"), the rounded forms 1.0847 and 9.707 where they replace "paper-1 frequency/width", and the reflected-power bound 1.4 x 10^-7 (largest P_refl of the old tab:detune).

## 10. Items for the author
1. Complete the `Gupta2026P1` entry in refs.bib (authors, journal, status, DOI); it now prints "[AUTHOR TO COMPLETE ...]" in the reference list.
2. Figure-internal labels come from the figure script and were not regenerated (the brief limited this pass to manuscript files): fig01 shows "PZT-4 layer" and "CoFe2O4 substrate"; fig02, fig05 and fig07 show "paper-1" in legends or labels. These should read "piezoelectric layer", "piezomagnetic substrate" and "reference configuration".
3. Front matter (corresponding author, affiliations) and the highlights file are unchanged from the base.

No new calculation, COMSOL result or verification was made on this branch.
