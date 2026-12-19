# Paper 2: final polish (2026-12-19)

Branch `paper2-final-polish`, from commit 5807394. Not merged into main, not submitted. No result was recomputed, no material constant was changed, and no historical file was deleted.

## Base
The instruction named `paper2-temperature-draft` at commit 5807394. On 2026-12-19 both `origin/paper2-temperature-draft` and `origin/paper2-submission-ready` point to 5807394815bfbd42ca527d2685cfb08d83e1a306 (the commit was made on `paper2-submission-ready`; see docs/35). The new branch starts from that commit.

## 1. Text inside the figures (Task A)
The figures are drawn by `paper2/programs/make_figs.py` from the stored outputs only. Only label strings were changed in that program; the data, colours, layout and axis ranges are untouched.

| Figure | Old text | New text |
| --- | --- | --- |
| fig01_geometry (a) | "PZT-4 layer" | "piezoelectric layer" |
| fig01_geometry (a) | "CoFe$_2$O$_4$ substrate" | "piezomagnetic half-space" |
| fig02_checks (a), legend | "lower, 20 °C, paper-1 point" | "lower, 20 °C, reference point" |
| fig02_checks (a), legend | "upper, 20 °C, paper-1 point" | "upper, 20 °C, reference point" |
| fig05_detuning (b), legend | "paper-1 width" | "reference width" |
| fig07_retune (b), legend | "paper-1 width" | "reference width" |
| fig07_retune (c), legend | "paper-1 point fixed" | "fixed reference configuration" |

All ten figure PDFs (fig01 ... fig10) were searched with `pdftotext` for PZT, CoFe, paper-1 / paper 1, AMM, file names (.py, .csv), "step", "stored", "candidate", "audit", "Duet" and "GPT". Before the change the hits were fig01 (PZT-4, CoFe2O4), fig02 (paper-1, twice), fig05 (paper-1) and fig07 (paper-1, twice). After the change there is no hit in any of the ten figures.

fig01, fig02, fig05 and fig07 were saved again as vector PDF with the same file names in `paper2/figures/`, and their PNG copies were updated. For fig03, fig04, fig06, fig08, fig09 and fig10 the regenerated PDFs differed from the committed ones only in the CreationDate field (their PNGs were byte-identical), so the committed files were kept unchanged. `paper2/programs/derived_numbers.txt`, which the same program writes, is byte-identical. The old figures fig1_modes ... fig4_coupled are kept as history and are not used by the manuscript.

### Data comparison
Both versions of `make_figs.py` (the one at 5807394 and the new one) were run with a hook on `savefig` that records, for every axes of every figure, the x-y data of all lines, the offsets, arrays and path vertices of all collections (contour fills, contour lines, colour meshes, markers), the arrays of images, the vertices of all patches and the axis limits. The two records were compared array by array.

| Figure | Arrays compared | Values compared | Max abs difference |
| --- | --- | --- | --- |
| fig01_geometry | 20 | 9794 | 0 |
| fig02_checks | 22 | 158 | 0 |
| fig03_modes | 37 | 2398 | 0 |
| fig04_shapes | 32 | 816 | 0 |
| fig05_detuning | 21 | 368 | 0 |
| fig06_maps | 33 | 20859 | 0 |
| fig07_retune | 23 | 272 | 0 |
| fig08_upper | 29 | 10397 | 0 |
| fig09_local | 16 | 9872 | 0 |
| fig10_coupled | 24 | 188 | 0 |

No array is missing or added, and no shape differs.

### Captions
- Fig. 1: "piezomagnetic substrate" in the caption changed to "piezomagnetic half-space", as in the figure.
- Fig. 2: panel (a) of the caption now says that the differences are shown "at the reference point and at the best points", as in the legend.
- Figs. 5 and 7: the captions already used "reference configuration" and "width of the reference configuration"; no change was needed.

## 2. Title page and front matter (Task B)
The block keeps the elsarticle conventions of the earlier manuscript (`paper/manuscript/main.tex`: `\author`, `\address`; the `q1-amm-format` branch uses `\affiliation` in the same class). Authors, in this order: Vipin Gupta, Arun Kumar Yadav.

What the repository holds (all branches were searched with `git grep` for the names, "ORCID", e-mail patterns, `\ead`, `\cortext`, `\corref` and "Corresponding author"):
- Vipin Gupta: "Department of Mathematics, Gurugram University, Gurugram, India" (`paper/manuscript/main.tex`, every branch). Reproduced as it appears there.
- No e-mail and no ORCID of any author is stored (this was also recorded in `paper/submission/AMM_author_items.md`, item 1).
- Arun Kumar Yadav does not appear anywhere in the repository. The earlier manuscript lists Vipin Gupta as its only author. The name form "Arun Kumar Yadav" is taken from the instruction of 2026-12-19.
- Corresponding author: the earlier manuscript has one author and no explicit mark; its data statement refers to "the corresponding author", and `AMM_author_items.md` asks for the corresponding author's e-mail and ORCID of Vipin Gupta. Vipin Gupta is therefore marked as corresponding author (`\corref`, `\cortext`).

Keywords (six, no material names): mode conversion; guided waves; temperature; piezoelectric layer; piezomagnetic half-space; coupled-mode model.

### Missing author details (placeholders in the manuscript)
1. `[AUTHOR TO COMPLETE: e-mail of Vipin Gupta]`
2. `[AUTHOR TO COMPLETE: ORCID of Vipin Gupta]`
3. `[AUTHOR TO COMPLETE: e-mail of Arun Kumar Yadav]`
4. `[AUTHOR TO COMPLETE: ORCID of Arun Kumar Yadav]`
5. `[AUTHOR TO COMPLETE: affiliation and postal address of Arun Kumar Yadav]`

Also to confirm: Arun Kumar Yadav as co-author of the earlier manuscript (Section 4 below), since that manuscript lists one author.

## 3. Declarations (Task C)
After the Conclusions and before the appendices and the References, as unnumbered headings:
- "Declaration of competing interest": replaced by the requested sentence ("The authors declare that they have no known competing financial interests ...").
- "Data availability": the text already read exactly as requested; unchanged.
- The earlier "Declaration of generative AI and AI-assisted technologies" section was removed, as the instruction says that this declaration, funding, CRediT and acknowledgements are entered in the journal portal. No placeholders for them are in the manuscript.

## 4. Earlier-paper reference (Task D)
`@unpublished{Gupta2026P1, author={Gupta, Vipin and Yadav, Arun Kumar}, title={Multimode conversion of guided waves by a parabolic interface dip in an inclined-poled piezoelectric layer on a piezomagnetic substrate}, note={Manuscript prepared for Applied Mathematical Modelling; not yet submitted}, year={2026}}`

- Title and year: `paper/manuscript/main.tex`.
- Status: decision AD-001 of 2026-12-15 in docs/06 and paper2/README ("manuscript prepared for Applied Mathematical Modelling ... not yet submitted").
- Author list: as instructed. The earlier manuscript itself shows only "Vipin Gupta" (see Section 2).
- No volume, pages or DOI. The "[AUTHOR TO COMPLETE]" text was removed from this entry.

## 5. Final checks (Task E)
- Clean build as Overleaf does it, in a copy (`.aux`, `.bbl` deleted; pdflatex, bibtex, pdflatex, pdflatex): 35 pages, 0 undefined references or citations, 0 "??" and 0 "[?]" in the PDF text, 0 BibTeX warnings, 0 overfull boxes, 0 TODO. "[AUTHOR TO COMPLETE" occurs only in the five front-matter items listed in Section 2.
- The tracked `paper2/manuscript/main.bbl` was replaced by the fresh one (only the Gupta2026P1 item changed), so a build that skips BibTeX does not show the old placeholder. `paper2/manuscript/main.pdf` was not rebuilt or committed (the final PDF is built in Overleaf); the copy in the repository is from an earlier commit and is out of date.
- Grep of the manuscript sources (main.tex, sections, tables, appendix, main.bbl) for PZT, CoFe, paper-1 / paper 1, AMM (as a word), .py, .csv, stored, audit, Duet, GPT: PZT and CoFe occur only in the material-constants subsection (one sentence: "The layer is the piezoelectric ceramic PZT-4, ... and the substrate is the piezomagnetic ceramic CoFe$_2$O$_4$.") and in its table (`table_mat.tex`, caption and header); no other hit. "AMM" occurs only inside the citation key `Gupta2026AMM`, which is not printed. The figure text is clean (Section 1).
- Number multiset: all numbers (integers and decimals) in the expanded manuscript source from `\begin{document}` to the end were compared: 3009 before and 3009 after, with no number removed or added. In the PDF text the differences come only from the removed figure labels ("PZT-4", "CoFe2O4", "paper-1"), the two ORCID footnote markers and the order in which `pdftotext` reads floats.
- Page count 35 (limit 33-36).
- Material constants: `materials.py`, `common*.py`, the stored outputs and `table_mat.tex` are unchanged.

## Files changed
`paper2/programs/make_figs.py` (label strings and a docstring note), `paper2/figures/fig01_geometry`, `fig02_checks`, `fig05_detuning`, `fig07_retune` (.pdf, .png), `paper2/manuscript/main.tex`, `sec2_formulation.tex` (Fig. 1 caption), `app_checks.tex` (Fig. 2 caption), `sec6_conclusions.tex` (declarations), `refs.bib`, `main.bbl`, `paper2/README.md`, `README.md`, `docs/06_next_steps.md`, this note.
