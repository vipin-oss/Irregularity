# Paper 2 polish (branch paper2-polish)

Date: 2026-12-18. Branch `paper2-polish` from `paper2-temperature-draft` (2b7a5cd). Not merged into main. Nothing submitted. No new solver run; every number comes from stored files under `code/thermo_inclined/temp_pilot/out/` (none of them changed).

Commits, in the order asked:

| # | Commit | Content |
|---|---|---|
| 1 | 50e49dc | Fig. 1(b) on r = 1.00-1.30 |
| 2 | c37bbd7 | docs/30 audit fixes and notation (F1) |
| 3 | 86e95a9 | Novelty sentence, two bib entries |
| 4 | this commit | Style pass, arithmetic lines, this file, decision log, README row |

The docs files are in commit 4, so that the four review commits stay in the order asked and no fifth commit is needed.

## Commit 1: Fig. 1(b)

- `paper2/programs/make_figs.py`, panel (b) only: reads `out/step6_fig1b_gap_curves.csv` (rows `step3_flat` and `step6_safe`, r = 1.00-1.30). Not re-solved. The off-grid rows `step4_flatq_min` of the same file are not plotted (they are single points near each minimum, not part of the r grid).
- Caption: the sentence about the 120 C minimum outside the range is replaced by "Each minimum lies inside the plotted range r = 1.00-1.30."
- Section 5 sentence on Fig. 1(b) rewritten: minimum moves to higher r; r_x = 1.2084, 1.2418, 1.2794 (Table 2); smallest gap 0.3818 to 0.3848; below r = 1.22 the gap at fixed r grows with T. Data list in Section 3 and Appendix B name the new file.
- Regenerated fig1_modes.pdf/png. fig2, fig3, fig4 PNG byte-identical; their PDFs differed only in CreationDate, so the committed PDFs were restored. table_modes, table_cm, table_mat and derived_numbers.txt byte-identical.

## Commit 2: audit fixes (docs/30)

- A2: fixed-point outside power "about 0.0018 to 0.0022" (step2_sem.csv case a: 0.001815-0.002239), reflected below 1e-7, at most 0.0028 over all cases; re-tuned "about 0.0022 to 0.0025" (step4_report).
- A4: epsilon range stated for the operating points (0.018-0.029); 4 eps <= 0.115 and (4 eps)^2 = 0.0132 tied to the points of Table 3.
- A5: upper residual "+0.025 to +0.0304" (abstract and Section 5); coupling peak "near d = 0.20H, close to the smallest sampled local gap at d = 0.21H". Section 6 item now separates three modes (0.030-0.034) and five modes (0.025-0.0304) (it read 0.025-0.034 for both).
- B2, B3: Born failure rests on the evaluated P_Born (1.48-1.62 lower, 2.46-2.49 upper), not on Theta > 1 alone; Theta < 1 would only guarantee P_Born < 1. The phase-removed envelope b_n = a_n e^{-i phi_n} is frozen (new Eq. envelope).
- B4: "first order in the slope" (the coupled-mode equations) separated from "first Born iteration" (first order in the coupling) in abstract, Sections 1, 3, 5, 6 and Table 3 caption. H1 defined as the coefficient of d'.
- C1 (completed in Sections 3 and 6): full solution "locates the operating points and supplies the comparison powers"; heading "Full numerical solution" (no "check only").
- C3: search described in two stages (anchors 20/70/120 C, then moving windows); anchors re-solved later with zero difference.
- C4: "predominantly back into the incident mode", "may explain part of the difference; not shown to be the only cause", "among the candidates tested".
- C5: benchmark comparator = tabulated FEM values of Kubrusly et al., plain burst; sign conventions named (lower: independent minus spectral-element; upper: full minus independent).
- D3: a shift of the wavenumbers alone need not detune; the change of their difference, or of the coupling, does (abstract and Section 1).
- E3: Table 1 has a permeability row (layer 5, substrate 157 and 157^a muN/A^2, footnote: mu33 of the substrate set equal to mu11 as in paper 1, from materials.py) and a units sentence (GPa = value x 10, nF/m = value x eps0); constants and permeabilities of the substrate from paper 1.
- F2: operational definitions of J, mirror mode, H1 and d_d Phi_m in Section 3; new Appendix C (coupled-mode equations: definitions and steps). Fig. 4 caption states the direction: |C21| from M1 into M2, first index receiving.
- F3: dense paragraphs in Sections 4, 5 and 6 split; no new numbers.
- F4: "parabolic" instead of "smooth"; rule written as s(T) = s(20 C) dk(0,20 C)/dk(0,T) with the flat gap at fixed r = 1.0847.
- F1 notation (paper-1 symbols not renamed): (a) table row a_n = modal amplitude, unrelated to a1, a2 of AMM 2026; (b) ratio rho renamed eta everywhere (text, Fig. 3 caption, Fig. 3 labels via make_figs.py, so fig3_retune.pdf/png regenerated with label change only); rho now only density; (c) table rows labelled Electric, Magnetic, Mechanical (psi vs phi, B_i, mu11/mu33 vs mu11, h15 vs e15, D_i, eps_ij, e15).
- Not touched, as asked: E1 sixth-branch wording (Section 3 item), the AMM eq. (54) paragraph. The open 70 C direct-solve difference of 1.1e-5 is not in the manuscript text and was not added.
- Decision: the symbol eps = H0/s and the permittivity eps_ij share a letter. Not renamed (would change paper-1 notation); the notation table says so.

## Commit 3: novelty sentence

- Red Author TODO replaced. Sharma and Kumar 2025 (read in full): single Love-wave mode, thermoelastic layer, triangular irregularity, temperature not varied. Katter and Sahu 2026: only what the abstract says (plane-wave reflection and refraction at imperfect interfaces of thermally conducting piezoelectric and piezomagnetic media). "In the papers checked" the combination was not found. No priority claim; no claim for strain gradient, velocity plot or shape dependence.
- LaTeX comment after it: "% Katter and Sahu 2026: abstract only; full text not read; check before submission."
- Bib entries KatterSahu2026 and SharmaKumar2025 (titles from Crossref as recorded in docs/02 on paper2-lit-check). Full text of Katter and Sahu not sought.

## Commit 4: style pass

Light edit (writing-style skill, light mode; no style notes found in the repository): long sentences split, one idea each; no content, equation or number changed. British spelling kept (checked: no -ize forms). Arithmetic from stored files added where a result stood without steps.

Sentences changed most:
1. Abstract: coupled-mode sentence split in two.
2. Section 1: third question split; the model is described in two short sentences.
3. Section 2: list of fixed data split in two.
4. Section 3: definitions of J, mirror mode and H1 split; start values of the integration; moving-window sentence.
5. Section 4: Kubrusly benchmark case; direct-solve differences at 9.7 and 9.8.
6. Section 5: gap growth 0.5127/0.4510 = 1.137; partner loss 0.9089 - 0.7887 = 0.120 and incident gain 0.207 - 0.086 = 0.121; s(T) rule 9.707/1.1367 = 8.540 (ratio dk_over_dk20 in step1_flat.csv); increases 1.114/1.084 - 1, 1.150/1.084 - 1, 1.060/1.030 - 1, 1.096/1.030 - 1; recovery 0.8738 - 0.7887 = 0.085, 0.8738 - 0.8276 = 0.046, 0.9089 - 0.8738 = 0.035; falls with temperature 0.03513, 0.03553, 0.03530 (step5_coupled_mode.csv) and their difference 0.0004; 2.680/2.842 = 0.943, 1.342/1.402 = 0.957.
7. Section 6: coupled-mode conclusion item; numerical details of Appendix C.

## Checks (each push)

- latexmk build (in a copy, cloud TeX Live: texlive-latex-base/recommended/extra, fonts-recommended, science, publishers; not texlive-full): exit 0, no undefined references or citations. Pages: 17 after commit 1, 19 after commits 2-4 (new appendix, table row). Red TODO boxes: 1 after commits 1-2, 0 after commits 3-4.
- make_figs.py (SOURCE_DATE_EPOCH=1797574981) and make_tables.py rerun: table_modes, table_mat and derived_numbers.txt byte-identical; table_cm data rows identical, caption changed in commit 2 only ("first Born iteration").
- grep "radiat" in paper2/manuscript: 0. Akshaya and Wang 2023: 0.
- No build file and no main.pdf committed. Python packages were installed with pip at the versions pinned in wp4/requirements.txt.

## Spot-check list for the author

1. Fig. 1(b): all three minima inside r = 1.00-1.30.
2. Section 3, First Born iteration paragraph and Eq. envelope.
3. Appendix C (new): is the summary of paper-1 Appendix A faithful?
4. Table 1: permeability row and footnote a.
5. Notation table: Electric/Magnetic rows, a_n and eta rows.
6. Introduction: novelty paragraph and the Katter and Sahu comment.
7. Section 5: added arithmetic lines.
8. Section 6: upper-pair item (three modes 0.030-0.034, five modes 0.025-0.0304).

## Not done

- Katter and Sahu 2026 full text: not read, as instructed.
- No Overleaf build (author's step); no new computation; no COMSOL.
