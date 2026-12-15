# Internal comparison with the author's published papers (read from the PDFs in the author's Drive, 2026-12-15)
Sources actually read: (1) Gupta, Das, Marin, Almohsen, Dutta, *Appl. Math. Model.* 150 (2026) 116393 (AMM, 18 pp.); (2) Gupta, Vasiulla, Kumar, Yadav, Patel, *Finite Elem. Anal. Des.* 264 (2027) 104695 (FEAD, 23 pp.). Counts come from `pdftotext` and are approximate (±3 %). The earlier Drive files `Paper11_HFF_FINAL5.pdf`, `Chapter_Final.pdf`, `Multimodal_Frequency_Phase_Velocity_Spectrum` and others were seen in the listing but not used here. I did not read other published papers in this pass.

| item | AMM 2026 | FEAD 2027 | current draft (6a12605) |
|---|---|---|---|
| pages (journal layout) | 18 | 23 | 17 (own `article` layout) |
| words incl. references (pdftotext) | ~10 800 | ~10 900 | ~8 000 |
| words excluding references | ~9 600 | ~9 300 | ~7 000 |
| abstract | ~170 words, one paragraph, 8 keywords | ~150 words, one paragraph, 8 keywords | ~190 words, 6 keywords |
| introduction | ~1 460 words (≈2.3 pp.), organised by theme | ~1 340 words | ~900 words |
| sections | 8 + Appendix A | 9, with 2.1–8.6 subsections | 5, 6 subsections in results |
| formulation | 3 sections (~1 250 words) with constitutive laws spelt out | 4 sections (~4 100 words incl. kinematics, constitutive, variational, discretisation) | ~1 400 words, compact |
| verification | "particular cases and validation" (3 cases) | full Section 7 (~1 450 words, 5 subsections, tables) | ~250 words |
| results | 7.1–7.8, ~310 words per paragraph block, one subsection per parameter | 8.1–8.6, ~1 370 words | ~1 900 words |
| conclusions | ~465 words: 2-sentence summary + 7 bold-lead bullets + closing paragraph | ~460 words: 2-sentence summary, 6 numbered quantitative findings, limitations paragraph | ~230 words |
| displayed equations (max number) | 59 (+ appendix) | 97 | 14 |
| figures / panels | 9 figures, 2 panels each (18 panels) | 8 figures, 3–6 panels each (~33 panels) | 14 figures, ~50 panels |
| tables | 0 (values in text) | 7 | 2 |
| references | 44 | 60 | 34 |
| figure style | line plots in Mathematica style, 2 panels, annotated curve labels, dashed/dotted/solid; one wide column width | Python/matplotlib: log-log convergence with reference slopes, sensitivity heat-map, 2D field maps on deformed meshes with shared colour bars, markers + dashed reference lines; legends inside panels | consistent STIX font, navy/brick/sage/ochre |
| fonts | Charis SIL + STIX Math (Elsevier template) | Charis SIL + STIX Math | Nimbus Roman |
| captions | one line; panel list "(a) … and (b) …" | one to two lines, with fixed parameters in text | 1–2 lines |

## Characteristics of the writing (own observations, not copied)
- Section openers go straight to what is plotted ("Fig. 3 presents …"), then describe each panel, then a short physical reading paragraph. Sentences are of medium length; passive and "the results reveal / indicate" constructions are common.
- AMM subsections are per parameter; discussion of each runs 2–3 paragraphs: description, then physical reasoning. FEAD discusses each result with specific numbers and ends each subsection with what the result means for the formulation.
- FEAD states limitations plainly at the end of the conclusions (illustrative coefficients, no external comparison, no claim of global stability). This is the model for the present paper's limitations paragraph.
- Equations: numbered consecutively, defined symbols immediately after, derivations spelled out step by step; FEAD gives each configuration, constitutive, variational and discrete step its own subsection.

## Standard adopted for the revised manuscript
- Length about 9 500–10 500 words without references, ≈ 20–24 pages in a single-column journal layout; introduction ≈ 1 300–1 500 words in 6–7 themed paragraphs; abstract ≈ 170–200 words.
- Six main sections as the author proposed (Introduction, Mathematical formulation, Solution methodology, Numerical verification, Results and discussion, Conclusions) plus appendices for the modal projection, the asymptotic estimate and the independent program.
- About 45–60 displayed equations; 2–3 tables (materials, verification, optima); figures at 2–6 panels, count set by content (expected 11–13 non-geometry), vector PDF.
- References: 50–60 only where genuinely relevant and verified. Limit to the literature actually checked; the count will be stated honestly if lower.
- Conclusions: short model/summary paragraph, six numbered findings, limitations paragraph (as in FEAD), brief outlook.
