# Paper 2: references, introduction and lower number density (branch paper2-refs-style)

Date: 2026-12-19. Branch `paper2-refs-style`, from `paper2-temperature-draft` (bc1b7ca). Not merged, not submitted.
Commits: (1) references and introduction, (2) lower data density, (3) this file and the docs updates.
No new calculation, no SEM or FEM solve, no number, material constant or scientific claim changed.

## 1. Summary

- References: 23 before, 55 after (32 new, all checked at Crossref on 2026-12-19). Every key in refs.bib is cited.
- Introduction: about 720 words before, about 1390 words after (count by `paper2/programs/count_decimals.py`, running text only). Written as application, chain of literature, gap, present study, and a six-sentence paragraph on the sections. The sentences on Yu 2026, Anisimkin 2015, Zhao 2026, Sharma and Kumar 2025 and Katter and Sahu 2026, the sentence after them and the novelty sentence are kept word for word.
- Numbers moved from the text into three new tables (Tables tab:detune, tab:best, tab:cand), one summary table of checks (tab:checks) and three new appendices (worked example, details of the numerical checks, values read from the figures).
- Check build (cloud, latexmk): 38 pages, 0 undefined references or citations, 0 overfull boxes, 4 underfull boxes (as before), 0 TODO boxes. The draft at bc1b7ca built to 35 pages.

## 2. New references

How each was verified: WebFetch of `https://api.crossref.org/works/<DOI>` on 2026-12-19. For each, the Crossref title, first author and year match what is cited; volume and pages or article number taken from the record. The `relation` field was read for `update-to` and `updated-by`: none of the 32 has either (Gustafsson 2020 has only `has-review` and `references`). No retraction or correction notice was seen in any record.
Reading level: "abstract read" means the abstract in the Crossref record was read; "title and record only" means only the metadata. No new paper was read in full. The text says of each paper only what its title or abstract supports, at the level "X studied Y in Z", and attaches no novelty claim to it.

| # | Key | Reference | DOI | Read |
|---|---|---|---|---|
| 1 | Nan2008 | Nan et al., "Multiferroic magnetoelectric composites: Historical perspective, status, and future directions", J. Appl. Phys. 103 (2008) 031101 | 10.1063/1.2836410 | abstract read. |
| 2 | Lowe1998 | Lowe et al., "Defect detection in pipes using guided waves", Ultrasonics 36 (1998) 147-154 | 10.1016/S0041-624X(97)00038-3 | title and record only. |
| 3 | Mitra2016 | Mitra and Gopalakrishnan, "Guided wave based structural health monitoring: A review", Smart Mater. Struct. 25 (2016) 053001 | 10.1088/0964-1726/25/5/053001 | abstract read. |
| 4 | Bleustein1968 | Bleustein, "A new surface wave in piezoelectric materials", Appl. Phys. Lett. 13 (1968) 412-413 | 10.1063/1.1652495 | abstract read. |
| 5 | Liu2008 | Liu et al., "Love waves in layered piezoelectric/piezomagnetic structures", J. Sound Vib. 315 (2008) 146-156 | 10.1016/j.jsv.2008.01.055 | title and record only. |
| 6 | Nie2012 | Nie et al., "Shear horizontal (SH) waves propagating in piezoelectric-piezomagnetic bilayer system with an imperfect interface", Acta Mech. 223 (2012) 1999-2009 | 10.1007/s00707-012-0680-6 | title and record only. |
| 7 | Biot1956 | Biot, "Thermoelasticity and irreversible thermodynamics", J. Appl. Phys. 27 (1956) 240-253 | 10.1063/1.1722351 | abstract read. |
| 8 | LordShulman1967 | Lord and Shulman, "A generalized dynamical theory of thermoelasticity", J. Mech. Phys. Solids 15 (1967) 299-309 | 10.1016/0022-5096(67)90024-5 | title and record only. |
| 9 | GreenLindsay1972 | Green and Lindsay, "Thermoelasticity", J. Elasticity 2 (1972) 1-7 | 10.1007/BF00045689 | title and record only. |
| 10 | GreenNaghdi1993 | Green and Naghdi, "Thermoelasticity without energy dissipation", J. Elasticity 31 (1993) 189-208 | 10.1007/BF00044969 | title and record only. |
| 11 | Sabat2007 | Sabat et al., "Temperature dependence of the complete material coefficients matrix of soft and hard doped piezoelectric lead zirconate titanate ceramics", J. Appl. Phys. 101 (2007) 064111 | 10.1063/1.2560441 | abstract read. |
| 12 | LanzaDiScalea2008 | Lanza di Scalea and Salamone, "Temperature effects in ultrasonic Lamb wave structural health monitoring systems", J. Acoust. Soc. Am. 124 (2008) 161-174 | 10.1121/1.2932071 | abstract read. |
| 13 | Croxford2010 | Croxford et al., "Efficient temperature compensation strategies for guided wave structural health monitoring", Ultrasonics 50 (2010) 517-528 | 10.1016/j.ultras.2009.11.002 | title and record only. |
| 14 | Clarke2010 | Clarke et al., "Guided wave health monitoring of complex structures by sparse array systems: Influence of temperature changes on performance", J. Sound Vib. 329 (2010) 2306-2322 | 10.1016/j.jsv.2009.01.052 | title and record only. |
| 15 | PagneuxMaurel2002 | Pagneux and Maurel, "Lamb wave propagation in inhomogeneous elastic waveguides", Proc. R. Soc. Lond. A 458 (2002) 1913-1930 | 10.1098/rspa.2001.0950 | title and record only. |
| 16 | PagneuxMaurel2006 | Pagneux and Maurel, "Lamb wave propagation in elastic waveguides with variable thickness", Proc. R. Soc. A 462 (2006) 1315-1339 | 10.1098/rspa.2005.1612 | abstract read. |
| 17 | ElKettani2004 | El-Kettani et al., "Guided waves in a plate with linearly varying thickness: experimental and numerical results", Ultrasonics 42 (2004) 807-812 | 10.1016/j.ultras.2004.01.071 | title and record only. |
| 18 | Castaings2002 | Castaings et al., "Modal decomposition method for modeling the interaction of Lamb waves with cracks", J. Acoust. Soc. Am. 112 (2002) 2567-2582 | 10.1121/1.1500756 | abstract read. |
| 19 | Charau2025 | Charau et al., "Adiabatic Lamb modes in 3D tapered waveguides: Cut-off effects and ZGV resonances", Ultrasonics 155 (2025) 107733 | 10.1016/j.ultras.2025.107733 | title and record only. |
| 20 | Saini2024 | Saini and Kumar, "Analysis of Love waves in an initially stressed transversely isotropic porous layer over heterogeneous half space with parabolic irregularity", J. Vib. Eng. Technol. 12 (2024) 7373-7386 | 10.1007/s42417-024-01298-z | title and record only. |
| 21 | GuptaS2021 | Gupta et al., "Nonlocal stress analysis of an irregular FGFPM structure imperfectly bonded to fiber-reinforced substrate subjected to moving load", Soil Dyn. Earthq. Eng. 147 (2021) 106744 | 10.1016/j.soildyn.2021.106744 | title and record only. First author Shishir Gupta; not a self-citation. |
| 22 | Meghana2026AMM | Meghana et al., "Dynamic response of a loosely bonded viscoelastic/porous piezoelectric bilayer microplate to a frictional moving load over a parabolic discontinuity", Appl. Math. Model. 157 (2026) 116904 | 10.1016/j.apm.2026.116904 | title and record only. Self-citation, listed in docs/02. |
| 23 | Dutta2024 | Dutta et al., "Comparative analysis of double and single porosity effects on SH-wave induced vibrations in periodic porous lattices", Soil Dyn. Earthq. Eng. 186 (2024) 108919 | 10.1016/j.soildyn.2024.108919 | title and record only. Self-citation, listed in docs/02. |
| 24 | HausHuang1991 | Haus and Huang, "Coupled-mode theory", Proc. IEEE 79 (1991) 1505-1518 | 10.1109/5.104225 | title and record only. |
| 25 | MaceManconi2012 | Mace and Manconi, "Wave motion and dispersion phenomena: Veering, locking and strong coupling effects", J. Acoust. Soc. Am. 131 (2012) 1015-1028 | 10.1121/1.3672647 | abstract read. |
| 26 | Gavric1995 | Gavri'c, "Computation of propagative waves in free rail using a finite element technique", J. Sound Vib. 185 (1995) 531-543 | 10.1006/jsvi.1995.0398 | title and record only. |
| 27 | Bartoli2006 | Bartoli et al., "Modeling wave propagation in damped waveguides of arbitrary cross-section", J. Sound Vib. 295 (2006) 685-707 | 10.1016/j.jsv.2006.01.021 | title and record only. |
| 28 | Treyssede2014 | Treyss`ede et al., "Finite element computation of trapped and leaky elastic waves in open stratified waveguides", Wave Motion 51 (2014) 1093-1107 | 10.1016/j.wavemoti.2014.05.003 | title and record only. |
| 29 | Patera1984 | Patera, "A spectral element method for fluid dynamics: Laminar flow in a channel expansion", J. Comput. Phys. 54 (1984) 468-488 | 10.1016/0021-9991(84)90128-1 | title and record only. |
| 30 | Berenger1994 | Berenger, "A perfectly matched layer for the absorption of electromagnetic waves", J. Comput. Phys. 114 (1994) 185-200 | 10.1006/jcph.1994.1159 | title and record only. |
| 31 | CollinoTsogka2001 | Collino and Tsogka, "Application of the perfectly matched absorbing layer model to the linear elastodynamic problem in anisotropic heterogeneous media", Geophysics 66 (2001) 294-307 | 10.1190/1.1444908 | abstract read. |
| 32 | Gustafsson2020 | Gustafsson and McBain, "scikit-fem: A Python package for finite element assembly", J. Open Source Softw. 5 (2020) 2369 | 10.21105/joss.02369 | title and record only. Relation field: has-review and references only. |

Theme of each (as used in the introduction): application 1-3; layered piezoelectric/piezomagnetic waves 4-6; thermoelasticity and temperature 7-14; irregularity, mode conversion and scattering 15-23; methods 24-32 (coupled-mode theory, veering, SAFE, spectral elements, PML, scikit-fem). Self-citations 22 and 23 are the only ones added; both are listed in docs/02 and docs/01 and both DOIs were checked. No self-citation was invented.

Where cited outside the introduction (known methods only, no new technical claim):
- Section 2, absorbing layer: Berenger 1994, Collino and Tsogka 2001 (paper 1's code and figure call it a PML).
- Section 3: SAFE form of the eigenproblem (Gavric 1995, Bartoli et al. 2006), absorbing layer in SAFE (Treyssede et al. 2014), spectral elements (Patera 1984), coupled local-mode equations (Snyder and Love 1983, Haus and Huang 1991).
- Section 4: scikit-fem (Gustafsson and McBain 2020).
- Section 5: closest approach of two branches as in the veering of dispersion branches (Mace and Manconi 2012).

### Candidates not cited

| Candidate | Reason |
|---|---|
| Chen et al. 2007, Int. J. Solids Struct. (10.1016/j.ijsolstr.2006.06.003) | Crossref fetch failed; not verified |
| Demma et al. 2003, JASA (10.1121/1.1554697) | Crossref fetch failed; not verified |
| Sabat et al. 2007 under 10.1063/1.2560287 | Fetch failed; the correct DOI 10.1063/1.2560441 was found and is the one cited |
| Kong et al. 2018 (10.1007/s10483-018-2295-6) | Crossref year 2017 differs from the year in the paper-1 bib |
| Hrytsyna 2023 (10.1080/15376494.2022.2109782) | Crossref issued year 2022 against volume year 2023; ambiguous |
| Ezzin et al. 2016 | No DOI found |
| Wang 2023, Akshaya 2025 | Known bad DOIs (404); not used, and neither name occurs in the manuscript |

## 3. Numeric decimals per section, before and after

Script: `paper2/programs/count_decimals.py <manuscript dir>`. A decimal is a number with a decimal point (including forms such as 1.1e-5 and \num{}). dec(file): in the section's own .tex file, \input tables not counted (the count the author used); dec(all): with the \input tables; dec(text): running text only (no tables, displays or captions).

| Section | dec(file) before | after | dec(all) before | after | dec(text) before | after | words before | after |
|---|---|---|---|---|---|---|---|---|
| Abstract | 8 | 8 | 8 | 8 | 8 | 8 | 218 | 218 |
| 1 Introduction | 0 | 0 | 0 | 0 | 0 | 0 | 725 | 1389 |
| 2 Mathematical formulation | 78 | 78 | 122 | 122 | 29 | 29 | 1979 | 1988 |
| 3 Solution methodology | 205 | 36 | 205 | 36 | 123 | 34 | 3472 | 3170 |
| 4 Verification | 51 | 24 | 51 | 24 | 51 | 1 | 637 | 306 |
| 5 Numerical results and discussion | 279 | 38 | 514 | 415 | 261 | 38 | 1986 | 1621 |
| 6 Conclusions | 36 | 18 | 36 | 18 | 36 | 18 | 568 | 712 |
| App. Worked example (new) | - | 169 | - | 169 | - | 89 | - | 356 |
| App. Details of the numerical checks (new) | - | 51 | - | 51 | - | 51 | - | 529 |
| App. Values read from the figures (new) | - | 130 | - | 130 | - | 1 | - | 78 |
| Other appendices and declarations | 13 | 14 | 67 | 68 | 8 | 9 | 721 | 728 |
| Total | 670 | 566 | 1003 | 1041 | 516 | 278 | 10306 | 11095 |

The total with tables rises slightly because the numbers that left the text now stand in tables; no number was deleted.

## 4. Checks run before the push

- latexmk check build (outside the repository): 38 pages; 0 undefined references or citations; 0 overfull boxes (the draft had 0); 4 underfull boxes (the draft had 4); 0 TODO boxes. The build script's raw count of "TODO" is 2, both from the comment that defines the macro; `grep 'todo{'` without the definition finds 0.
- `paper2/programs/check_numbers_kept.py` (new): every distinct number of the old manuscript (bc1b7ca, 615 numbers) occurs in the new manuscript (text, tables, captions or appendices), directly or after rounding. Not found: 0. No old number had to be added to an appendix for this reason.
- `make_tables.py`: table_modes.tex and table_cm.tex byte-identical to before. New: table_detune.tex, table_best.tex, table_cand.tex (all from stored CSV files).
- `make_figs.py`: derived_numbers.txt unchanged; the PNG files unchanged; the figure PDFs differ only in their CreationDate (raster comparison identical), so the committed figures were left as they were.
- grep: "radiated", "Akshaya", "Wang2023" do not occur; none of Hence, Thus, Therefore, Overall, Notably, Importantly, pivotal, crucial in the new text.
- No build file and no manuscript PDF in any commit; nothing under code/thermo_inclined/temp_pilot/out/ touched.

## 5. Decisions taken

1. 32 new references rather than more: 55 in total is inside the 50-60 target, and every one was verified; more candidates were dropped than forced in.
2. Citation style kept as in main.tex (elsarticle-num, numbered and compressed).
3. Introduction: the original sentences on the five full-text papers, the "Neither of these studies" sentence and the novelty sentence are unchanged. The draft sentence "In these studies the irregularity enters the dispersion relation of a single mode" was removed, because some of the newly cited papers (moving-load and lattice studies) are not dispersion studies. The duplicate Chattopadhyay sentence was removed.
4. The sentence grouping three recent papers was split so that Dutta et al. 2024 is described by its title (periodic porous lattices), not as a layered structure.
5. Section 3: the worked example moved to a new appendix; one sentence in Section 3 refers to it. All equations and definitions stay in Section 3.
6. Section 4: one summary table (check, what was compared, size of the difference, which pair) and short text; the detailed paragraphs and the check figure moved to the appendix "Details of the numerical checks" (figure at 0.8 of the line width). The 70 C direct-solve difference 1.1e-5 is still not in the manuscript.
7. Section 5: each paragraph states the observation in words with at most two or three numbers; the rest is in Tables tab:detune (detuning at the paper-1 point), tab:best (best points and partner power at the eleven temperatures) and tab:cand (candidate re-tuning rules), and in the appendix "Values read from the figures" (table of figure values). Captions name variables, not numbers. In tab:cand the upper-pair r_x entries are in parentheses with a footnote that they are not ranked (as the old text said). The upper-pair difference +0.023 to +0.029 is still stated as unexplained.
8. Section 6: "The following conclusions are drawn from the research:" and ten items, each with at most two numbers; Limits unchanged; "Practical relevance" and "Future scope" paragraphs (4 sentences each) added after the items, using only statements that follow from the results; paper 3 is mentioned only as "other dip shapes".
9. Layout only, to keep the check build at 38 pages: references set in \small with zero extra item spacing (main.tex), and the table of figure values placed as a non-floating table. Figure numbers shift (the check figure is now in the appendix; the results figures are Figs 2-9).
10. matplotlib and scipy were installed on the cloud machine with pip for the make_figs.py check only.

## 6. Not done

- No new paper was read in full; 10 were read at abstract level and 22 at record level only.
- Page count 38 is at the top of the 33-38 target. The appendices hold the moved detail; shortening further would mean deleting content.
- Five candidate references could not be verified (table above) and were not cited.

## 7. Spot-check list for the author

The literature sentences most worth checking, because they rest on the title or record only:
1. Introduction, paragraph 2: Dutta et al. 2024 (self) and the grouping with Meghana 2025 and Gupta 2026.
2. Introduction, paragraph 3: Gupta S. et al. 2021 (irregular FGFPM structure, moving load) and Saini and Kumar 2024 (parabolic irregularity); Meghana et al. 2026 AMM (self, moving load over a parabolic discontinuity).
3. Introduction, paragraph 4: El-Kettani et al. 2004 (plate of linearly varying thickness, "experimentally and numerically") and Charau et al. 2025 (adiabatic Lamb modes in tapered waveguides).
4. Introduction, application and thermal paragraphs: Lowe et al. 1998, Croxford et al. 2010, Clarke et al. 2010 (temperature compensation in guided-wave monitoring).
5. Introduction, thermal paragraph: the sentence on the generalised thermoelasticity theories (Lord and Shulman, Green and Lindsay, Green and Naghdi).
6. Section 2: "a perfectly matched layer as in paper 1" (Berenger 1994; Collino and Tsogka 2001).
7. Liu et al. 2008 and Nie et al. 2012 (Love and SH waves in piezoelectric/piezomagnetic structures).
