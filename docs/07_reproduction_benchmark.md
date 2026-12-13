# Reproduction benchmark: a Chinese paper to reproduce first

**Why:** the author wants to reproduce a well-documented paper before solving the new problem, so that the code and method are checked on known numbers first. The author prefers Chinese groups' papers because their results are usually easier to reproduce. The benchmark must be in the same field as AMM 2026 (SH/Love waves, layered piezo/flexo-magnetic structures, interface effects), not a new field.

**Main finding of the search (13 Dec 2026):** Chinese groups rarely treat irregular (parabolic, rectangular, corrugated) interfaces in SH/Love-wave problems. Irregular-interface SH papers are almost all from Indian groups. Chinese work uses flat interfaces, often imperfect (spring-type) or functionally graded. So the benchmark is reproduced on a flat interface, which is exactly the ε → 0 (H₀ → 0) limit of our parabolic model. The irregularity part is then checked against AMM 2026 itself.

## Shortlist (all DOIs checked on a publisher or institutional listing)

| # | Paper | Group | What it gives | Fit |
| --- | --- | --- | --- | --- |
| 1 | J.X. Liu, D.N. Fang, W.Y. Wei, X.F. Zhao, "Love waves in layered piezoelectric/piezomagnetic structures", *J. Sound Vib.* 315(1–2) (2008) 146–156. DOI [10.1016/j.jsv.2008.01.055](https://doi.org/10.1016/j.jsv.2008.01.055) | Beijing Inst. Tech. / Tsinghua / Shijiazhuang Tiedao | Explicit closed-form dispersion relations for several electric/magnetic surface conditions; phase and group velocity curves; standard material constants (PZT/CoFe₂O₄ type) | **Recommended first benchmark.** Closest to our piezomagnetic substrate, closed form, easy to code |
| 2 | G.Q. Nie, Z.J. An, J.X. Liu, X.Q. Fang, "Shear horizontal (SH) waves propagating in piezoelectric-piezomagnetic bilayer system with an imperfect interface", *Acta Mech.* (2013). DOI [10.1007/s00707-012-0680-6](https://doi.org/10.1007/s00707-012-0680-6) | Shijiazhuang Tiedao | Spring-type imperfect mechanical/electric/magnetic interface; dispersion curves vs interface parameter | **Second benchmark.** Checks the K_T, K_M (imperfect bond) part of the new problem |
| 3 | G.Q. Nie, J.X. Liu, M. Li, "Effect of an initial stress on SH-type guided waves propagating in a piezoelectric layer bonded on a piezomagnetic substrate", *CMC* 48(3) (2015) 133–145 (open access, Tech Science Press) | Shijiazhuang Tiedao | Table 1 of constants (PZT-5A, CoFe₂O₄); four surface conditions (so, ss, oo, os); figures only, determinant not written out | Back-up; open access PDF is easy to get |
| 4 | Y.Q. Kong, R.L. Tian, G.T. Xu, J.X. Liu, "Propagation behavior of SH waves in a piezomagnetic substrate with an orthorhombic piezoelectric layer", *Appl. Math. Mech. (Engl. Ed.)* 39(2) (2018) 207–218. DOI [10.1007/s10483-018-2295-6](https://doi.org/10.1007/s10483-018-2295-6) | Shijiazhuang Tiedao | Piezomagnetic substrate, open/shorted cases, constants tables | Back-up |
| 5 | W.J. Yang, X. Liang, S.P. Shen, "Love waves in layered flexoelectric structures", *Philos. Mag.* 97(33) (2017) 3186–3209. DOI [10.1080/14786435.2017.1378825](https://doi.org/10.1080/14786435.2017.1378825) | Xi'an Jiaotong | Strain-gradient (flexoelectric) Love waves; size-effect curves | Checks the strain-gradient part (electric analogue of flexomagnetic) |
| 6 | P. Li, F. Jin, "Excitation and propagation of shear horizontal waves in a piezoelectric layer imperfectly bonded to a metal or elastic substrate", *Acta Mech.* 226 (2015) 267–284. DOI [10.1007/s00707-014-1181-6](https://doi.org/10.1007/s00707-014-1181-6) | Xi'an Jiaotong | Imperfect interface; phase velocity, coupling factor | Optional check of imperfect-bond behaviour |

## Proposed plan

1. Reproduce paper 1 (flat, perfect bond, piezomagnetic substrate): get its dispersion curves to plotting accuracy.
2. Add the spring-type interface and reproduce paper 2.
3. Then build the new model; its limits must give paper 1/2 (flat interface) and AMM 2026 eq. (54) (parabolic, perfect bond).
4. Paper 5 is an optional check of the strain-gradient terms.

## Progress

- 2026-12-13: Author chose Liu et al. 2008 JSV first. Code in [`code/benchmark_liu2008`](../code/benchmark_liu2008/README.md): general determinant, passes the classical Love-wave check exactly; the PM-layer-on-PE curves follow the trend stated in Liu's abstract. Waiting for the PDF to compare figure by figure.
- 2026-12-13: PDF received from the author. Figs. 2, 4 and 5 reproduced within figure-reading accuracy using Table 1 and Eqs. (16)–(17). Three inconsistencies in the paper noted (CoFe2O4 c̄44 in Table 1; Fig. 2 start value; 'magnetically closed' vs B₂ = 0). Details in the code README.

## Needed from the author

PDF of paper 2 (Nie et al. 2013) when we move to the imperfect interface. Paper 1 received (kept outside the repo for copyright).

## Other ideas in the same field (not a new field)

- Flat-limit validation table: show that the new model gives paper 1/2 numbers when H₀ → 0 and AMM 2026 when K_T, K_M → ∞. Two independent validations make the paper stronger for a Q1 journal.
- The spring-type imperfect interface of paper 2 can be combined with the parabolic irregularity; no paper found does both for a flexomagnetic substrate.

## Not yet checked (possible extra benchmarks)

Acta Mech s00707-024-03940-z (flexomagnetic–piezomagnetic coupled waves); Acta Mech s00707-023-03644-w (Love waves in a layered piezomagnetic structure); J. Vib. Shock 2014 33(13) 183 (SH interface waves, imperfect FG PE/PM bimaterial, in Chinese).
