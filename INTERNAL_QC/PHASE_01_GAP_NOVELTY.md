# PHASE_01_GAP_NOVELTY — Research problem, literature gap & novelty

Date: 2026-12-15
Baseline: commit a2b2cfac (frozen at Phase 00). Sources audited: `sec1_intro.tex`, `sec6_conclusions.tex`, abstract, `docs/01..05`, `docs/02_literature.md`, `refs.bib` (59 entries), `paper/verification/comparison_with_published_papers.md`, plus two targeted external literature searches (recorded in §4).

## 1. Research problem (as stated by the manuscript)

- Exact problem: compute the mode-resolved scattering (reflected/converted/radiated power of each trapped mode) of hybrid guided modes at a parabolic interface dip in an inclined-poled (45°) PZT-4 layer on a CoFe₂O₄ half-space, and organise the conversion efficiency around the lower-pair/upper-pair contrast.
- Importance: converting a guided mode without electrodes/masses; dependence of efficiency on width, frequency, profile shape and published material constants.
- Scope: 2D model, one profile family, depth 0.3h (except comparisons), two PZT-4 data sets, open surface condition (+ metallised sensitivity test). Explicitly stated.
- Research question: does conversion oscillate with dip width (interference), is the lower pair describable by two local modes while the upper pair needs a third, and how does the coupled-mode picture compare with the full 2D solution?
- Assessment: problem statement is precise and testable; scope matches the evidence produced. No vague or inflated problem framing found.

## 2. Literature map (as cited and as checked)

- Layered MEE dispersion (Liu2008, Ezzin2016, Du2007, Zhang2008, Calas2008, Chen2007, Kong2018, imperfect-bond group Jin2001/Liu2010/Nie2012/Akshaya2025): establishes the flat-guide, aligned-axis baseline. All treat dispersion, not scattering.
- Inclined poling/hybrid modes/avoided crossings: MaceManconi2012 for veering behaviour.
- Interface irregularity via perturbation of phase velocity (Chattopadhyay2008, Gupta2026AMM, Meghana2025EJMA/2025MAMS/2026SciRep): dispersion shifts only — the manuscript's distinction (no incident/outgoing mode separation → no conversion power) is accurate for this class.
- NDE mode-conversion literature (Castaings2002, Lowe1998, ChoRose1996, Cho2000, Marical2007, ElKettani2004, Kubrusly2019a/b, Pau2017, Bramhavar2011, Philippe2015, PagneuxMaurel2002/2006, Folguera1999, Charau2025/2026): all elastic plates/layers — the manuscript says so explicitly.
- Coupled-mode theory sources (Yariv1973, HausHuang1991, SnyderLove1983, Zener1932, Shevchenko2010): imported theory, correctly presented as borrowed, not as a contribution.
- Method sources (Gavric1995, Hayashi2003, Bartoli2006, PML refs, Keller1989, SEM refs): established ingredients, correctly presented as a combination.
- Verification benchmark: Liu2008 closed form (flat guide) + independent FEM (Gustafsson2020).
- Literature-verification status (docs/02_literature.md): DOIs checked per-record; some entries confirmed only by title/volume ("complete before submission" noted by the author), a few without DOI (Cho–Rose 1996, Komatitsch–Vilotte 1998), one article number unconfirmed (Stobbe 2019). → carried to Phase 9, not a novelty defect.

## 3. Gap and novelty classification

Gap claimed (intro, final paragraph of the NDE review): "The scattering of hybrid modes at a shaped interface between a piezoelectric layer and a piezomagnetic substrate has not been treated, to the extent of the literature examined here." Plus: whether/how conversion oscillates with width in such a guide and how it compares with the full 2D solution "is not known".

- Is the gap real? YES for the precise claim. No located work computes mode-resolved conversion powers of trapped hybrid modes at a shaped interface in a PE-layer/PM-substrate guide.
- Is it already addressed? No. Closest located works are (a) perturbation dispersion studies with irregularities, (b) bulk quasi-P reflection/refraction at corrugated PE/PM half-space interfaces (Rayleigh slope approximation — bulk waves, half-spaces, no guided-mode resolution), (c) seismological Love-wave scattering in irregular guides (classical, elastic, no multphysics), (d) elastic-plate NDE conversion studies.
- Novelty categories, honestly separated:
  - Genuinely new (within the niche): mode-resolved scattering results for this structure — conversion-vs-width oscillations, lower-pair/upper-pair contrast (two-mode vs three-mode organisation), detuned long-dip optimum with model ladder (0.999/0.991/0.971), edge-vs-interior decomposition and the inverse-square envelope with its validity domain, material-set dependence, surface-condition sensitivity of the operating point.
  - New physical insight: conversion concentrated at the dip edges for the isolated pair; interior dominance for the detuned upper pair; operating point specific to constants and surface condition.
  - NOT claimed as novel (correctly): coupled-mode theory, SEM, PML, modal radiation conditions, parabolic-irregularity idealisation, avoided-crossing theory.
  - Application claim: shaped interface as mode converter — presented as "could act as a converter" with conditions; appropriately hypothetical.

## 4. External stress-test of the novelty claim (two searches, 2026-12-15)

1. "mode conversion guided waves piezoelectric layer piezomagnetic substrate interface irregularity scattering" — located: Pang & Liu-type bulk-wave scattering at imperfect corrugated PE/PM interfaces ([PubMed record, 2021](https://pubmed.ncbi.nlm.nih.gov/34340512/)); dispersion studies of SH/Love waves in PE–PM bilayers with imperfect/nonlocal/strain-gradient interfaces ([ScienceDirect 2024](https://www.sciencedirect.com/science/article/abs/pii/S0263823124000570), [ScienceDirect 2025](https://www.sciencedirect.com/science/article/abs/pii/S0093641325000230)). None computes guided mode-resolved conversion at a shaped interface.
2. "Love wave scattering interface irregularity mode conversion efficiency layered structure" — located: classic seismological scattering literature (Aki & Larner 1970; Gregerson & Alsop 1976, "Mode Conversion of Love Waves at a Continental Margin"; Odom 1986 coupled-mode irregular waveguides; review [Levander 1990](https://link.springer.com/article/10.1007/BF00874356)) and perturbation dispersion papers with rectangular/chirped irregularities ([NSPS 2026](https://journal.nsps.org.ng/index.php/jnsps/article/download/3231/473)). All elastic or dispersion-only.

Conclusion: the gap statement survives the stress test. The seismological and bulk-wave scattering literatures are adjacent but do not perform mode-resolved conversion accounting in a layered multphysics guide. The manuscript's hedge ("to the extent of the literature examined here") already covers the residual risk.

## 5. Claims audit (intro/abstract/conclusions)

- No "first", "novel", "for the first time", "never before" constructions anywhere in the manuscript (grep-verified).
- Negative claims are hedged or scoped: "has not been treated, to the extent of the literature examined here"; "is not known" (scoped to this guide); "no measured conversion data … are available to the author".
- Abstract ends with "The values are predictions of the model for the stated data and surface condition." — correct calibration.
- Conclusions: local maxima explicitly "not global optima"; verification vs validation kept separate; limitations paragraph present (2D, damping, nominal permeability, surface condition, exterior field, one profile family, depth).
- Positioning quality: introduction organised by theme (dispersion → irregularity perturbation → NDE scattering → coupled mode → method → application), matching the adopted standard in comparison_with_published_papers.md. Contribution paragraph (final intro paragraph) states the pair-contrast organisation without inflation.

## 6. Repairs applied

NONE required. The presentation-polish rewrite already removed audit language and calibrated novelty. No vague gap, no exaggerated novelty, no unsupported "first" claim, no poor positioning defect was found that could be safely repaired — so per minimum-intervention rule, the manuscript is unchanged in Phase 01.

Optional author-level enhancements (NOT applied; recorded only):
- O-1: cite one bulk-wave corrugated-interface PE/PM scattering reference (e.g. the 2021 record above) in intro paragraph 2–3 to preempt a reviewer question; requires full bibliographic verification first (Phase 9).
- O-2: acknowledge the seismological Love-wave scattering-in-irregular-guides literature (Gregerson & Alsop 1976; Odom 1986) as conceptual precedent for coupled-mode treatment of irregular guides; same verification requirement.

## 7. Ledger / changelog / state

- VALUE_LEDGER: no new numerical values in this phase; all entries preserved unchanged.
- CHANGELOG: Phase 01 entry added (no manuscript change).
- Author decisions: none new; AD-001 (target journal) still governs Phase 9 scope.

## 8. Completion gate

- [x] Literature/gap/novelty findings saved (this file)
- [x] Manuscript corrections applied where safe — assessed, none needed (recorded §6)
- [x] VALUE_LEDGER preserved (no change required)
- [x] CHANGELOG updated
- [x] Project state updated; cumulative checkpoint created (CHECKPOINT_PHASE_01)

**PHASE 01 — COMPLETE. Next: Phase 02 (physical model & mathematical foundation).**
