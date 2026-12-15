# AUTHOR_DECISIONS — pending author input (record and continue independent work)

## AD-001 — Target journal not fixed — OPEN
- Issue: Phase 9 (journal compliance) needs a concrete target journal (class, page/word limits, reference style, declarations, highlights/graphical abstract requirements).
- Location: whole manuscript; `docs/20_manuscript_handoff.md` lists this as open.
- Why it matters: formatting and declaration compliance cannot be finalised without it.
- Evidence: `AGENTS.md` names candidate Q1 venues (Applied Mathematical Modelling; Eur. J. Mech. A/Solids; Int. J. Eng. Sci.; Mech. Adv. Mater. Struct.) but no selection is recorded.
- Options: (a) pick one candidate, (b) keep generic article class and defer.
- Info required: the journal name (and article type if not research paper).
- Independent work possible: all science/verification phases proceed regardless.

## AD-002 — Title-page affiliation wording and 5-section structure — OPEN (corrected 2026-12-15)
- Superseded by the correctness audit of `a2b2cfac` (`INTERNAL_QC/CORRECTNESS_AUDIT.md`): the earlier
  version of this entry claimed "no competing-interest text yet" — **wrong**. `sec6_conclusions.tex`
  already contains `\section*{Declaration of competing interest}` (line 13) and
  `\section*{Data availability}` (line 16), both present in the audited commit.
- Remaining genuine open items (carried over from the original handoff): single affiliation line on
  the title page, and the decision to keep the 5-section structure with the `article` class.
- Evidence: `docs/20_manuscript_handoff.md` ("Open for the author"); audit §2.4.
- Info required: author's preferred affiliation wording and structure decision.
- Independent work possible: unchanged — all science/verification phases proceed regardless.

## AD-003 — Author adjudication of audit findings F-01…F-11 / U-01…U-06 — OPEN (replaced 2026-12-15)
- The earlier AD-003 (auditor collaborator access) is dropped as not a manuscript issue; git
  transport worked for the auditor, so no access action is pending.
- New content: `INTERNAL_QC/CORRECTNESS_AUDIT.md` (read-only audit of `a2b2cfac`) lists
  11 inconsistencies/minors and 6 unsupported claims. For each, the author must either correct the
  text or supply the missing stored data. Priority order:
  1. F-01 — "MAC stays above 0.9999" vs stored stepwise MACs 0.9917–0.9989 (and sec5's own 0.991).
  2. F-02/F-03 — model-error bounds 3×10⁻³ / 0.004 exceeded by ~4 % (max 0.00312 @ s=16.5, 0.00417 @ s=42.5).
  3. F-04 — second-pair radiated bound 0.05 exceeded at s=13, r=0.90 (0.0664; Fig. 14d shows it).
  4. F-05 — white-edge label Ω/Ω0 = 0.896 vs stored bracket (0.889, 0.892].
  5. F-06 — "0.8498 at s=6.75" (actual 0.849403; 0.8498 is the max at s=6.663).
  6. U-01/U-02/U-03/U-04/U-05/U-06 — missing raw outputs (metallised wavenumbers, 3×3 grid,
     ablation variants, x12-TC20 @6.75, first-maximum offset, coarse-mesh radiated).
  7. F-07…F-11 — rounding/position minors (table_S3 1.0e-12 vs 8.65e-13; 11.7 vs 11.6; map edge
     max; "0.23"/"0.06" ranges; 6.7 vs 6.75).
- Info required: one decision per finding (correct text vs supply data). The auditor made no
  manuscript edits; findings are evidence-backed and reproducible from the listed files.

## AD-004 — Stage-1 legacy files in release source — OPEN (low priority)
- Issue: `paper/manuscript/main_stage1.tex`, `numbers.tex`, `Gupta_multimode_conversion_manuscript_stage1.pdf`, `cur.txt` are legacy/working files not used by the current `main.tex`, but they sit inside the manuscript folder (and possibly inside the Overleaf ZIP — verify in Phase 9/14).
- Why it matters: cleanliness of the submission source; risk that a journal copy-editor sees dead files.
- Evidence: `main.tex` has no `\input{numbers.tex}`; only `main_stage1.tex` uses the macros.
- Options: (a) leave untouched, (b) move to an archive subfolder, (c) remove from release ZIP only.
- Recommendation when resolved: remove from submission package, keep in git history.
- Status: not blocking any phase; decision requested before Phase 14 packaging.

## Resolved
(none yet)
