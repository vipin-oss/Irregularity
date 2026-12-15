# AUTHOR_DECISIONS — pending author input (record and continue independent work)

## AD-001 — Target journal not fixed — OPEN
- Issue: Phase 9 (journal compliance) needs a concrete target journal (class, page/word limits, reference style, declarations, highlights/graphical abstract requirements).
- Location: whole manuscript; `docs/20_manuscript_handoff.md` lists this as open.
- Why it matters: formatting and declaration compliance cannot be finalised without it.
- Evidence: `AGENTS.md` names candidate Q1 venues (Applied Mathematical Modelling; Eur. J. Mech. A/Solids; Int. J. Eng. Sci.; Mech. Adv. Mater. Struct.) but no selection is recorded.
- Options: (a) pick one candidate, (b) keep generic article class and defer.
- Info required: the journal name (and article type if not research paper).
- Independent work possible: all science/verification phases proceed regardless.

## AD-002 — Affiliation wording, competing-interest statement, 5-section structure — OPEN
- Issue: handoff lists these as author-facing open items.
- Location: title page / declarations / section structure.
- Why it matters: submission package completeness.
- Evidence: `docs/20_manuscript_handoff.md` ("Open for the author").
- Options: current draft uses a single affiliation line, no competing-interest text yet, 5-section structure with `article` class.
- Info required: author's preferred wording and decision on structure.

## AD-003 — Auditor collaborator access if repo is private — OPEN (author-side action)
- Issue: the reviewer/auditor may need read access to `vipin-oss/Irregularity`.
- Why it matters: external audit cannot open private links without collaborator permission.
- Evidence: user message; sandbox cannot verify repo visibility.
- Info required: confirmation that access was granted (or repo is public).

## AD-004 — Stage-1 legacy files in release source — OPEN (low priority)
- Issue: `paper/manuscript/main_stage1.tex`, `numbers.tex`, `Gupta_multimode_conversion_manuscript_stage1.pdf`, `cur.txt` are legacy/working files not used by the current `main.tex`, but they sit inside the manuscript folder (and possibly inside the Overleaf ZIP — verify in Phase 9/14).
- Why it matters: cleanliness of the submission source; risk that a journal copy-editor sees dead files.
- Evidence: `main.tex` has no `\input{numbers.tex}`; only `main_stage1.tex` uses the macros.
- Options: (a) leave untouched, (b) move to an archive subfolder, (c) remove from release ZIP only.
- Recommendation when resolved: remove from submission package, keep in git history.
- Status: not blocking any phase; decision requested before Phase 14 packaging.

## Resolved
(none yet)
