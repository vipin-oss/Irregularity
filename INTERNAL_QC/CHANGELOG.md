# CHANGELOG — cumulative (one file, every meaningful change)

Format: phase | location | change | reason | evidence

## Phase 00 (2026-12-15) — baseline freeze, no manuscript edits
- 00 | branch `arena/51668165-irregularity` | fast-forwarded 0ac54fb -> a2b2cfac (== origin/q1-presentation-polish) | author supplied a2b2cfac as the exact audit baseline; ff preserves history | user message + `git ls-remote`
- 00 | `INTERNAL_QC/*` | created VALUE_LEDGER.csv (60 entries), this changelog, AUTHOR_DECISIONS.md, REVIEWER_QA.md, VOICE_CHANGES.md, PHASE_00_INTAKE.md | checkpoint system bootstrap per master prompt §32 | —
- 00 | `checkpoints/Gupta_multimode_conversion_CHECKPOINT_PHASE_00.zip` | created cumulative Phase-00 checkpoint | persistence/resumability | —
- 00 | `README.md` | added one status-table row for the phased audit (Phase 00) | AGENTS.md requires status-table updates when a step finishes | —
- 00 | `docs/06_next_steps.md` | appended dated decision-log entry for the Phase 00 baseline freeze | AGENTS.md requires dated decision-log entries | —
- 00 | (no manuscript/source/figure/data file modified) | — | baseline frozen before any intervention | working tree clean at intake

No scientific or textual changes to the manuscript have been made in Phase 00.

## Phase 01 (2026-12-15) — gap & novelty audit, no manuscript edits
- 01 | `INTERNAL_QC/PHASE_01_GAP_NOVELTY.md` | created phase report (problem/gap/novelty classification, claims audit, two external stress-test searches) | phase output | —
- 01 | (no manuscript/source/figure/data file modified) | — | positioning already calibrated at baseline; no safe repair needed (report §6) | grep-verified: no "first/novel" claims; hedges intact
- 01 | `README.md` | audit status row updated to Phase 01 | AGENTS.md status-table rule | —
