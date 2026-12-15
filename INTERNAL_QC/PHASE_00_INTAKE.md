# PHASE_00_INTAKE — Evidence Mapping & Baseline Freeze

Date: 2026-12-15
Project: Gupta multimode-conversion manuscript (Q1 SCI target)
Executed on branch `arena/51668165-irregularity` (fast-forwarded to `a2b2cfac09fbdd3b795306029f95350671e756d1`, the exact commit supplied by the author).

## 1. Mode determination

**M3 — FULL PACKAGE** with an **M4 delta overlay**.

Available: manuscript PDF, full LaTeX source (.tex/.bib/.bbl), 16 figure files (PDF+PNG), raw data (`paper/data/`, 51 files), executable check programs (`paper/programs/`, 30 files), verification records (`paper/verification/`), release ZIPs, prior technical baseline `0ef39c6` (delta = 10 commits, 37 files, +218/−83 lines).

Not available: LaTeX toolchain in the sandbox (see §5), experimental data (none exists for this structure — stated in Sec. 4), journal submission instructions for a fixed journal (author decision AD-001).

## 2. Evidence inventory (what was supplied)

| Evidence | Location | Status |
|---|---|---|
| Manuscript PDF (authoritative release) | `paper/manuscript/Gupta_multimode_conversion_manuscript.pdf` | present; sha256 matches `paper/MANIFEST.sha256` |
| Supplement PDF | `paper/manuscript/Gupta_multimode_conversion_supplement.pdf` | present; manifest OK |
| LaTeX sources | `paper/manuscript/main.tex` + `sec1..sec6` + `supplement.tex` + 8 `table_*.tex` + `refs.bib` + `main.bbl` | present |
| Stage-1 legacy sources | `main_stage1.tex`, `numbers.tex`, `Gupta_multimode_conversion_manuscript_stage1.pdf` | present; NOT used by current `main.tex` (see §6, AD-004) |
| Figures | `paper/figures/` — fig01–fig14, fig16, fig17 (PDF+PNG each) + `figure_register.md` | present; register table covers 14 of 16 files (F-2) |
| Raw data | `paper/data/` — 17 JSON, 11 NPZ, CSV/LOG/TXT (51 files, 1.4 MB) | present |
| Check/figure programs | `paper/programs/` — chk1..chk17, figdata*, make_figs, make_tables, verify_numbers.py, run_maps.sh (30 files, 161 KB) | present |
| Prior audit/verification records | `paper/verification/` (6 docs) | present; baseline evidence, not manuscript content |
| Release ZIPs | `paper/Overleaf_submission_source.zip`, `paper/Reproducibility_package.zip` | present; manifest OK (4/4) |
| Change/audit record (private) | `paper/verification/presentation_polish.md` | present; explicitly private, must not enter manuscript |
| Literature/gap documentation | `docs/01..20`, root `references.bib` | present |
| Upstream WP code | `code/thermo_inclined/wp1..wp5_closure` (11 MB) | present (provenance for paper programs) |
| Journal instructions | — | MISSING → AD-001 |
| Experimental/commercial benchmark | — | NOT AVAILABLE by nature (no measured conversion data; stated in Sec. 4) |

## 3. Authoritative sources (baseline freeze)

| Role | Authoritative source | Freeze |
|---|---|---|
| Manuscript (text) | `paper/manuscript/*.tex` at commit `a2b2cfac09fbdd3b795306029f95350671e756d1` | git-frozen |
| Compiled release PDFs | the two PDFs named in `paper/MANIFEST.sha256` (verified `sha256sum -c`: 4/4 OK; `main.pdf` byte-identical to named manuscript PDF; `supplement.pdf` byte-identical to named supplement) | manifest-frozen |
| Bibliography | `paper/manuscript/refs.bib` (+ compiled `main.bbl`) | git-frozen |
| Figures (binaries) | `paper/figures/*.pdf` (print masters); PNG are previews | git-frozen |
| Numerical evidence | `paper/data/**` | git-frozen |
| Number-recheck code | `paper/programs/verify_numbers.py` (14 assertions, stdlib only) | git-frozen; intake run: 14/14 OK |
| Figure provenance | `paper/figures/figure_register.md` | git-frozen |
| Prior technical baseline (delta base) | commit `0ef39c6316328e501b3796f89754f2c23191de07` (`q1-manuscript-revision`) | git-frozen; compare view: `0ef39c6...a2b2cfa` |
| Project history/decisions | `README.md`, `AGENTS.md`, `docs/20_manuscript_handoff.md`, `docs/06_next_steps.md` | git-frozen |

Not authoritative (do not treat as current): `main_stage1.tex`, `numbers.tex`, stage-1 PDF, `cur.txt` (working dump), any `paper/verification/*` prose (internal records).

## 4. Baseline freeze results

- Working branch `arena/51668165-irregularity` fast-forwarded to `a2b2cfac…` (== origin/q1-presentation-polish). No local modifications before intake.
- `paper/MANIFEST.sha256`: 4/4 artifacts verify.
- Full sha256 of every file under `paper/`, `code/`, `docs/` recorded in checkpoint `01_BASELINE/ALL_FILES.sha256`.
- Intake smoke run: `python3 paper/programs/verify_numbers.py` → exit 0, all 14 rows OK (raw JSON vs quoted manuscript values).
- `VALUE_LEDGER.csv` created (60 entries seeded from abstract, tables, numbers-bearing text, and raw JSON).

## 5. Computational environment

| Tool | Status | Consequence |
|---|---|---|
| Python 3.11.2 | present | check programs runnable |
| `verify_numbers.py` (stdlib) | runs, 14/14 OK | headline-number recheck possible now |
| numpy / scipy / matplotlib | NOT installed | figure/table regeneration needs `pip install` (pypi reachable — planned when Phase 7/10 requires regeneration) |
| pdflatex / bibtex / tectonic | NOT installed | Phase 14 compilation blocker; plan: static `tectonic` binary from GitHub releases (github.com reachable) or pip-installable TeX route; to be executed in Phase 14 at latest |
| pdfinfo/pdftotext | NOT installed | page-count/text-extraction checks deferred (pypdf via pip if needed) |

## 6. Initial findings (carried into later phases)

- **F-1 (mode/structure):** current `main.tex` does NOT input `numbers.tex`; macros (`\Ttwelve`, `\maptext`, …) are used only by legacy `main_stage1.tex`. Current sections carry values inline. No compile risk from this, but stage-1 files are dead weight in the release source (AD-004).
- **F-2 (figures):** `figure_register.md` table has 14 rows; 16 figure file pairs exist (`fig16_longmap`, `fig17_edge_phase` not tabulated). Reconcile in Phase 7.
- **F-3 (references):** `refs.bib` contains 59 entries; README/handoff claim "57 refs". Reconcile in Phase 9 (do not delete silently).
- **F-4 (environment):** no LaTeX toolchain — must be solved before Phase 14 (plan recorded in §5).
- **F-5 (private records):** `paper/verification/presentation_polish.md` and all `INTERNAL_QC/*` are internal; audit language must stay out of the manuscript (Phase 11/13 checks).
- **F-6 (prior open author items, from `docs/20_manuscript_handoff.md`):** target journal, affiliation wording, competing-interest statement, 5-section structure question → AD-001/AD-002.
- **F-7 (auditor access):** if the GitHub repo is private, the auditor needs collaborator access — author-side action, AD-003.

## 7. Completion gate

- [x] Evidence map exists (§2)
- [x] Authoritative sources identified (§3)
- [x] Baseline frozen (§4) — git commit + sha256 manifests
- [x] VALUE_LEDGER created (`INTERNAL_QC/VALUE_LEDGER.csv`, 60 entries)
- [x] Missing evidence identified (§1, §5, F-1..F-7)
- [x] Project state written (`00_STATE/PROJECT_STATE.md` in checkpoint)
- [x] Cumulative checkpoint created (`checkpoints/Gupta_multimode_conversion_CHECKPOINT_PHASE_00.zip`)

**PHASE 00 — COMPLETE. Next: Phase 1 (literature gap & novelty).**
