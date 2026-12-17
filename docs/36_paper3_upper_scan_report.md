# Paper 3 — modified upper-pair scan: interruption report

17 December 2026. SEM only, set A; no independent FEM, COMSOL or experimental results.

## Approved plan and stop condition

The author's amended plan replaced the previous 0.5 spacing by a 1.0 spacing on the inclusive interval 20–100 in s/lambda0 (243 SEM cases), followed by the three highest distinct coarse peak brackets for each shape at 0.1 spacing, with local 0.5 spacing for any narrow bracket as specified in the preregistration. Frequency Omega = 6.9898826868350925, tracked b3 to b4 (M3 to M4), H0/h = 0.3, and scan mesh unchanged. Preregistration `docs/35e_upper_scan_modified_plan.md`, commit `106bbff1ce270d1e8a3e5f5251a471d4c23ea75b` (2026-12-17T11:03:08+05:30), precedes code `code/thermo_inclined/paper3/fairness_scan.py`, commit `a8858b90517e1d5c16087f4dfc5f127c3ba23f27`. The journal appends complete cases, flushes and fsyncs, refuses duplicate keys and skips existing keys on restart. Each shape/batch file is committed separately.

The execution environment entered reconnecting state during the batch-03 upload stage. As required, the computation orchestrator was stopped and **no additional SEM solves were started**. After reconnection, all three batch-03 CSVs were recovered directly from the files on disk, each with ten complete rows. The twelve committed files were then fetched from GitHub and their row counts checked. No numerical row was reconstructed from console output. No historical result was overwritten.

## Completed and missing cases

All files below are in `code/thermo_inclined/paper3/out/fairness_scan/`. The saved widths were independently enumerated by a read-only Python CSV inventory after the interruption; there were no repeated widths within any shape.

| Shape | Completed integer widths (inclusive) | Cases | Missing integer widths (inclusive) | Missing cases |
|---|---|---:|---|---:|
| Parabolic | 20–59 | 40 | 60–100 | 41 |
| Triangular | 20–59 | 40 | 60–100 | 41 |
| Elliptic | 20–59 | 40 | 60–100 | 41 |
| Total | |120| |123|

| Widths | Parabolic commit | Triangular commit | Elliptic commit |
|---|---|---|---|
|20–29|92fdcbc65ededefe470a5612e1a8fd2e1f871d6c|ed62adfccb8b40049c0d2cc57927fe5dcd88a03f|b028954f7c732f6bcce136da7e8a87f375450482|
|30–39|d92e624c3e8b3a28451d46511749c7f48642f516|31581f7408c7f43ab01f27086559d9815a0531e9|a74c1736cfbd7517397f3576a8259bde3931b36a|
|40–49|9c4ce9a21ace0c4e5dcec741879b541e534806bf|b9fbca1ff21d4668c55674b99df29906a71764a0|40717a450a16fe4e9ae8316a90e1b7b9cbb017d4|
|50–59|a0044f0cc64d2f88b1f37aa2b457aa5b6f5ebfe0|27725878bb48d62b32854f5e157a06fcd4d1fa03|d840db95e1167c8ad6ecf8fab34a57db91642ae4|

File pattern `grid_<shape>_00.csv` through `grid_<shape>_03.csv`. Batches 04–08 (all shapes) NOT RUN. All nine shape/peak bracket refinements NOT RUN; exact bracket widths and narrow-peak status cannot be determined until the complete grid is available. All four best-width depth checks (triangular and elliptic, Ls=3 and 4.5h) NOT RUN. No new depth result is implied.

## Partial comparison, not an optimisation

Read-only Python inventory on the actual saved CSVs computed the largest partner power in the sampled interval 20–59 only. The matched columns are historical SEM values read from `out/fairness/matched_summary.json` (docs/35), not recomputed in this run.

| Shape | Largest sampled T34 | Sampled width | Source | Historical equal-phase T34 | Historical equal-area T34 | Sampled value exceeds both? |
|---|---:|---:|---|---:|---:|---|
| Parabolic |0.9677080418011663|59|grid_parabolic_03.csv|0.970573135032595|0.970573135032595|No|
| Triangular |0.8737093169430676|49|grid_triangular_02.csv|0.18716861741991073|0.4520954572830101|Yes|
| Elliptic |0.8786254072588364|49|grid_elliptic_02.csv|0.6425352063646138|0.8572545850142498|Yes|

The sampled parabolic maximum lies at the **interruption boundary**, not an established peak. The two non-parabolic sampled values already exceed their respective matched comparison values in the stored SEM dataset; this establishes the existence of improved sampled widths at the same frequency/discretisation, not their best widths or a general ranking. The parabola was tuned for the historical frequency. The expected ranking of best-in-range values is not tested by these truncated data. All values are set-A local numerical results of one discretisation, not global optima.

## Claims table

| Claim | Status | Files |
|---|---|---|
| Partial grid at widths 20–59 for each shape available | Supported | Twelve grid CSVs above |
| Some sampled triangular and elliptic widths exceed their matched controls | Supported locally, historical controls | grid_triangular_02.csv, grid_elliptic_02.csv; out/fairness/matched_summary.json |
| Complete 20–100 best-width comparison and preregistered ranking | Not supported: incomplete | Remaining 123 grid cases, all refinements NOT RUN |
| Narrow peaks ruled out or resolved | Not supported | Requires full coarse grid and prescribed bracket checks |
| Best-width depth robustness and reciprocity | Not supported | Four best-depth runs NOT RUN |
| H2 universal edge/apex accuracy | Not supported; earlier failure unchanged | docs/31 (triangular intermediate-width preregistered test) |
| Independent validation, other material sets or definitive novelty | Not supported | No new evidence |

## Restart checklist (only on further author instruction)

Use the actual committed grid checkpoints; do not rerun completed cases. Run `fairness_scan.py grid --shape <shape> --batch <N>` for each of the three shapes and batches N=4,5,6,7,8. Commit each file after the batch. Then run `refine --shape <shape>` for all three shapes; commit each refinement CSV and best summary. Report narrow half-prominence cases and sample any required 0.5 local brackets before the 0.1 refinement. Finally run `depth-best` and commit the four-case journal and summary. Apply the same disconnect stop rule. See preregistration for details.

## Still unverified

- Missing grid widths 60–100 inclusive for all three shapes; all top-three bracket tests, narrow-peak diagnosis and refinements; all non-parabolic best-width depth cases.
- Full-range best-width ordering, position/value refinement, whether the parabolic best exceeds its controls, and robustness of best-width values.
- Independent FEM has not been run; it was expressly excluded from this task. No COMSOL or experimental results, and no true half-space accounting or general claim about power outside the trapped modes.
- Other material sets, frequency dependence, definitive novelty, and previous unresolved issues in docs/34–35. No manuscript text was prepared. No merge or submission.
