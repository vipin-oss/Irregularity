# Paper 3 — SEM completion report

17 December 2026 (IST), branch `paper3-completion` from `14d8efac0c9e0ee41a87d5ce59101f3fe5592e73`. All new scattering evidence is SEM only, set A. The independent FEM was explicitly excluded; no attempt was made to install or run it. No COMSOL results, experiments, global optima or independent accuracy are claimed.

## Preregistration, checkpointing and execution status

- `docs/33a_paper3_completion_predictions.md`: `f484b23e99f0617564178e03d922e49b6020e216`, before `completion.py` (`e7b45890a052d4ea454b00e4663a221fa9579bb4`).
- `docs/33b_upper_reciprocity_prediction.md`: `8119f46d4ec91bfe9cb3acb33aa79e45c0c95048`, before `upper_reciprocity_depth.py` (`f1d865213717317e870f0febbe04f55ef80461f5`).
- Both prediction commits include their IST timestamps. Each completed solve writes one CSV row through Journal.add, flushes it, calls os.fsync, closes the file and verifies that the row can be read back. On restart the journal reloads existing rows and skips their keys; duplicate/incomplete records are rejected. Final summaries are created separately and not overwritten. Inherited files are not written.
- The upper and supplementary reciprocity batches finished and actual files were read from disk and committed immediately. The wide and depth batches started, but the local Windows execution environment disconnected before their final files could be read and committed. Reconnection timed out; no execution environment is now available. In contrast to the previous turn, **no numerical result has been transcribed from the console**. Console progress messages confirmed saved keys, not committed data. The new wide and depth datasets remain unavailable and all their quantitative comparisons are unverified. Their journal files may be recoverable on reconnect; rerun the same command then, which skips completed on-disk rows. Do not rerun saved cases or use the older console records as new output.

Output paths below, unless specified, are relative to `code/thermo_inclined/paper3/out/completion/`.

## 1. Wide elliptic sensitivity (incomplete)

Planned nine new cases: grade 4, grade 8 and p=6/grade 6 at each of 60, 80, 100. Previous five transcribed rows are historical only. The new script compares the disk-generated result against the grade-6 p=5 reference in `out/independent_followup/wide_ranking.csv` with absolute tolerance 0.005, recalculates complete rankings against the stored parabolic and triangular powers, and computes differences from each of the five previous console rows where present.

The checkpoint messages before disconnection indicated saved rows for the three variations at 60 and 80, and grade 4 and grade 8 at 100. The last p=6/grade-6 case at 100 is not confirmed finished. **All nine new numerical rows remain unverified on disk from this turn and unavailable for commit**; no values are reported. This is not a numerical failure of the hypothesis. The criterion and the hypothesis cannot be evaluated for the complete set. No claim that the three rankings survive every variation is made.

## 2. Upper-pair SEM comparison (complete)

Preregistered tentative ordering was parabolic > elliptic > triangular; the expectation was weak because maximum depth was the same but phase and shape coupling differed. Lower-pair amplitude integral is not transferable without new local upper-pair modes, and an undepleted first-order approximation is particularly unsuitable for strong conversion.

At the exact stored x34_CLEVITE_long operating point (Omega = 6.9898826868350925, s/lambda0 = 58.59023385770698), all three SEM runs completed. The parabolic control passed, with absolute difference 3.4029445928e-12 from the historical Paper 1 value. All cases have unique tracked mode labels. The ellipse uses grade 6.

| Shape | b3 to b4 partner power | Maximum absolute transmission reciprocity discrepancy |
|---|---:|---:|
| Parabolic | 0.970573135032595 | 2.1619164942e-4 |
| Triangular | 0.3548913237343653 | 7.9050756627e-5 |
| Elliptic | 0.0005154484373387009 | 1.1989864254e-6 |

Actual ranking **parabolic > triangular > elliptic**; tentative prediction is **not supported** at this point. Absolute differences: parabolic–triangular 0.6156818113, parabolic–elliptic 0.9700576866, triangular–elliptic 0.3543758753. Sources: disk-generated `upper.csv` (`ff0ec50a45e47fa944d2d9a5add3579d5db592ee`), `upper_summary.json` (`12445f1915a59eb1b4c19dd836ba8bcf5bc28d96`). The common width was chosen for the parabolic long dip; this does not compare separately optimised upper-pair shapes or establish their general ranking. There is no new upper-pair phase/area match or coupled-mode calculation.

### Reciprocity definition and diagnostic

In `code/thermo_inclined/wp4/core.py`, function solve, T=abs(t)**2 after the code's flux normalisation and reference-plane phase correction; `rec = np.abs(T - T.T).max()`. Thus delta_rec=max over all selected forward trapped channels m,n of |T_mn-T_nm|, a dimensionless absolute discrepancy in transmission powers (not complex amplitude error, reflected-power error, or a relative percentage). New completion.py also stores T_matrix, pair attaining the maximum, partner-specific discrepancy and maximum with b4 omitted. The parabolic and triangular maxima are b4–b3; elliptic maximum is b4–b1. Excluding b4 gives 4.2543927409e-10, 2.1720870033e-9 and 9.0751449975e-11 respectively. Thus the discrepancy is concentrated in channels involving b4, not uniformly distributed. Lower-pair fixed-mesh results were of order 1e-9, and the deeper-domain lower-pair values reach order 1e-6 for the newly admitted branch (see `out/sensitivity_followup/depth_pilot.csv`, `extrema_sensitivity.csv`, docs/30 and docs/32). The upper long-dip value is larger.

Paper 1, `paper/manuscript/sec4_verification.tex`, subsection Energy balance and reciprocity, explicitly reports |T_mn-T_nm| at most 8e-6 in short width scans, below 1e-7 in its coupled-mode comparison scans, **2e-4** for the long dip with standard depth, and **1.2e-5** at Ls=4.5h. These are historical manuscript values, not fresh independent tests. It attributes the trend to substrate truncation sensitivity.

For a new preregistered SEM parabolic diagnostic at Ls=4.5h, Lp=3h, nS=6, nP=5 (other parameters fixed), maximum discrepancy reduces to 4.1309139653e-7, and partner power is 0.9711087415, absolute change 0.0005356065. Both preregistered thresholds pass. b4 k changes from 6.1726590865 - 4.2583647052e-6 i at 3h to 6.1726538260 - 2.9504298490e-8 i at 4.5h. Source: `upper_reciprocity_depth.csv` (`c3d14c1192c0af958e25e3f9e7587c877d7d9da7`). The modified PML element count makes this not an exact recreation of the Paper 1 refinement. This result supports the truncation sensitivity interpretation and localises the main discrepancy to b4; it does not uniquely prove the mechanism behind every residual. The standard-depth 2.2e-4 discrepancy is a **warning for quantitative long-dip results**, though the pilot ordering has much larger separations and is not contradicted by this single diagnostic. A reciprocity residual is not a rigorous bound on the errors of either power. Upper triangular and elliptic deeper-domain and p/mesh checks remain outstanding.

## 3. Power outside the trapped modes (new width tests incomplete)

Recomputed using the committed parent `out/sensitivity_followup/depth_pilot.csv` blob c2cbc0bd903ddc51e68111e4ee3a33e7af3872c4 and the ratio (T_b1,b3+R_b1,b3 at 12h) / (power outside selected trapped modes at 3h). Post-processing was executed directly against the committed file and its generated JSON written through the GitHub contents API. No new solve is implied.

| Shape | Power outside at 3h | Power in b3 at 12h | Ratio | Power outside at 12h |
|---|---:|---:|---:|---:|
| Parabolic | 0.0081608800 | 0.0046600470 | 0.5710226095 | 0.0035008332 |
| Triangular | 0.0028352146 | 0.0008701722 | 0.3069158066 | 0.0019649801 |
| Elliptic | 0.0127888191 | 0.0069323101 | 0.5420602178 | 0.0058565454 |

Source: `recomputed_depth_9_915.json` (`77622b422b35134d888410b8a4d37d9a4968e59e`). This confirms the arithmetic from the prior dataset. A material contribution of the fourth branch at this width is supported; no causal attribution of the remaining deficit is made.

For the two new widths, preregistration predicted all six shape/width pairs would change partner power by <0.005 and each would have a b3 share >10% at 12h relative to the 3h deficit. The actual new depth CSV could not be retrieved after environment disconnection. Checkpoint messages confirmed the shallow cases for both widths and deep parabolic/triangular at width 4 saved locally, but the on-disk data and later deep cases were not accessible. All six comparisons are therefore unverified (not reportable and not classified as pass or fail).

| Width | Shape | 3h run | 12h run | Comparison |
|---:|---|---|---|---|
| 4 | Parabolic | checkpoint reported, file inaccessible | checkpoint reported, file inaccessible | unverified |
| 4 | Triangular | checkpoint reported, file inaccessible | checkpoint reported, file inaccessible | unverified |
| 4 | Elliptic | checkpoint reported, file inaccessible | not confirmed finished | unverified |
| 24 | Parabolic | checkpoint reported, file inaccessible | not confirmed finished | unverified |
| 24 | Triangular | checkpoint reported, file inaccessible | not confirmed finished | unverified |
| 24 | Elliptic | checkpoint reported, file inaccessible | not confirmed finished | unverified |

Do not claim the new width tests were completed or quote numbers from the console. The unconfirmed cases are treated as NOT RUN for reporting unless a valid row is recovered from disk. No true half-space calculation has been made.

## 4. Literature

`docs/02_literature.md`, commit `a99649000e4fc54b2f80e2642443b5f245e120e2`, gives exact observed access levels for the five previously indexed Elsevier entries and available older listing entries. Publisher previews now opened for the five; abstracts/metadata and sometimes introductory excerpts were seen, not full articles. Stobbe article number verified as 15216 (publisher indexed record). Negi–Singh candidate 10.1121/1.5102165 and Demma–Cawley–Lowe candidate 10.1121/1.1554694 remain UNCHECKED at Crossref/original publisher despite renewed attempts; do not use as references yet. The previous judgement remains not a proof of novelty.

## 5. Claims table

| Claim | Status | Evidence |
|---|---|---|
| New upper-pair SEM ordering at common exact stored point | Supported locally; tentative predicted ordering not supported | `upper.csv`, `upper_summary.json` |
| Upper standard-depth reciprocity acceptable without qualification | Not supported; warning for quantitative use | `upper.csv`, Paper 1 sec4_verification.tex |
| Deeper upper parabolic diagnostic reduces discrepancy and preserves partner power within test threshold | Supported locally | `upper_reciprocity_depth.csv` |
| Fourth branch has material share at lower-pair width 9.915 | Supported for historical SEM depth results, ratios recomputed | `recomputed_depth_9_915.json` |
| Wide rankings survive all nine new mesh variations | Unverified; batch interrupted | `completion.py`, 33a; no committed new wide results |
| Depth sensitivity and b3-material prediction at 4 and 24 | Unverified; batch interrupted | `completion.py`, 33a; no committed new depth results |
| H1 strong phase collapse | Not supported by inherited sweep | `out/sweep.csv`, docs/30 |
| H2 triangle edge/apex intermediate subset | Not supported, historical failure retained | `out/independent_followup/integral_summary.json` |
| First-order integral ranking | Partly supported at equal phase and equal width; fails equal area/pilot | Same |
| Independent FEM accuracy | Unverified; excluded and not run | docs/31; no new FEM output |
| Generality to other materials or complete physical destination of missing power | Not supported | No corresponding evidence |
| Novelty established | Not supported | docs/02_literature.md |

## Resume and remaining unverified

When local environment returns, run from repo root (or its staged mirror) to resume **missing** keys from the new disk journals; if journals exist, preserve them and do not delete or recreate them:

```sh
python code/thermo_inclined/paper3/completion.py wide
python code/thermo_inclined/paper3/completion.py depth
```

Then commit the actual `out/completion/wide.csv`, `wide_summary.json`, `depth.csv`, `depth_summary.json`; do not copy console values. If the original files cannot be recovered, document the loss and request the author's decision before launching a wholly new repeat. The separate completed upper and diagnostic output files are already committed, so no rerun is needed.

Remaining unverified: new wide nine-case disk results and comparison with five historical console rows; new six depth comparisons; upper triangular/elliptic depth and mesh checks; upper-pair matched width/area/phase generality and local-mode explanation; true half-space accounting; independent FEM (not run, excluded here); full-text and publisher DOI checks of the close papers, and novelty. See outline docs/34. No main merge, force-push, material changes, earlier research data replacement, PDF commit or submission.
