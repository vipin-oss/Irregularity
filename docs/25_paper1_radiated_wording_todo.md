# Paper 1: "radiated" wording, to do later (change point)

Status: open. Recorded 2026-12-17 at the author's request ("save in git, change later"). The manuscript is NOT changed on this branch.

## Why
Paper 2 follow-up (docs/23, docs/24, branches paper2-array-pilot2 and paper2-independent-check) found that for the set-A lower-pair optimum (M1 to M2, Omega/Omega0 = 0.910, s/lambda0 = 9.91, partner 0.9876) the "radiated 0.0082" of paper 1 (computed with Ls = 3h) is a deficit 1 - sum T - sum R of the modes trapped in the 3h model. With Ls = 6h and 12h a fourth guided branch (b3, close to cut-off) is trapped and takes 0.004671 and 0.004660 (one-dip run, `out/followup/A_onedip_Ls.txt`, Duet); deficit left 0.003490 and 0.003501. Partner value 0.987555 is unchanged. These numbers are Duet's; I (Claude) read them from the file but did not recompute the one-dip run. For the upper pair no such split is known (docs/24: no extra trapped mode up to Ls = 12h, no true half-space test).

## Planned change (not done)
1. Replace "radiated" / "radiated power" by "power outside the trapped modes" in: abstract if used, sec5_results (Fig. 14 caption panels c,d; the sentence "0.008 radiated and 0.003 left in the incident mode"), table_opt, table_mech, table_S1, table_S3, table_rad, S2 title and text (sec6_conclusions supplementary part). Keep "modal radiation condition" (port term, a different meaning).
2. Add one sentence: with a deeper substrate (Ls = 6h, 12h) a further guided branch is trapped at the lower-pair optimum and takes 0.0047 of the 0.0082; the partner value does not change. Confirm first that this branch is the M3 of the manuscript labelling.
3. The numbers 0.0047 and 0.0035 must come from a single-dip check run in the paper-1 tree (new script, committed with its output), not only from the Paper 2 branch.
4. Do not claim that the rest is radiation into a half-space (not tested).
5. Work on a new branch from q1-language-pass; rebuild PDF and package only after the author agrees. No merge into main, no submission.

## Not affected
The radiation-balance check of S2 (PML plus non-guided flux equals the deficit, 5e-13) stays valid; only the physical label changes.
