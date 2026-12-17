# Paper 3 — SEM fairness and recovery report

17 December 2026 (IST), branch `paper3-fairness` from `151c6590619775a8bd71c84962d8acf6661ded99`. Set A, H0/h=0.3; SEM only. Independent FEM was excluded and was not attempted; no COMSOL or experimental work. No main merge, force push, old data replacement, material change or submission.

## 1. Preregistration and execution

- Interrupted lower runs retain docs/33a criteria and the original `completion.py` checkpoints; no new prediction after seeing the outcomes. The actual wide files persisted from the preceding execution and were retrieved in this task. The depth journal contained eight valid rows; a snapshot was committed before resumption (`out/completion/depth_checkpoint_before_resume.csv`, commit `19f6a6fc7d46b0f32e19e655dba68ed4a1c028bc`). Only the four missing 12h cases were run.
- Upper controls and search: `docs/35a_upper_fairness_predictions.md` (`55eb91a45c38c09c6455f4d00851d3c4c85bfbd8`); depth: `docs/35b_upper_depth_predictions.md` (`cca5792c885a36a96a8c335917a65834944da53a`), both before `fairness.py` (`5eb327bd6ed0cb6fdcd15885461b87c847424edc`).
- Historical configuration diagnostics: `docs/35c_paper1_reciprocity_config_prediction.md` (`153bbc27f5087f08e4c1062029e0861b68837526`), before `paper1_reconstruction.py` (`47b262e10b8b92711ef607f3f1eefbea01fec455`); independent of that numerical hypothesis, after its failure, `docs/35d_paper1_reciprocity_mesh_prediction.md` (`58b0466a569085d86d44cacb5aa6c4d2409a4a5f`) before `paper1_reconstruction_mesh.py` (`782da8551f3df4bd7de55957bea1e678a5967c31`). Each registration commit has its time.
- Every SEM solve uses the durable append/flush/os.fsync Journal from completion.py. Completed keys are checked from disk on restart, never copied from the console. Actual recovered and new files were committed after their batches. Legacy journals/outputs are unmodified except for appending missing keys to the previously uncommitted local depth journal. The renamed-column exports are separately generated in out/fairness. No disconnect occurred during these resumed and short new batches.
- Full scan requires 483 SEM grid evaluations plus local refinements. Near the common upper width, earlier wall times recorded in out/completion/upper.csv were about 9–11 s/solve; estimate 75–100 min or longer. The author's earlier rule requires approval before a run >20 min. Approval was requested during work; not received as of the present report. **No long search has been started.** The fixed-point tests and historical diagnostics are completed below. Best-width depth tests depend on the search and are NOT RUN.

Output paths below are relative to `code/thermo_inclined/paper3/out/`.

## 2. Task 1 — lower-pair completion

### Wide elliptical sensitivity

Actual disk files `completion/wide.csv` (commit `3fec0b354c3f0b3846d61009231fb4748f096f9d`), `completion/wide_summary.json` (`0bb81e8424a00bbbf28052f2105ef3c9856dd8f3`) and renamed `fairness/lower_wide.csv` (`a6b845d95ab67ff3f45809424e3e17daa5d8d0f5`). This is the full previous nine-case rerun, recovered from its script-generated file, not a third rerun or a reconstruction from console. p=5/grade 6 is the previous reference. Rank uses stored P/T powers, not new P/T mesh tests. All nine pass absolute 0.005 criterion; five comparison rows give exactly zero difference versus the historical copied numbers (as computed by the preceding run and persisted). Every rank unchanged.

| Width | Variation | E partner power | Absolute difference | Ranking |
|---:|---|---:|---:|---|
|60|grade 4|0.553910543|2.044736e-5|E>T>P|
|60|grade 8|0.553951091|2.010089e-5|E>T>P|
|60|p6 grade 6|0.553835265|9.572484e-5|E>T>P|
|80|grade 4|0.198637833|1.359777e-5|E>P>T|
|80|grade 8|0.198665099|1.366841e-5|E>P>T|
|80|p6 grade 6|0.198452659|1.987710e-4|E>P>T|
|100|grade 4|0.000421295|3.667180e-7|P>E>T|
|100|grade 8|0.000422037|3.749961e-7|P>E>T|
|100|p6 grade 6|0.000408667|1.299469e-5|P>E>T|

The result supports stability of these selected ranks against the tested **ellipse** variations. It does not rescue the historical failed intermediate-width H2 test or the broader partial first-order ranking hypothesis. No mesh-independent convergence claim.

### Deeper-domain accounting at 4 and 24

Complete `completion/depth.csv` (`3a056ba6b6003e35bc477939daa593452b8bbe84`), `completion/depth_summary.json` (`ce24b6c8d3fd154eee4e47f2471698c8aafa2734`) and named export `fairness/lower_depth.csv` (`4310c1036c575ba567180e8933e7d6e8d7a42481`). All twelve actual rows; compare 3h to 12h with nS=4Ls/3, nP=Ls, Lp=2Ls/3 according to earlier registration. Six paired results:

| Width | Shape | Partner 3h | Partner 12h | Absolute change | Power outside trapped modes 3h | b3_fourth 12h | Share of 3h deficit | Power outside trapped modes 12h |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
|4|P|0.342249369|0.342245713|3.655552e-6|0.0213289693|0.0077609955|36.39%|0.0135674277|
|4|T|0.217741899|0.217739224|2.674663e-6|0.0161466912|0.0064099550|39.70%|0.0097362562|
|4|E|0.441272240|0.441263487|8.752877e-6|0.0214859302|0.0072443747|33.72%|0.0142411370|
|24|P|0.243560461|0.243544017|1.644383e-5|0.0010496608|0.0006076058|57.89%|0.0004422510|
|24|T|0.086815218|0.086823421|8.202316e-6|0.0006154227|0.0000379687|**6.17%**|0.0005773883|
|24|E|0.802041473|0.802028191|1.328200e-5|0.0021235965|0.0005567839|26.22%|0.0015665602|

All six partner-stability tests pass (<0.005); b3 takes >10% of original deficit in five of six. Triangle width 24 explicitly refutes the universal material-share prediction. The ratio uses T_b1,b3+R_b1,b3 at 12h divided by the 3h deficit over the selected trapped modes. This is a finite-domain accounting comparison, not a causal classification of the unaccounted power. The earlier width 9.915 shares P 57.10%, T 30.69%, E 54.21% are retained in the summary from its source file. Use **power outside the trapped modes** throughout.

## 3. Upper equal-phase and equal-area comparison (complete)

Reference exact stored x34_CLEVITE_long width 58.59023385770698 (58.59 rounded), Omega=6.9898826868350925, scan mesh p=5, epu=2, ellipse grade 6. Define shape d_f(t), t=2x/s, reference width w=s/lambda0, s/h=w/kt_ref. Following `study.py` phase_model/reduced and docs/30:

Phi_f(w) = w/(2 kt_ref) * integral from -1 to 1 of Delta k_sc(d_f(t)) dt,

Delta k_sc(d) = [Re k_b3(0;Omega(1+d)) - Re k_b4(0;Omega(1+d))]/(1+d),

where d is in h units, dimensionless k is kh. This is the scaled-flat gap, not the direct local discrete gap. `fairness.py` phase_rates uses 41 Chebyshev depths and cubic spline; descending physical branch positions -4 and -5 in ascending array and RS.label verify b3/b4 at all 41 points. Midpoint integration on t (ellipse angular grid, adjacent-node depth mean) at width one, N=2000 and diagnostic N=4000. The rates and reference phase are from `fairness/phase_rates.json` (`67395cf1b14c81857562491dcd5576f2c95b9ab2`) and `scaled_gap.csv` (`456e9a7c5963e1ca77a92e8b1e7f4092195fed8d`).

| Profile | Phase rate at N=2000 | At N=4000 |
|---|---:|---:|
|P|0.2888593749|0.2888593986|
|T|0.2325737501|0.2325737747|
|E|0.3249907299|0.3249908179|

Reference Phi = 16.9243383251 rad. Equal phase w_f=w_P rate_P/rate_f. Equal area w_f=w_P (2/3)/a_f, a_f=(2/3,1/2,pi/4), area/h²=H0*w*a_f/kt_ref, same H0. Reference area 10.3470611669. Results actual `fairness/matched.csv` (`8925e5e4951deebfc8391a2ffc5c77f1a808ed18`), `matched_summary.json` (`d4556509c184333517dfbbdc468ee55e454c10b1`).

| Matched control | Shape | Width | Phase | Area/h² | T34 |
|---|---|---:|---:|---:|---:|
|Reference (both)|P|58.590234|16.924338|10.347061|0.970573135|
|Equal phase|T|72.769770|16.924338|9.638380|0.187168617|
|Equal phase|E|52.076373|16.924338|10.834619|0.642535206|
|Equal area|T|78.120312|18.168734|10.347061|0.452095457|
|Equal area|E|49.732935|16.162743|10.347061|0.857254585|

Equal phase ranking P>E>T, predicted ranking supported at this point; triangle does not improve relative to the historical common-width value. Equal area also P>E>T, prediction P>T>E is refuted. Absolute power differences P–T, P–E, T–E respectively 0.783404518, 0.328037929, 0.455366589 for equal phase, and 0.518477678, 0.113318550, 0.405159128 for equal area (from matched_summary.json). At common width the previous order was P>T>E (completion/upper.csv). The switch shows why the control choice matters; neither phase nor area alone sets conversion strength. These examples are for the exact one frequency and current mesh; no general shape ranking or peak comparison.

### Local search (NOT RUN — approval needed)

Preregistered scan 20..100 inclusive at 0.5 increments (161 widths for each of P,T,E; 483 total); select three distinct highest grid-local maxima per shape including edge candidates and refine interior brackets with bounded optimiser xatol=0.002. Script is complete with predefined 20-row files and separately saved refinement evaluations. No grid rows or best-width searches have been started while awaiting explicit author approval for the estimated 75–100 minute or longer batch. Every one of the specified widths for each shape is NOT RUN. No best width/value or edge classification can be reported; the stored common-width parabola, or matched widths/powers above, are not a substitute. This also means the best-width depth cases are NOT RUN. Do not infer that the first-order ordering or hypothesis for best values was supported.

Author-approved execution from repository root:
```sh
python code/thermo_inclined/paper3/fairness.py scan --shape parabolic --batch 0
# repeat batches 0..8 for each of parabolic, triangular, elliptic;
# commit each actual scan_<shape>_<batch>.csv before proceeding
python code/thermo_inclined/paper3/fairness.py refine --shape parabolic
# repeat for triangular and elliptic; commit refine_<shape>.csv and best_<shape>.json
python code/thermo_inclined/paper3/fairness.py depth-best
```
If disconnected, stop; resume only missing keys from durable files. Refinements are deterministic given saved grid and bracket evaluations; no guarantee of global optima.

## 4. Non-parabolic upper depth at common width (complete)

The 3h mesh is unchanged scan setting Lp=2h, nS=4, nP=3. The 4.5h test is docs/33b (Lp=3h, nS=6, nP=5) with same p=5, epu=2, beta=3. Grade ellipse 6. At the same stored common width, four new solves. Sources `fairness/upper_depth_common.csv` (`173bedabba2aa965dc49e9bafc1fedc9e6d19a49`), `upper_depth_common_summary.json` (`d116cff6a69d67c3b118bbee296028cd9f935054`).

| Shape | Partner 3h | Partner 4.5h | Absolute change | max reciprocity 3h | max reciprocity 4.5h |
|---|---:|---:|---:|---:|---:|
|T|0.354891324|0.355217613|3.262893e-4|7.905076e-5|1.511025e-7|
|E|0.000515448|0.000507452|7.996767e-6|1.198986e-6|2.289425e-9|

Both pass prospective partner stability and maximum reciprocity reduction. Partner-specific reciprocity for E is 1.148142e-7 to 2.159093e-10 and for T coincides with maximum. This is not an error bound for T34. No matched or best-width depth validation implied.

### Historical discrepancy: numerical settings reconstruction

Paper 1's actual stored SEM row is `paper/data/sem_conv_long.json`, key Ls4.5: partner 0.9710715995160797, pair-specific |T34-T43|=1.237848631441274e-5, rounded to 1.2e-5 in sec4_verification.tex. Table S1 is generated by `paper/programs/make_supplement.py`. The generating numerical source for that exact row was not located; the historical output is not proof of its mesh configuration. `core.py` max norm rec=max_{m,n}|T_mn-T_nm|; pair-specific reciprocity is separately recorded by fairness.py; in these parabolic diagnostics the maximum is b3–b4, so comparable to the historical pair-specific measure.

The first registered reconstruction (Ls=4.5, Lp=2, nS=4, nP=3, p=5, nL=2, epu=2, beta=3) failed the 1e-7 criteria: partner 0.9709309940, pair reciprocity 1.2834899091e-5, absolute differences 1.406055e-4 and 4.564128e-7. Source `fairness/paper1_reconstruction.csv` (`de630c54f26a10f7c1e2f5a53cafed0ae5d013d4`). The next prospectively registered nS=5,6 scan retains all other settings:

| Setting | Partner | Pair discrepancy | Absolute partner difference vs stored | Absolute discrepancy difference |
|---|---:|---:|---:|---:|
|nS=5|0.971063453963693|1.2473004792e-5|8.145552e-6|9.451848e-8|
|nS=6|0.971071599515518|1.2378487039e-5|5.613288e-13|7.247536e-13|

Source `fairness/paper1_reconstruction_mesh.csv` (`869f188c93f55140692fe2779428258da5113115`). The nS=6 hypothesis meets both criteria and reconstructs the stored row effectively exactly numerically; source-code provenance remains unverified. The docs/33b test at 4.5h, p5, nL2, nS6, epu2, beta3 differs by Lp=3 instead of 2 and nP=5 instead of 3; PML element thickness therefore also changes. It gives 4.1309139653e-7 rather than 1.2378487039e-5. A PowerShell calculation from the two actual CSV files gives a factor 29.96549. Thus the two PML configurations account for the factor in these numerical comparisons (joint change, not isolating either parameter), not an irreproducible result. Other Paper 1 refined settings in `paper/data/reopt_long.json` (p6/nS4/nP3/Lp2/beta6 or p5/nS5/nP3/Lp2.5/epu3/beta6) are separate tests, not the reproduced Ls4.5 row. A lower discrepancy is not a rigorous accuracy certificate.

## 5. Labels and naming

Tracked physical b labels come from RS.label; arrays use ascending Re(k) from `wp3/run_scatter.py` trapped(). In Paper 2 `paper2-array-pilot2:docs/23_paper2_followup_report.md`, reported b0,b1,b2 wavenumbers are in **descending** order (6.57070, 5.23259, 4.85453), despite the solver array ascending. Do not equate tracked physical b label and array index. Paper 1 uses M_j=b_j for j=1..4. Table maps ascending zero-based array positions in the selected guides (dash means absent), not a new global branch identification:

| Tracked label (Paper 2 report) | 3 selected modes lower | 4 selected lower deep | 5 selected upper | Paper 1 |
|---|---:|---:|---:|---|
|b0|2|3|4|b0 auxiliary tracked mode|
|b1|1|2|3|M1|
|b2|0|1|2|M2|
|b3|—|0|1|M3|
|b4|—|—|0|M4|

Use **M_j=b_j** with tracked labels consistently, and when necessary describe the array order separately; do not relabel a physical branch after changing depth. In the lower runs, b3_fourth = T_b1,b3+R_b1,b3 if admitted; blank if not selected. In upper runs, incident_residual = T_b3,b3+R_b3,b3, remaining transmitted/reflected power in the incident physical mode. New fairness CSVs use these explicit names; legacy recovered completion journals preserve their original column and are not edited. No ambiguity between incident mode residual and fourth-branch contribution in new named data.

## 6. Claims table

| Claim | Status | File/evidence |
|---|---|---|
| Nine selected wide ellipse variations preserve rankings and meet tolerance | Supported locally | `completion/wide_summary.json`, `fairness/lower_wide.csv` |
| Lower-pair depth tests at 4 and 24 preserve partner power within criterion | Supported for all tested pairs | `completion/depth_summary.json`, `fairness/lower_depth.csv` |
| Fourth guided mode takes >10% of deficit for every new pair | Partly supported; triangular width 24 fails | Same |
| Upper equal-phase anticipated ranking P>E>T | Supported at specified point | `fairness/matched.csv`, `matched_summary.json` |
| Upper equal-area anticipated ranking P>T>E | Not supported | Same |
| Phase or area alone determines power | Not supported at sampled controls | Same |
| Best-in-range width and ranking comparison | Unverified (NOT RUN, approval pending) | `fairness.py`, preregistration 35a |
| Non-parabolic depth checks at common width meet thresholds | Supported locally | `fairness/upper_depth_common.csv`, summary |
| Non-parabolic best-width depth check | Unverified (NOT RUN, search pending) | 35b |
| Historical factor in reciprocity order reproduced by setting changes | Supported numerically; source provenance unconfirmed, combined PML changes | `paper1_reconstruction_mesh.csv`, docs/33b |
| Universal first-order or H2 edge/apex accuracy | Not supported; prior failures unchanged | docs/31, `independent_followup/integral_summary.json` |
| Independent FEM/COMSOL/experiment validates shapes | Unverified and not run | No results |
| Generality to other materials, global optima, full physical destination of missing power | Not supported | No evidence |

## 7. Still unverified

- Full 483-grid-evaluation upper scan, best three distinct brackets per shape, local refinements and all four best-width deeper cases are NOT RUN until approval.
- Upper matched cases deeper-domain and mesh sensitivity away from common width; frequency dependence, general rankings, other materials, exact half-space accounting and local stress convergence.
- Independent FEM has not been run; deliberately excluded from this task. No COMSOL or experimental work.
- Definitive historical script provenance for the one-factor Ls4.5 row, though its numerical values are reproduced.
- Earlier unchecked literature DOIs and conclusive novelty assessment; no additional novelty claim.
