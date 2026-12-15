"""Recompute selected manuscript numbers from raw data files (run from anywhere)."""
import json, os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"); L = lambda n: json.load(open(os.path.join(D, n)))
o, f, r, c, sc = L("optima.json"), L("indep_long_chain.json"), L("reopt_long.json"), L("complex_fem_vs_sem.json"), L("surface_condition.json")
rows = [("M1M2 set A maximum", o["x12_CLEVITE"]["partner"], 0.9876, 5e-5), ("long-dip SEM scan", o["x34_CLEVITE_long"]["partner"], 0.9706, 5e-5),
        ("FEM finer", f["fine_2"]["partner"], 0.9709, 5e-5), ("FEM finest", f["fine_3"]["partner"], 0.9711, 5e-5),
        ("FEM finest - refined SEM", abs(f["fine_3"]["partner"] - 0.971121), 5.2e-6, 5e-7), ("refined A peak", r["refined_A"]["T"], 0.9711, 1e-4),
        ("refined A frequency", r["refined_A"]["r"], 0.92028, 1e-5), ("refined A width", r["refined_A"]["s_over_lambda0"], 58.72, 5e-3),
        ("refined B frequency", r["refined_B"]["r"], 0.92035, 1e-5), ("refined B width", r["refined_B"]["s_over_lambda0"], 58.70, 5e-3),
        ("complex diff, finer mesh", c["fine_2"]["dt_partner_vs_scan"], 9e-3, 5e-4), ("complex diff, finest mesh", c["fine_3"]["dt_partner_vs_scan"], 2.2e-3, 5e-5),
        ("metallised M1M2 at open optimum", sc["metal_P100000"]["x12_T_at_paper_optimum"], 0.153, 5e-4), ("metallised M3M4 at open optimum", sc["metal_P100000"]["x34_T_at_paper_optimum"], 0.116, 5e-4)]
g3, sb, mk, ab, mv = L("grid3x3_long.json"), L("setB_x12_s6p75.json"), L("metal_wavenumbers.json"), L("ablation.json"), L("material_values.json")
nb = [x["T"] for x in g3["grid"] if not (x["dr"] == 0 and x["ds"] == 0)]
w13, w30 = ab["widths"]["13.0"], ab["widths"]["30.0"]
rows += [("3x3 grid, lowest neighbour", min(nb), 0.936, 5e-4), ("3x3 grid, highest neighbour", max(nb), 0.968, 5e-4),
         ("set B M1M2 at s=6.75", sb["partner"], 0.50, 5e-3), ("set A M1M2 at s=6.75", mv["x12_CLEVITE_same"]["T_at_6p75"], 0.8494, 5e-5),
         ("metallised k of M2", mk["metal"][1], 6.2635, 5e-5), ("metallised largest relative change", max(mk["rel_change"]), 0.075, 5e-4),
         ("ablation s=13 SEM", w13["sem_T"], 0.0434, 5e-5), ("ablation s=13 pair", w13["pair"]["T"], 0.1964, 5e-5), ("ablation s=13 pair+M2", w13["pair_plus_M2"]["T"], 0.0473, 5e-5), ("ablation s=13 omit M2", w13["all_but_M2"]["T"], 0.2089, 5e-5),
         ("ablation s=30 SEM", w30["sem_T"], 0.2602, 5e-5), ("ablation s=30 pair", w30["pair"]["T"], 0.0090, 5e-5), ("ablation s=30 pair+M2", w30["pair_plus_M2"]["T"], 0.2578, 5e-5), ("ablation s=30 omit M2", w30["all_but_M2"]["T"], 0.0106, 5e-5),
         ("ablation s=30 complex error pair", w30["pair"]["dt"], 0.4684, 5e-5), ("ablation s=30 complex error pair+M2", w30["pair_plus_M2"]["dt"], 0.0029, 5e-5), ("ablation s=30 complex error omit M2", w30["all_but_M2"]["dt"], 0.4648, 5e-5)]
bad = 0
for n, v, ref, tol in rows:
    ok = abs(v - ref) <= tol; bad += not ok; print(f"{'ok ' if ok else 'BAD'} {n}: {v:.6g} vs {ref}")
raise SystemExit(bad)
