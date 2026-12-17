"""Temperature pilot, Step 2 (only if Step 1 passed): one-dip SEM (wp4/core.solve, parabola, H0/h = 0.3, scan mesh,
as paper 1) for the set-B layer at 20, 70 and 120 C, M1 -> M2 (b1 -> b2) at r = 1.0847 (paper 1, set B).
  (a) the paper-1 width s/lambda0 = 9.7072 (set B, Table 'opt'; exact value from wp5_closure/out/ds2_x12.csv)
  (b) the width re-tuned by s(T) = s(20) delta_k(20)/delta_k(T), with delta_k from Step 1 (out/step1_flat.json)
Additional diagnostic (not part of the brief): a width scan s/lambda0 = 4-16 (step 0.25) at each T, and the local
maximum of the partner power nearest to the paper-1 width (refined by a bounded search over +- 0.25 lambda0), to show
how far rule (b) is from the local best width at each T.  A first version searched only s(T) +- 1 lambda0 and ended on
the edge of that window at 70 and 120 C; it was replaced before any output was committed.
Partner power T_b1->b2, power left in b1, power reflected and the power outside the trapped modes ('outside', paper-1
'radiated': 1 - sum T - sum R) are reported.  Comparison: wp5_closure/out/tc_corrected.txt (x12 at r = 1, set A base
scaled by the 120/20 C ratios: another base set and frequency).
Run: python3 step2_sem.py -> out/step2_sem.txt, out/step2_sem.csv, out/step2_width_scan.csv"""
import json, time
from scipy.optimize import minimize_scalar
from common_t import *

LINES = []


def P(s=""):
    LINES.append(s)
    print(s, flush=True)


if __name__ == "__main__":
    S1 = json.load(open(os.path.join(OUT, "step1_flat.json")))
    if not S1["step1_pass"]:
        raise SystemExit("Step 1 did not pass: Step 2 is not run.")
    t0 = time.time()
    Om0, kt = reference()
    dk = dict(zip(S1["temps"], S1["dk"]))
    P("Temperature pilot, Step 2: one-dip SEM, set-B layer at 20, 70, 120 C, b1 -> b2 (M1 -> M2), H0/h 0.3, scan mesh.")
    P(f"r = {R_B:.10f}, Omega = {R_B * Om0:.6f}, lambda0 = {1 / kt:.6f} h; paper-1 width s/lambda0 = {S_B:.6f} "
      f"(stored partner power at 20 C: {P_B:.10f})")
    P("Substrate and the other fixed quantities as in Step 1 (no temperature data).")
    P("")
    P(" T(C)  case                 s/lambda0   partner T12  left in b1  reflected   outside     (n trapped)")
    rows, scans, notes = [], [], []
    for T in (20, 70, 120):
        pb = problem(T, R_B * Om0, kt)
        lab = branch(pb)
        idx = {b: pb.fp.index(i) for b, i in lab.items()}; i, j = idx["b1"], idx["b2"]
        sT = S_B * dk[20] / dk[T]
        f = lambda x: solve_T(pb, x)["T"][i, j]
        cases = [("(a) paper-1 width", S_B), ("(b) s(T) rule", sT)]
        xs = np.round(np.arange(4.0, 16.0 + 1e-9, 0.25), 4); v = np.array([f(x) for x in xs])
        scans.append((T, xs, v))
        loc = [q for q in range(1, len(xs) - 1) if v[q] >= v[q - 1] and v[q] > v[q + 1]]
        q = min(loc, key=lambda q: abs(xs[q] - S_B))
        m = minimize_scalar(lambda x: -f(x), bounds=(xs[q] - 0.25, xs[q] + 0.25), method="bounded", options=dict(xatol=1e-4))
        edge = abs(m.x - xs[q]) > 0.249
        notes.append(f" {T} C: local maxima of the width scan near s/lambda0 " + ", ".join(f"{xs[t]:.2f} ({v[t]:.4f})" for t in loc)
                     + f"; nearest to the paper-1 width refined to {m.x:.4f} ({-m.fun:.6f})" + (" [ON THE REFINEMENT EDGE]" if edge else ""))
        cases.append(("(c) local best width", float(m.x)))
        for name, sl in cases:
            o = solve_T(pb, sl)
            rec = dict(T=T, case=name, s=sl, partner=float(o["T"][i, j]), same=float(o["T"][i, i]),
                       refl=float(o["R"][i].sum()), outside=float(o["rad"][i]), n=len(pb.fp), recip=float(o["recip"]))
            rows.append(rec)
            P(f" {T:4d}  {name:20s} {sl:9.4f}   {rec['partner']:.6f}     {rec['same']:.6f}    {rec['refl']:.2e}    "
              f"{rec['outside']:.6f}    ({rec['n']})")
    r20 = [r for r in rows if r["T"] == 20 and r["case"].startswith("(a)")][0]
    P("")
    P(f"check: 20 C, paper-1 width gives {r20['partner']:.10f}; stored paper-1 value {P_B:.10f} "
      f"(difference {r20['partner'] - P_B:+.1e})")
    P("width scans (diagnostic (c)):")
    for t in notes: P(t)
    P(f"largest reciprocity defect |T - T^T| over the solves: {max(r['recip'] for r in rows):.1e}")
    P("")
    P("Comparison, wp5_closure/out/tc_corrected.txt (another base set and frequency: set A layer scaled by the")
    P("120/20 C ratios of the same table, x12 at r = 1, width 6.6631; not the set-B operating point used here):")
    for line in open(os.path.join(HERE, "..", "wp5_closure", "out", "tc_corrected.txt")):
        if line.startswith("x12") and "corrected" in line:
            P("  " + line.rstrip())
    P(f"\nrun time {time.time() - t0:.1f} s")
    open(os.path.join(OUT, "step2_sem.txt"), "w").write("\n".join(LINES) + "\n")
    with open(os.path.join(OUT, "step2_sem.csv"), "w") as fh:
        fh.write("T_C,case,s_over_lambda0,partner_T12,left_in_b1,reflected,outside,n_trapped\n")
        for r in rows:
            fh.write(f"{r['T']},{r['case']},{r['s']:.6f},{r['partner']:.10f},{r['same']:.10f},{r['refl']:.3e},{r['outside']:.10f},{r['n']}\n")
    with open(os.path.join(OUT, "step2_width_scan.csv"), "w") as fh:
        fh.write("s_over_lambda0," + ",".join(f"partner_{T}C" for T, _, _ in scans) + "\n")
        for q, x in enumerate(scans[0][1]):
            fh.write(f"{x:.4f}," + ",".join(f"{v[q]:.10f}" for _, _, v in scans) + "\n")
