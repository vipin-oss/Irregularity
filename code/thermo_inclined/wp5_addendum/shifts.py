"""Prestress shifts at dT = +-100 K: heat-off / WP5 uniform 80.18 MPa (reference) / uniform coupled / equilibrium field.
Usage: python3 shifts.py x12|x34|liu075|strongest [dT]  -> out/shifts_CASE[_m100].txt/.csv
Each extremum: parabola through the same three widths for every variant."""
import csv, time
import pandas as pd
from waves import *
case = sys.argv[1]; dT = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
tag = case + ("" if dT > 0 else "_m100")
cfg = dict(SCAN, margin=3.0); H0 = 0.3
lines = []
def P(t):
    print(t, flush=True); lines.append(t); open(os.path.join(ADIR, "out", f"shifts_{tag}.txt"), "w").write("\n".join(lines)+"\n")
if case == "strongest":
    ref = Problem("x12", cfg); Om, kt, b = 0.9096*ref.Om, ref.kt_ref, 1
    off = Problem(cfg=cfg, Om=Om, kt_ref=kt, b_inc=b); assert len(off.fp) == 3
    i, j = 1, 0; pts = {"max1": 9.915}
else:
    off = Problem(case, cfg); Om, kt, b = off.Om, off.kt_ref, off.b_inc
    lab = [off.lab[q] for q in off.fp]; i, j = lab.index(INC[case]), lab.index(PARTNER[case])
    w = pd.read_csv(os.path.join(ADIR, "..", "wp5", "out", f"predict_{case}.csv"))
    w = w[w.variant.str.strip() == "R  2-D solver, dT +100"]
    pts = {r.observable: float(r.s_over_lambda0) for r in w.itertuples() if r.observable != "mid"}
    mid = float(w[w.observable == "mid"].s_over_lambda0.iloc[0])
tL, tS = media("A", dT=dT); sU = tL["s0"]
(_, _, _, (sig, _, _)) = uniform_states("A", dT); sC = sig[0, 0]
P(f"DATASET PZT4_CLEVITE / CoFe2O4, gamma 45, H0 0.3, {case}, dT {dT:+.0f} K; constants ASSUMED (set A); uniform WP5 s0 {sU/1e6:+.2f} MPa, coupled flat {sC/1e6:+.2f} MPa")
def unif(s0):                                     # the operator must be modified for construction AND solve
    with modified(dQ_prestress(s0), 0): return (s0, Problem(cfg=cfg, Om=Om, kt_ref=kt, b_inc=b))
pbs = {"uniform80": unif(sU), "uniformC": unif(sC)}
def all_at(sl):
    out = {"off": solve(off, H0, sl)}
    for n, (s0, p) in pbs.items():
        with modified(dQ_prestress(s0), 0): out[n] = solve(p, H0, sl)
    S = Static(H0, sl/kt, dT=dT)
    out["field"] = solve(FieldProblem(S.s0, S.stress, cfg=cfg, Om=Om, kt_ref=kt, b_inc=b), H0, sl)
    for o in out.values(): assert len(o["modes"]) == len(off.fp)
    return {n: o["t"] for n, o in out.items()}
rows = []; NAMES = ["off", "uniform80", "uniformC", "field"]
for name, s_ref in pts.items():
    c = s_ref if case == "strongest" else s_ref*(1 + 0.003*np.sign(dT))
    h = 0.02*c; xs = [c-h, c, c+h]; t0 = time.time(); vals = [all_at(x) for x in xs]
    res = {}
    for n in NAMES:
        y = [abs(v[n][i, j])**2 for v in vals]
        a2 = (y[0]-2*y[1]+y[2])/2; a1 = (y[2]-y[0])/2; u = -a1/(2*a2)
        res[n] = (c + u*h, y[1] + a1*u + a2*u*u, y[1])
    x0, v0, f0 = res["off"]
    for n in NAMES[1:]:
        x, v, f = res[n]; rows.append([case, dT, name, n, x0, v0, (x-x0)/x0, v-v0, f-f0])
        P(f" {name} {n:10s}: ds/s {(x-x0)/x0:+.3e}, dP at optimum {v-v0:+.3e}, dP at fixed width {f-f0:+.3e}")
    P(f"   (heat-off optimum s/l {x0:.4f}, P {v0:.6f}; {time.time()-t0:.0f} s)")
if case != "strongest":
    v = all_at(mid)
    for n in NAMES[1:]:
        dP = abs(v[n][i, j])**2 - abs(v["off"][i, j])**2
        ph = [np.angle(v[n][i, q]/v["off"][i, q]) for q in (i, j)]
        rows.append([case, dT, "mid", n, mid, abs(v["off"][i, j])**2, "", "", dP, ph[0], ph[1]])
        P(f" mid {n:10s}: dP {dP:+.3e}, phase same {ph[0]:+.3e}, partner {ph[1]:+.3e} rad")
with open(os.path.join(ADIR, "out", f"shifts_{tag}.csv"), "w") as fh:
    w_ = csv.writer(fh); w_.writerow("case dT observable variant s_off P_off ds_over_s dP_opt dP_fixed phase_same phase_partner".split()); w_.writerows(rows)
