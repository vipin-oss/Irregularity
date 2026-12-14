"""Temperature scenario (layer constants x value(120 C)/value(20 C)) with the CORRECTED Table I, and, for comparison,
with the superseded permittivity labels used in wp5_addendum/tempdep.py.  -> out/tc_corrected.txt/.csv"""
from common6 import *
from scipy.optimize import minimize_scalar
r20, r120 = TAB.loc[20], TAB.loc[120]
COR = {k: r120[k]/r20[k] for k in ("c11","c12","c13","c33","c44","e15","e31","e33","eps11","eps33")}
OLD = dict(COR, eps11=COR["eps33"], eps33=COR["eps11"])
def scaled(f):
    m = dict(LAY)
    for k, v in f.items(): m[k] = LAY[k]*v
    m["c66"] = LAY["c66"]*(m["c11"]-m["c12"])/(LAY["c11"]-LAY["c12"])
    return m
old_src = {"eps11": 982/748, "eps33": 1101/871}
assert np.isclose(OLD["eps11"], old_src["eps11"]) and np.isclose(OLD["eps33"], old_src["eps33"])
lines, rows = [], []
def P(t): print(t, flush=True); lines.append(t)
P("ratios 120/20 C  : " + ", ".join(f"{k} {v:.4f}" for k, v in COR.items()))
P(f"superseded (wp5_addendum): eps11 {OLD['eps11']:.4f}, eps33 {OLD['eps33']:.4f}; all other ratios identical")
for case in ("x12", "x34", "liu075", "strongest"):
    s0 = SREF[case]
    if case == "strongest":
        ref = Problem("x12", SCAN); Om, kt, inc, out = 0.9096*ref.Om, ref.kt_ref, 1, 2
    else:
        ref = Problem(CASES[case]["freq"], SCAN); Om, kt, inc, out = ref.Om, ref.kt_ref, CASES[case]["inc"], CASES[case]["out"]
    def run(q):
        with layer(q):
            pb = Problem(cfg=SCAN, Om=Om, kt_ref=kt, b_inc=1); n = len(pb.fp); i, j = n-1-inc, n-1-out
            def T(x): return solve(pb, 0.3, x)["T"][i, j]
            xs = np.linspace(max(1.0, s0-5), s0+5, 17); v = [T(x) for x in xs]; a = int(np.clip(np.argmax(v), 1, len(xs)-2))
            r = minimize_scalar(lambda x: -T(x), bounds=(xs[a-1], xs[a+1]), method="bounded", options=dict(xatol=1e-3))
            return T(s0), -r.fun, r.x, n
    base = run(QREF[0])
    for tag, f in (("corrected", COR), ("superseded", OLD)):
        v, m, x, n = run(qm(scaled(f)))
        P(f"{case:9s} {tag:10s}: fixed width {base[0]:.4f} -> {v:.4f}; re-optimised width (+-5 lambda0) {m:.4f} at {x:.3f}; trapped modes {base[3]} -> {n}")
        rows.append([case, tag, base[0], v, m, x, n])
open(os.path.join(CDIR, "out", "tc_corrected.txt"), "w").write("\n".join(lines)+"\n")
with open(os.path.join(CDIR, "out", "tc_corrected.csv"), "w") as fh:
    w = csv.writer(fh); w.writerow("case ratios P_ref_width P_fixed P_reopt s_reopt n_modes".split()); w.writerows(rows)
