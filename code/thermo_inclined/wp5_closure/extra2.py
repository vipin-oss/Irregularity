"""(i) strongest reference point (x12 pair, r 0.9096, s/lambda0 9.9127) for both sets, at fixed and re-optimised width;
(ii) interference pattern against width at each set's own minimum-gap frequency.  (part ii) -> out/extra_nodes.txt"""
from common6 import *
SETS = {"CLEVITE": QREF[0], "TC20": qm(tang_cao(20))}
lines = []
def P(t): print(t, flush=True); lines.append(t); open(os.path.join(CDIR, "out", "extra_nodes.txt"), "w").write("\n".join(lines)+"\n")
def scan(case, q, r, xs):
    ref = Problem(CASES[case]["freq"], SCAN); inc, out = CASES[case]["inc"], CASES[case]["out"]
    with layer(q):
        pb = Problem(cfg=SCAN, Om=r*ref.Om, kt_ref=ref.kt_ref, b_inc=1); n = len(pb.fp)
        return np.array([solve(pb, 0.3, x)["T"][n-1-inc, n-1-out] for x in xs])
xs = np.arange(2.0, 40.01, 0.5)
for case, gaps in (("x12", {"CLEVITE": 1.0016, "TC20": 1.2084}), ("x34", {"CLEVITE": 1.0028, "TC20": 1.2363})):
    for name, q in SETS.items():
        v = scan(case, q, gaps[name], xs)
        mx = [(xs[t], v[t]) for t in range(1, len(v)-1) if v[t] >= v[t-1] and v[t] > v[t+1]]
        mn = [(xs[t], v[t]) for t in range(1, len(v)-1) if v[t] <= v[t-1] and v[t] < v[t+1]]
        P(f"{case} {name:8s} at r {gaps[name]}: maxima " + ", ".join(f"{y:.3f}@{x:.1f}" for x, y in mx) + " | minima " + ", ".join(f"{y:.3f}@{x:.1f}" for x, y in mn))
