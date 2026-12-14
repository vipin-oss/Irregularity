"""(i) strongest reference point (x12 pair, r 0.9096, s/lambda0 9.9127) for both sets, at fixed and re-optimised width;
(ii) interference pattern against width at each set's own minimum-gap frequency.  -> out/extra.txt"""
from common6 import *
SETS = {"CLEVITE": QREF[0], "TC20": qm(tang_cao(20))}
lines = []
def P(t): print(t, flush=True); lines.append(t); open(os.path.join(CDIR, "out", "extra.txt"), "w").write("\n".join(lines)+"\n")
def scan(case, q, r, xs):
    ref = Problem(CASES[case]["freq"], SCAN); inc, out = CASES[case]["inc"], CASES[case]["out"]
    with layer(q):
        pb = Problem(cfg=SCAN, Om=r*ref.Om, kt_ref=ref.kt_ref, b_inc=1); n = len(pb.fp)
        return np.array([solve(pb, 0.3, x)["T"][n-1-inc, n-1-out] for x in xs])
xs = np.arange(2.0, 40.01, 0.5)
for name, q in SETS.items():
    v = scan("x12", q, 0.9096, xs); a = int(np.argmax(v)); f = scan("x12", q, 0.9096, [9.9127])[0]
    fine = np.arange(max(2, xs[a]-0.5), xs[a]+0.501, 0.05); w = scan("x12", q, 0.9096, fine); b = int(np.argmax(w))
    P(f"strongest, {name:8s}: fixed width {f:.4f}; best width at the same frequency {w[b]:.4f} at s/l {fine[b]:.2f}")
