"""WP4-A: compare a fresh WP3 rerun (in a scratch copy of the repository) with the committed wp3/out.
usage: python3 regress_wp3.py SCRATCH_REPO  -> out/regression_wp3.txt"""
import os, sys, numpy as np, csv
HERE = os.path.dirname(os.path.abspath(__file__))
old = os.path.join(HERE, "..", "wp3", "out"); new = os.path.join(sys.argv[1], "code/thermo_inclined/wp3/out")
def load(p):
    r = list(csv.reader(l for l in open(p) if not l.startswith("#")))
    return r[0], r[1:]
lines = ["WP4-A regression: fresh rerun of wp3/run_scatter.py versus committed CSV files"]
for c in ("iso05", "liu075", "x12", "liu10", "x34"):
    h0, a = load(os.path.join(old, f"scatter_{c}.csv")); h1, b = load(os.path.join(new, f"scatter_{c}.csv"))
    assert h0 == h1 and len(a) == len(b)
    pw = ph = 0.0
    for x, y in zip(a, b):
        assert x[:4] == y[:4]
        for name, u, v in zip(h0[4:], x[4:], y[4:]):
            u, v = float(u), float(v)
            if np.isnan(u) and np.isnan(v): continue
            if "phase" in name.lower(): ph = max(ph, abs(np.angle(np.exp(1j * (u - v)))))
            else: pw = max(pw, abs(u - v))
    lines.append(f"  {c:7s}: {len(a)} rows; max |difference| power fractions {pw:.1e}, phases {ph:.1e} rad")
open(os.path.join(HERE, "out", "regression_wp3.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
