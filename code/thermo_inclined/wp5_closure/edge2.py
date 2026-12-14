"""Edge sensitivity for both material sets: sharp parabola vs C1-rounded edges (half-width delta = f s/2, f = 0.25 and 0.5), wide dips,
x12 pair at the reference frequency and at each set's own minimum-gap frequency.  -> out/edge2.txt/.csv"""
from common6 import *
ref = Problem("x12", SCAN); Om0, kt = ref.Om, ref.kt_ref
SETS = {"CLEVITE": (QREF[0], 1.0016), "TC20": (qm(tang_cao(20)), 1.2084)}
lines, rows = [], []
def P(t):
    print(t, flush=True); lines.append(t); open(os.path.join(CDIR, "out", "edge2.txt"), "w").write("\n".join(lines)+"\n")
widths = [20, 28, 36, 45, 58]
for name, (q, rgap) in SETS.items():
    for r in (1.0, rgap):
        with layer(q):
            pb = Problem(cfg=SCAN, Om=r*Om0, kt_ref=kt, b_inc=1); n = len(pb.fp); i, j = n-2, n-3
            res = {}
            for tag, f in (("sharp", 0.0), ("f0.25", 0.25), ("f0.5", 0.5)):
                v = []
                for sl in widths:
                    prof = parabola if f == 0 else smoothed(f*sl/kt/2)
                    o = solve(pb, 0.3, sl, profile=prof); v.append(o["T"][i, j]); rows.append([name, r, tag, sl, v[-1]])
                res[tag] = np.array(v)
        P(f"{name:8s} r {r:.4f}, partner at s/l {widths}: " + " | ".join(f"{t} " + " ".join(f"{x:.4f}" for x in v_) + f" (max {v_.max():.3f})" for t, v_ in res.items()))
with open(os.path.join(CDIR, "out", "edge2.csv"), "w") as fh:
    w = csv.writer(fh); w.writerow("set r profile s_over_lambda0 partner".split()); w.writerows(rows)
