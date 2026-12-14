"""WP4-D: per-channel convergence at the conversion maximum, a minimum and an intermediate width.
python3 converge.py CASE H0 -> out/conv/CASE_H0.txt / .csv"""
import sys, os, csv, time
import numpy as np
from core import *
from common4 import *

VAR = [("reference p7 Ls4.5 Lp3", dict(p=7, nS=8, nP=6, Ls=4.5, Lp=3.0, epu=2.5)),
       ("p 6", dict(p=6)), ("p 7", dict(p=7)), ("epu 3 (x1 mesh)", dict(epu=3.0)), ("layer nL 3", dict(nL=3)),
       ("substrate nS 6", dict(nS=6)), ("depth Ls 4.5, nS 6", dict(Ls=4.5, nS=6)), ("depth Ls 6, nS 9", dict(Ls=6.0, nS=9)),
       ("PML Lp 3, nP 5", dict(Lp=3.0, nP=5)), ("PML nP 6", dict(nP=6)), ("PML beta 1.5", dict(beta=1.5)),
       ("PML beta 6", dict(beta=6.0)), ("margin 2.5", dict(margin=2.5))]

def points(case, H0):
    T, R, rad = summary(case, H0); c = T[PARTNER[case]]
    smax = float(c.idxmax())
    after = c[(c.index > smax) & (c.index <= smax + 25)]
    smin = float(after.idxmin()) if len(after) else float(c.idxmin())
    mid = float(c.index[np.argmin(np.abs(c.index.values - 0.5 * (smax + smin)))])
    return [("max", smax), ("min", smin), ("intermediate", mid)]

def main(case, H0):
    os.makedirs(os.path.join(OUT, "conv"), exist_ok=True)
    pts = points(case, H0); lines = [header("PZT4_CLEVITE", f"convergence {case} H0 {H0}; base = scan mesh {SCAN}")]; rows = []
    base = {}
    for name, ch in [("base", {})] + VAR:
        cfg = dict(SCAN); cfg.update(ch); pb = Problem(case, cfg)
        for tag, sl in pts:
            o = solve(pb, H0, sl); m = o["modes"]; i = m.index(INC[case])
            val = dict(T={x: o["T"][i, j] for j, x in enumerate(m)}, Rtot=o["R"][i].sum(), rad=o["rad"][i],
                       ph={x: np.angle(o["t"][i, j]) for j, x in enumerate(m)}, rec=o["recip"])
            if name == "base": base[tag] = val
            b = base[tag]
            dT = {x: val["T"][x] - b["T"][x] for x in m}
            dph = {x: np.angle(np.exp(1j * (val["ph"][x] - b["ph"][x]))) for x in m if b["T"][x] > 0.01}
            for x in m:
                rows.append([case, H0, tag, sl, name, x, val["T"][x], dT[x], dph.get(x, ""), val["Rtot"], val["rad"]])
            lines.append(f"  {tag:12s} s/l {sl:7.3f} | {name:24s} | T " + ", ".join(f"{x} {val['T'][x]:.5f}({dT[x]:+.1e})" for x in m)
                         + f" | rad {val['rad']:.5f}({val['rad']-b['rad']:+.1e}) | R {val['Rtot']:.1e} | max phase diff "
                         + (f"{max(map(abs, dph.values())):.1e}" if dph else "-") + f" | recip {val['rec']:.1e}")
        print(name, flush=True)
    # location and height of the maximum: parabola through five widths, base and reference meshes
    sm = pts[0][1]
    for name, ch in (("base", {}), ("reference", VAR[0][1])):
        cfg = dict(SCAN); cfg.update(ch); pb = Problem(case, cfg)
        x = sm + np.array([-0.6, -0.3, 0, 0.3, 0.6]); y = []
        for sl in x:
            o = solve(pb, H0, float(sl)); m = o["modes"]; y.append(o["T"][m.index(INC[case]), m.index(PARTNER[case])])
        a, b_, c_ = np.polyfit(x, y, 2)
        xs = -b_ / (2 * a) if a < 0 else float("nan")
        xs = min(max(xs, x[0]), x[-1]) if a < 0 else x[int(np.argmax(y))]
        lines.append(f"  maximum of T({PARTNER[case]}), {name}: s/lambda {xs:.3f}, value {np.polyval([a, b_, c_], xs):.5f}")
    open(os.path.join(OUT, "conv", f"{case}_H{H0}.txt"), "w").write("\n".join(lines) + "\n")
    with open(os.path.join(OUT, "conv", f"{case}_H{H0}.csv"), "w") as f:
        f.write("# " + header("PZT4_CLEVITE") + "\n"); w = csv.writer(f)
        w.writerow("case H0 point s_over_lambda variant outgoing T dT_vs_base dphase_vs_base R_total radiated".split()); w.writerows(rows)

if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]))
