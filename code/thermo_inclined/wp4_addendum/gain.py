"""GPT point 4: the most negative inferred radiation and the largest reciprocity defects of the WP4 scans,
recomputed on refined meshes.  -> out/gain.txt"""
import csv
from common_add import *
import radiation as RAD
P = Log("gain.txt", "negative inferred radiation and reciprocity defect of the coarse scans")
rows = [r for r in csv.reader(open(os.path.join(OUT, "scan_diagnostics.csv"))) if r[0] not in ("case",) and not r[0].startswith("#")]
pts = []
for key, rev in ((3, True), (4, False)):
    for r in sorted(rows, key=lambda r: float(r[key]), reverse=rev)[:3]:
        if (r[0], r[1], r[2]) not in pts: pts.append((r[0], r[1], r[2]))
rec_all = np.array([float(r[3]) for r in rows]); rad_all = np.array([float(r[4]) for r in rows])
P(f"{len(rows)} scan points: reciprocity defect median {np.median(rec_all):.1e}, 99th percentile {np.percentile(rec_all, 99):.1e}, max {rec_all.max():.1e}; "
  f"min inferred radiation {rad_all.min():.1e}; points with inferred radiation < 0: {(rad_all < 0).sum()}, < -1e-6: {(rad_all < -1e-6).sum()}")
meshes = [("scan p5", SCAN), ("p6 scan-layout", dict(SCAN, p=6)), ("fine p6", FINE), ("p7 nS9 Ls4.5 Lp3 epu3", dict(FINE, p=7, nS=9, Ls=4.5, Lp=3.0, nP=6, epu=3.0))]
for c, H, sl in pts:
    P(f"{c} H0 {H} s/l {float(sl)}")
    for name, cfg in meshes:
        pb = Problem(c, cfg); o = solve(pb, float(H), float(sl)); a = int(o["rad"].argmin())
        P(f"   {name:24s}: reciprocity defect {o['recip']:.1e}; min radiated {o['rad'][a]:+.1e} (incident {o['modes'][a]})")
