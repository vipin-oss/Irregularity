"""per-width diagnostics and relative transmitted phase from the raw scan files -> out/scan_diagnostics.csv
phase_partner_minus_same = arg(t_partner / t_same), both referred to x1 = 0."""
import os, csv, numpy as np
from common4 import *
from core import OUT, header
rows = []
for H0 in (0.1, 0.3):
    for c in INC:
        d = load(c, H0).drop_duplicates(["s_over_lambda", "incident", "kind", "outgoing"])
        for sl, g in d.groupby("s_over_lambda"):
            T = g[g.kind == "T"].pivot(index="incident", columns="outgoing", values="power")
            T = T.loc[T.columns].values
            rad = g[g.kind == "rad"].power.values; R = g[g.kind == "R"].power.values
            t = g[(g.kind == "T") & (g.incident == INC[c])].set_index("outgoing")
            a = complex(t.re[INC[c]], t.im[INC[c]]); b = complex(t.re[PARTNER[c]], t.im[PARTNER[c]])
            rows.append([c, H0, sl, f"{np.abs(T - T.T).max():.2e}", f"{rad.min():.2e}", f"{R.max():.2e}",
                         f"{np.angle(b / a):.6f}" if min(abs(a), abs(b)) > 1e-3 else ""])
with open(os.path.join(OUT, "scan_diagnostics.csv"), "w") as f:
    f.write("# " + header("PZT4_CLEVITE") + "\n"); w = csv.writer(f)
    w.writerow("case H0 s_over_lambda reciprocity_defect min_radiated max_reflected phase_partner_minus_same".split()); w.writerows(rows)
x = np.array([[float(r[3]), float(r[4]), float(r[5])] for r in rows])
print(f"{len(rows)} widths; max reciprocity defect {x[:,0].max():.1e}; min radiated {x[:,1].min():.1e}; max reflected {x[:,2].max():.1e}")
