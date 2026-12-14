"""WP5 task 7: conservative continuation of the x12 conversion maximum below 0.90 Omega0 (H0 = 0.3, heat off).
At each r = Omega/Omega0 the partner power is sampled over s/lambda0 in [2, 70] (step 1) and the best sample
is refined.  Only frequency and width are varied: not a global optimisation.  -> out/freq_low.*"""
import csv
from common5 import *
from scipy.optimize import minimize_scalar
P = Log("freq_low.txt", "heat off; x12 continuation below 0.90 Omega0, H0 0.3")
ref = Problem("x12", SCAN); Om0, kt0 = ref.Om, ref.kt_ref
rows = []
for r in (0.90, 0.875, 0.85, 0.825, 0.80, 0.775, 0.75, 0.70):
    pb = Problem(cfg=SCAN, Om=r*Om0, kt_ref=kt0, b_inc=1)
    labs = [pb.lab[i] for i in pb.fp]
    if "b1" not in labs or "b2" not in labs:
        P(f"r {r}: trapped modes {labs}; partner or incident mode not trapped -> stop"); break
    def T(sl):
        o = solve(pb, 0.3, float(sl)); i, j = o["modes"].index("b1"), o["modes"].index("b2")
        return o["T"][i, j], o
    grid = np.arange(2.0, 70.1, 1.0); v = np.array([T(s)[0] for s in grid]); k = int(v.argmax())
    a = minimize_scalar(lambda s: -T(s)[0], bounds=(grid[k]-1, grid[k]+1), method="bounded", options=dict(xatol=0.01))
    best, o = T(a.x); i = o["modes"].index("b1")
    kts = ", ".join(f"{m} {kk.real/2/np.pi:.4f} (c/cL {r*Om0/kk.real:.4f})" for m, kk in zip(o["modes"], o["k"]))
    P(f"r {r:.3f} (Omega {r*Om0:.4f}): max partner {best:.5f} at s/lambda0 {a.x:.2f} (s/h {a.x/kt0:.2f}); "
      f"same {o['T'][i, i]:.2e}, radiated {o['rad'][i]:.5f}, reflected {o['R'][i].sum():.1e}, recip {o['recip']:.1e}; modes {kts}")
    rows.append([r, r*Om0, a.x, best, o['T'][i, i], o['rad'][i], len(labs)])
    with open(os.path.join(OUT5, "freq_low.csv"), "w") as fh:
        w = csv.writer(fh); w.writerow("r Omega s_over_lambda0 partner same radiated n_modes".split()); w.writerows(rows)
