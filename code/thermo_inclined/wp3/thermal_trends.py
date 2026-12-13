"""WP3 part C: thermal damping through the avoided crossing k~ ~ 0.927 (branches b1, b2), gamma 45 deg,
data set PZT4_CLEVITE / CoFe2O4, dT = 0.  Reported only as dimensionless trends:
  delta = -Im c / Re c (temporal damping per radian), and the ratio of each law to Fourier on the same branch.
Thermal constants are ASSUMED (not measured for these materials):
  set A = values in materials.py (PZT K 1.25 W/mK, C 420 J/kgK, p3 0; CFO K 3.2, C 640, m3 0)
  set B = PZT p3 -2.36e-4 C/m^2K, PZT K 1.8 W/mK, CFO C 600 J/kgK (docs/12 best estimates)
Relaxation times are set through omega*tau (omega of the root), so only the dimensionless products matter.
Each heat-on root starts from the tracked heat-off root (out/crossings_tracks.csv) and is checked by MAC (>= 0.99)."""
import csv
from common3 import *
DS = "PZT4_CLEVITE"
lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
P(header(DS, "gamma 45 deg, dT = 0; thermal constants ASSUMED (sets A, B); results are dimensionless"))
L0 = DATASETS[DS]; S0 = CoFe2O4
SETS = {"A": (L0, S0), "B": (dict(L0, p3=-2.36e-4, K1=1.8, K3=1.8), dict(S0, C=600.0))}
rows = [r for r in csv.reader(l for l in open(os.path.join(OUT3, "crossings_tracks.csv")) if not l.startswith("#"))][1:]
track = {}
for cr, b, kt, c, sh, lay in rows:
    if cr == "1-2": track.setdefault(int(b), {})[round(float(kt), 6)] = float(c)
KTS = [0.85, 0.875, 0.9, 0.9275, 0.95, 0.975, 1.0]
def laws(om):
    return [("Fourier", dict(law="fourier")),
            ("LS wt0=0.1", dict(law="LS", tau0=0.1/om)), ("LS wt0=1", dict(law="LS", tau0=1.0/om)),
            ("MGT wt=1, tK*/K=0", dict(law="MGT", tau=1.0/om, kstar_ratio=0.0)),
            ("MGT wt=1, tK*/K=0.5", dict(law="MGT", tau=1.0/om, kstar_ratio=0.5*om)),
            ("MGT wt=1, tK*/K=0.9", dict(law="MGT", tau=1.0/om, kstar_ratio=0.9*om))]
out = []
for hh in (1e-6, 1e-7):
    for sname, (L, S) in SETS.items():
        P(f"h = {hh:.0e} m, thermal set {sname}")
        for b in (1, 2):
            for kt in KTS:
                k = 2*np.pi*kt/hh; c0 = track[b][round(kt, 6)]*CL
                t0L, t0S = media3(45, DS, thermal=False, L=L, S=S)
                cb, ib = S2.solve_c(c0 + 0j, k, hh, t0L, t0S, FOURIER); mb = S2.Mode(ib["system"])
                tL, tS = media3(45, DS, thermal=True, L=L, S=S)
                om = k*cb.real; res = []
                for nm, mdl in laws(om):
                    c, inf = S2.solve_c(cb, k, hh, tL, tS, mdl)
                    ok = S2.accept(inf); mac = S2.mac(mb, S2.Mode(inf["system"])) if ok else 0
                    if not ok or mac < 0.99:
                        res.append((nm, np.nan)); continue
                    res.append((nm, -c.imag/c.real))
                dF = res[0][1]
                P(f"  b{b} k~ {kt:.4f}: delta_Fourier {dF:.3e}; ratios to Fourier: " + ", ".join(f"{nm} {d/dF:.3f}" for nm, d in res[1:]))
                out.append([hh, sname, b, kt, cb.real/CL] + [d for _, d in res])
with open(os.path.join(OUT3, "thermal_trends.csv"), "w") as f:
    f.write("# " + header(DS, "thermal constants assumed") + "\n")
    f.write("h_m,thermal_set,branch,k_tilde,c_over_cL," + ",".join(nm.replace(",", ";") for nm, _ in laws(1.0)) + "\n")
    for r in out: f.write(",".join(str(x) for x in r) + "\n")
save3("thermal_trends.txt", lines)
