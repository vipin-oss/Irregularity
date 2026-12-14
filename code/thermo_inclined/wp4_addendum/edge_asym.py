"""GPT point 2: is the maximum over one interference period, times (s/lambda)^2, approaching the edge-jump
estimate env^2 (no fit)?  Reduced model (to 1600) and 2D solution (to 200).  Also how much the rounded
geometry changes the interference phase.  -> out/edge_asym.txt, out/edge_asym.csv"""
from common_add import *
import csv
P = Log("edge_asym.txt", "edge-endpoint asymptotics")
rows = []
for case, H0 in (("x12", 0.3), ("x12", 0.1), ("x34", 0.1), ("x34", 0.3), ("liu10", 0.3)):
    pb = Problem(case, SCAN); L = Local(pb, H0)
    z = np.load(os.path.join(OUT, "mech", f"{case}_H{H0}.npz")); env, per = float(z["env_sl"]), float(z["period"])
    i, j = L.modes.index(INC[case]), L.modes.index(PARTNER[case])
    P(f"{case} H0 {H0}: estimate max power = ({env:.2f} / (s/lambda))^2, predicted period {per:.2f}")
    for W in (50, 100, 200, 400, 800, 1600):
        x = np.linspace(W - 0.6*per, W + 0.6*per, 33)
        y = np.array([L.solve(v)["T"][i, j] for v in x])
        inner = [q for q in range(1, len(x)-1) if y[q] >= y[q-1] and y[q] >= y[q+1]]   # true local maxima only
        k = max(inner, key=lambda q: y[q])
        line = f"  window {W:5d}: reduced max {y[k]:.3e} at {x[k]:.2f}, min {y.min():.1e}, max/estimate {y[k]*(x[k]/env)**2:.3f}"
        fe = float("nan")
        if W <= 200:
            h = x[1] - x[0]
            v = [x[k]-h, x[k], x[k]+h]; f = [solve(pb, H0, a)["T"][i, j] for a in v]
            c = np.polyfit(np.array(v)-x[k], f, 2); fe = c[2] - c[1]**2/(4*c[0]) if c[0] < 0 and abs(c[1]/(2*c[0])) <= h else max(f)
            line += f" | 2D max {fe:.3e}, 2D/estimate {fe*(x[k]/env)**2:.3f}"
        P(line); rows.append([case, H0, W, x[k], y[k], y.min(), fe, (env/x[k])**2])
with open(os.path.join(OUTA, "edge_asym.csv"), "w") as fh:
    w = csv.writer(fh); w.writerow("case H0 window s_over_lambda reduced_max reduced_min fe_max estimate".split()); w.writerows(rows)

P("interference phase int (dk(d(x1)) - dk(0)) dx1 for rounded profiles (geometry changes, so does the phase); cycles = phase/2pi")
for case in ("x12", "x34"):
    pb = Problem(case, SCAN); L = Local(pb, 0.3); i, j = L.modes.index(INC[case]), L.modes.index(PARTNER[case])
    for sl in (6.75, 45, 95):
        s = sl/pb.kt_ref; base = None; out = []
        for f in (0.0, 0.05, 0.15, 0.3, 0.5):
            prof = parabola if f == 0 else smoothed(f*s/2); half = s/2 if f == 0 else prof.support(0.3, s)
            x = np.linspace(-half, half, 40001); d = prof(x, 0.3, s); K = L.kf(d)
            dk = np.abs(K[:, i] - K[:, j]) - abs(L.K[0, i] - L.K[0, j])
            ph = np.trapezoid(dk, x)/(2*np.pi); base = ph if f == 0 else base
            out.append(f"f {f}: support +{100*(2*half/s-1):.1f} %, cycles shift {ph-base:+.3f}")
        P(f"  {case} s/l {sl}: " + "; ".join(out))
