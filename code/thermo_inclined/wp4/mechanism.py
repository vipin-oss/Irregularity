"""WP4-C: local spectrum along the dip, coupled-mode predictions, phase accumulation, edge-endpoint asymptotics.
python3 mechanism.py [CASE H0 ...] -> out/mech/CASE_H0.npz and out/mechanism.txt"""
import sys, os, time
import numpy as np
from reduced import *

PARTNER = {"x12": "b2", "x34": "b4", "liu075": "b2", "liu10": "b1", "iso05": "b0"}
CASES = [(c, h) for h in (0.3, 0.1) for c in ("x12", "x34", "liu075", "liu10", "iso05")]
SL = np.round(np.arange(2, 100.001, 0.1), 3)
os.makedirs(os.path.join(OUT, "mech"), exist_ok=True)

def run(case, H0, lines):
    pb = Problem(case, SCAN); L = Local(pb, H0)
    inc, par = f"b{pb.b_inc}", PARTNER[case]
    i, j = L.modes.index(inc), L.modes.index(par)
    curves = {}
    for name, keep in (("two", [inc, par]), ("all", None)):
        T = []
        for sl in SL:
            r = L.solve(sl, keep=keep); a = r["modes"].index(inc)
            row = np.full(len(L.modes), np.nan)
            for b, m in enumerate(r["modes"]): row[L.modes.index(m)] = r["T"][a, b]
            T.append(row)
        curves[name] = np.array(T)
    t = np.linspace(-1, 1, 401); d = H0 * (1 - t**2)
    K = L.kf(d); C = L.Cf(d)
    dk = np.abs(K[:, i] - K[:, j]); tm = t >= 0
    mean_dk = np.trapezoid(dk[tm], t[tm])                      # int_0^1 |dk| dt
    dk0, C0 = dk[0], abs(C[0, i, j])
    # phase accumulated between the two dip edges per unit s/lambda (s = sl / kt_ref)
    per = 2 * np.pi * pb.kt_ref / mean_dk
    # endpoint (slope-jump) asymptotics: |a| ~ 2 C(0) |d'(edge)| / dk(0) * |sin|, d'(edge) = 4 H0 / s
    env_sl = 2 * C0 * 4 * H0 * pb.kt_ref / dk0                # |a|_max = env_sl / (s/lambda)
    np.savez(os.path.join(OUT, "mech", f"{case}_H{H0}.npz"), sl=SL, two=curves["two"], all=curves["all"],
             modes=np.array(L.modes), d=L.d, k=L.K, C=L.C, t=t, inc=inc, partner=par, env_sl=env_sl, period=per)
    lines.append(f"{case} H0 {H0}: incident {inc}, partner {par}; modes {L.modes}; min tracking MAC {L.minmac:.4f}; "
                 f"antisymmetry defect of C {np.abs(L.C + L.C.transpose(0, 2, 1)).max():.1e}")
    lines.append(f"   dk({inc},{par}) edge {dk0:.4f}, min over dip {dk.min():.4f} at d = {d[np.argmin(dk)]:.3f}, max {dk.max():.4f}; "
                 f"|C| edge {C0:.3f}, centre {abs(C[200, i, j]):.3f}; local k~ of {inc} from {L.K[0,i]/2/np.pi:.4f} "
                 f"(edge) to {L.K[-1,i]/2/np.pi:.4f} (centre); k~ (1+d) at centre {L.K[-1,i]/2/np.pi*(1+H0):.4f}")
    lines.append(f"   predicted oscillation period in s/lambda = 2 pi kt / int_0^1 dk dt = {per:.2f}; "
                 f"edge-endpoint envelope |a|^2 <= ({env_sl:.2f} / (s/lambda))^2")
    others = [m for m in L.modes if m not in (inc, par)]
    for m in others:
        q = L.modes.index(m)
        lines.append(f"   coupling to {m}: max |C_{inc},{m}| {np.abs(L.C[:, i, q]).max():.3f}, max |C_{par},{m}| {np.abs(L.C[:, j, q]).max():.3f}")

if __name__ == "__main__":
    args = sys.argv[1:]
    todo = [(c, float(h)) for c, h in zip(args[::2], args[1::2])] or CASES
    lines = [header("PZT4_CLEVITE", "gamma 45 deg, heat off; local-mode coupled equations, mesh p 5")]
    for c, h in todo:
        t0 = time.time()
        try: run(c, h, lines)
        except Exception as ex: lines.append(f"{c} H0 {h}: FAILED {ex!r}")
        print(lines[-1], f"({time.time()-t0:.0f} s)", flush=True)
        open(os.path.join(OUT, "mechanism.txt"), "w").write("\n".join(lines) + "\n")
