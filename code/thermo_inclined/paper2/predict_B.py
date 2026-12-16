"""Paper 2 follow-up, task B: predictions from ONE-DIP data only, written and committed before any new two-dip sweep.

Cases
  up        : M3 -> M4 (b3 -> b4), Omega 7.592830, s/lambda0 6.75 (as docs/22).  Fresh gap range 100-140 lambda0;
              extrema count over 0-100 lambda0 (that range was swept in docs/22, so the count is not blind).
  low_half  : M1 -> M2 (b1 -> b2), Omega 4.956508, s/lambda0 5.0 (as docs/22).  Fresh gap range 50-80 lambda0.
  low_r095  : M1 -> M2 at a second frequency, r = Omega/Omega0 = 0.95 (Omega0 of x12, the paper-1 reference), width
              chosen here from a one-dip width scan so that the one-dip conversion is one half (first crossing of
              T_mn = 0.5 above s/lambda0 = 2).  Gap range 0-50 lambda0.  lambda0 = 1.078167 h as for the lower pair.

Models (D = flux-normalised one-dip transmission matrix with phases at the dip edges, P = diag(exp(i k g))):
  M0     two-path, modes m, n only:      A_nm = D_nm (D_mm e^{i k_m g} + D_nn e^{i k_n g}); closed-form extrema.
  M2f    forward product over all trapped modes:           (D P D)_mn   (the prediction asked for in the brief)
  M2f+s  forward product over the trapped modes and the slow non-trapped mode (raw amplitudes; flux factor at the ends)
A-priori size of what M2f leaves out (from one-dip data, not a bound): forward two-step paths through every
non-trapped mode j, eps(g) = sqrt(P_n/P_m) sum_j |S_RL[n, j] S_RL[j, m]| exp(-Im k_j g) (raw amplitudes); the power
error is then about 2 |A_mn| eps + eps^2.  Reflection paths are left out (one-dip reflection <= 1e-6).
Run: python3 predict_B.py -> out/followup/prediction_B.txt, prediction_B.json, B_width_scan_r095.csv"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, datetime, numpy as np
from scipy.optimize import minimize_scalar, brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A
C = A.C
A.SL_HALF = 5.0
OUT = os.path.join(HERE, "out", "followup"); os.makedirs(OUT, exist_ok=True)
SLOW = {"up": 6.0200, "low_half": 4.3210, "low_r095": None}
R_EXTRA = 0.95

class OneDip:
    def __init__(self, pb, sl, inc_lab, par_lab, slow_ref=None):
        self.pb = pb; self.sl = sl; self.s = sl / pb.kt_ref; self.lam0 = 1 / pb.kt_ref
        self.lab = [pb.lab[i] for i in pb.fp]; self.m = self.lab.index(inc_lab); self.n = self.lab.index(par_lab)
        self.Sd = A.dip_S(pb, A.dip_Z(pb, self.s)); self.t1, self.r1 = A.flux(pb, self.Sd)
        self.N = len(pb.fi); self.kf, _ = A.kf_kb(pb); self.ftr, _ = A.trapped_idx(pb)
        self.k = self.kf[self.ftr].real
        self.Pf = pb.md.P[np.array(pb.fi)]
        nt = [j for j in range(self.N) if j not in self.ftr]
        if slow_ref is None: slow_ref = min((self.kf[j] for j in nt), key=lambda z: z.imag).real
        self.js = min(nt, key=lambda j: abs(self.kf[j] - slow_ref) if slow_ref else self.kf[j].imag)
        self.nt = nt
    def M0(self, g):
        m, n, t = self.m, self.n, self.t1; P = np.exp(1j * self.k * g)
        return t[m, n] * (t[m, m] * P[m] + t[n, n] * P[n])
    def M2f(self, g):
        t = self.t1; return (t @ (np.exp(1j * self.k * g)[:, None] * t))[self.m, self.n]
    def M2fs(self, g):
        idx = list(self.ftr) + [self.js]; N = self.N; Ts = self.Sd[N:, :N][np.ix_(idx, idx)]
        e = np.zeros(len(idx), complex); e[self.m] = 1
        a = Ts @ (np.exp(1j * self.kf[idx] * g) * (Ts @ e))
        jm, jn = self.ftr[self.m], self.ftr[self.n]
        return a[self.n] * np.sqrt(abs(self.Pf[jn]) / abs(self.Pf[jm]))
    def eps(self, g):
        N = self.N; RL = self.Sd[N:, :N]; jm, jn = self.ftr[self.m], self.ftr[self.n]
        v = sum(abs(RL[jn, j] * RL[j, jm]) * np.exp(-self.kf[j].imag * g) for j in self.nt)
        return float(v * np.sqrt(abs(self.Pf[jn]) / abs(self.Pf[jm])))

def extrema(f, lo, hi, lam, step=0.005):
    gl = np.arange(lo, hi + 1e-9, step); v = np.array([f(x * lam) for x in gl]); out = {"max": [], "min": []}
    for i in range(1, len(gl) - 1):
        for kind, cond in (("max", v[i] > v[i - 1] and v[i] >= v[i + 1]), ("min", v[i] < v[i - 1] and v[i] <= v[i + 1])):
            if cond:
                sg = -1 if kind == "max" else 1
                o = minimize_scalar(lambda x: sg * f(x * lam), bounds=(gl[i - 1], gl[i + 1]), method="bounded", options=dict(xatol=1e-7))
                out[kind].append((float(o.x), float(f(o.x * lam))))
    return out

def two_path_closed(d, lo, hi):
    m, n, t = d.m, d.n, d.t1
    dk = d.k[n] - d.k[m]; ph0 = np.angle(t[n, n]) - np.angle(t[m, m])
    per = 2 * np.pi / abs(dk) / d.lam0
    res = {}
    for kind, target in (("max", 0.0), ("min", np.pi)):
        # phi = ph0 + dk g = target + 2 pi q
        gs = []
        for q in range(-400, 400):
            g = (target + 2 * np.pi * q - ph0) / dk / d.lam0
            if lo <= g <= hi: gs.append(float(g))
        res[kind] = sorted(gs)
    Pmax = abs(t[m, n])**2 * (abs(t[m, m]) + abs(t[n, n]))**2; Pmin = abs(t[m, n])**2 * (abs(t[m, m]) - abs(t[n, n]))**2
    return per, res, Pmax, Pmin

def case_extra(P):
    """r = 0.95: one-dip width scan, width with T_mn = 0.5 (first crossing above s/lambda0 = 2)."""
    ref = C.Problem("x12", C.SCAN)
    pb = C.Problem(cfg=C.SCAN, Om=R_EXTRA * ref.Om, kt_ref=ref.kt_ref, b_inc=1)
    lab = [pb.lab[i] for i in pb.fp]
    P(f"low_r095: Omega = {R_EXTRA} x {ref.Om:.6f} = {pb.Om:.6f}; trapped modes {lab}; "
      + ", ".join(f"{pb.lab[i]} k h {pb.md.k[i].real:.6f}" for i in pb.fp))
    def T12(sl):
        d = OneDip(pb, sl, "b1", "b2"); return abs(d.t1[d.m, d.n])**2, d
    rows = []; prev = None; root = None
    for sl in np.round(np.arange(2.0, 12.0 + 1e-9, 0.25), 4):
        T, d = T12(sl); rad = 1 - (abs(d.t1[d.m])**2).sum() - (abs(d.r1[d.m])**2).sum(); rows.append((sl, T, rad))
        if prev is not None and root is None and (prev[1] - 0.5) * (T - 0.5) < 0:
            root = brentq(lambda x: T12(x)[0] - 0.5, prev[0], sl, xtol=1e-6)
        prev = (sl, T)
    with open(os.path.join(OUT, "B_width_scan_r095.csv"), "w") as fh:
        fh.write(f"# one-dip width scan, M1 -> M2, Omega {pb.Om:.6f} (r = {R_EXTRA}), H0/h 0.3, scan mesh\ns_over_lambda0,T_b1_b2,rad\n")
        for r in rows: fh.write(f"{r[0]:.4f},{r[1]:.9e},{r[2]:.9e}\n")
    P(f"  width scan s/lambda0 2-12 (step 0.25): T_b1->b2 from {min(r[1] for r in rows):.4f} to {max(r[1] for r in rows):.4f}; "
      f"first crossing of 0.5 at s/lambda0 = {root:.6f} (chosen width, rounded to {round(root, 3)})")
    return pb, round(root, 3)

def predict(P, js, name, d, ranges, count_range=None):
    lam = d.lam0; m, n = d.m, d.n
    one_T = abs(d.t1[m])**2; one_rad = 1 - one_T.sum() - (abs(d.r1[m])**2).sum()
    P(f"\n{name}: Omega {d.pb.Om:.6f}, s/lambda0 {d.sl}, lambda0/h {lam:.6f}, modes {d.lab}, incident {d.lab[m]}, partner {d.lab[n]}")
    P(f"  one dip: T " + ", ".join(f"{d.lab[j]} {one_T[j]:.6f}" for j in range(len(d.lab))) + f"; rad {one_rad:.6f}")
    P(f"  slow mode used in M2f+s: k h = {d.kf[d.js].real:.5f}{d.kf[d.js].imag:+.5f}i (decay length {1 / d.kf[d.js].imag / lam:.1f} lambda0)")
    per, cl, Pmax, Pmin = two_path_closed(d, *ranges)
    P(f"  M0 two-path: period {per:.4f} lambda0, value max {Pmax:.6f}, min {Pmin:.6f}")
    P(f"    maxima g/lambda0: " + ", ".join(f"{g:.4f}" for g in cl["max"]))
    P(f"    minima g/lambda0: " + ", ".join(f"{g:.4f}" for g in cl["min"]))
    rec = dict(Omega=d.pb.Om, s_over_lambda0=d.sl, lambda0=lam, modes=d.lab, inc=d.lab[m], partner=d.lab[n], k=d.k.tolist(),
               one_dip_T=one_T.tolist(), one_dip_rad=float(one_rad), range=list(ranges),
               M0=dict(period=per, max=cl["max"], min=cl["min"], P_max=float(Pmax), P_min=float(Pmin)))
    for key, f in (("M2f", d.M2f), ("M2f+s", d.M2fs)):
        ex = extrema(lambda g: abs(f(g))**2, ranges[0], ranges[1], lam)
        P(f"  {key}: {len(ex['max'])} maxima, {len(ex['min'])} minima in {ranges[0]:g}-{ranges[1]:g} lambda0")
        P(f"    maxima (g/lambda0, P): " + "; ".join(f"{g:.4f}, {v:.6f}" for g, v in ex["max"]))
        P(f"    minima (g/lambda0, P): " + "; ".join(f"{g:.4f}, {v:.6f}" for g, v in ex["min"]))
        rec[key] = ex
        if count_range and key == "M2f":
            exc = extrema(lambda g: abs(f(g))**2, count_range[0], count_range[1], lam, step=0.01)
            P(f"    count over {count_range[0]:g}-{count_range[1]:g} lambda0 (range already swept in docs/22, not blind): "
              f"{len(exc['max'])} maxima, {len(exc['min'])} minima")
            rec["M2f_count"] = dict(range=list(count_range), n_max=len(exc["max"]), n_min=len(exc["min"]), max=exc["max"], min=exc["min"])
    e0, e1 = d.eps(ranges[0] * lam), d.eps(ranges[1] * lam)
    amax = max(v for _, v in rec["M2f"]["max"]) if rec["M2f"]["max"] else 0
    P(f"  a-priori size of the non-trapped forward paths left out of M2f: eps = {e0:.2e} (g = {ranges[0]:g}) to {e1:.2e} "
      f"(g = {ranges[1]:g}) in amplitude; power error about 2 |A| eps + eps^2 <= {2 * np.sqrt(amax) * e0 + e0**2:.1e}")
    rec["eps"] = [e0, e1]
    js[name] = rec

if __name__ == "__main__":
    L = []; js = {}
    def P(s=""): L.append(s); print(s, flush=True)
    now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    P(f"Task B predictions from one-dip data only, written {now}, before any new two-dip computation (branch paper2-array-pilot2).")
    P("Partner power P_n = |t_mn|^2 after two identical dips, g = edge-to-edge gap in lambda0.  Models as in predict_B.py.")
    pb, sl_extra = case_extra(P)
    pbu, slu, _, _ = A.case("up"); predict(P, js, "up", OneDip(pbu, slu, "b3", "b4", SLOW["up"]), (100.0, 140.0), (0.0, 100.0))
    pbl, sll, _, _ = A.case("low_half"); predict(P, js, "low_half", OneDip(pbl, sll, "b1", "b2", SLOW["low_half"]), (50.0, 80.0))
    predict(P, js, "low_r095", OneDip(pb, sl_extra, "b1", "b2"), (0.0, 50.0))
    js["low_r095"]["r"] = R_EXTRA
    P("""
Expected accuracy and what counts as failure (fixed before the sweep):
 up (100-140 lambda0), M2f against the full trace M3:
   expected: every M2f extremum has an M3 extremum of the same kind within 0.1 lambda0, values within 2e-3 (the
   docs/22 window 20-100 lambda0 gave 8e-4 in power; eps above is the one-dip estimate of the omitted paths).
   failure: an M2f maximum or minimum with no M3 extremum of the same kind within 0.5 lambda0, a value differing by
   more than 5e-3, or a different number of maxima in 100-140 lambda0.
   M0 (two-path) is expected to fail here (third trapped mode b2); it is listed for comparison only.
 low_half (50-80 lambda0) and low_r095 (0-50 lambda0), M0 two-path against M3:
   expected (from the 0-50 lambda0 result of docs/22): minima within 0.2 lambda0, maxima within 0.6 lambda0, maximum
   values within 0.03 of the predicted value, minimum values below 1e-3.
   failure: a minimum off by more than 0.5 lambda0 or a maximum off by more than 1.5 lambda0, a maximum value off by
   more than 0.06, or a minimum value above 1e-2.
   For low_r095 the half-conversion design rule (two half-converters at a predicted maximum give near-complete
   conversion, at a predicted minimum near-complete suppression) counts as confirmed at this frequency if the M3
   maxima exceed 0.9 and the M3 minima stay below 1e-2.
 M2f and M2f+s are reported beside M0 for the lower pair; no separate pass mark is set for them.""")
    open(os.path.join(OUT, "prediction_B.txt"), "w").write("\n".join(L) + "\n")
    js["written_utc"] = now
    json.dump(js, open(os.path.join(OUT, "prediction_B.json"), "w"), indent=1)
