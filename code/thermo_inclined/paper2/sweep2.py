"""Step 3b: two-dip gap sweep and the hierarchy of reduced models (run after predict2.py; prediction committed first).

Models for the partner amplitude after N = 2 identical dips (all built from the same one-dip modal S-matrix Sd):
  M0  two-path       : forward only, modes m and n only:            (D P D)_nm (the prediction of predict2.py)
  M1  + reflection   : modes m, n forward and backward at the junction, Redheffer composition
  M2f + trapped (fwd): forward only, all trapped modes:              (D P D) over all trapped modes
  M2  + trapped      : all trapped modes forward and backward       (= trapped-mode cascade (iii) of step 2)
  M3  full trace     : all 2N flat-guide modes at the junction (evanescent and PML / substrate modes included)
                       (= modal full-trace cascade (ii'), checked against the direct solve in step 2)
In every model the one-dip data already contain the radiation loss of a single dip (D is sub-unitary).  What M3 adds
over M2 is the field that dip 1 sends into the non-trapped modes (substrate radiation, evanescent near field) and that
reaches dip 2 across the gap.
Run: python3 sweep2.py -> out/array/sweep_<case>.csv, out/array/sweep_compare.txt, out/array/sweep.json"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A, smat
from scipy.optimize import minimize_scalar
A.SL_HALF = 5.0
PRED = json.load(open(os.path.join(A.OUT, "prediction.json")))
STEP = 0.02                                   # lambda0
RANGE = {"low": 50.0, "low_half": 50.0, "up": 100.0}

def sub_cascade(pb, Sd, g, jf, jb):
    """dip * flat(g) * dip with only junction modes jf (positions in pb.fi) / jb (positions in pb.bi)."""
    N = len(pb.fi); kf, kb = A.kf_kb(pb)
    SdL = A._restrict_right(Sd, N, jf, jb); SdR = A._restrict_left(Sd, N, jf, jb)
    n = len(jf); Sg = smat.flat(kf[jf], kb[jb], g)
    S_, nL = smat.star(SdL, N, Sg, n); S_, nL = smat.star(S_, nL, SdR, n)
    return S_

class Models:
    def __init__(self, name):
        self.name = name
        self.pb, self.sl, self.inc, self.par = A.case(name); pb = self.pb
        self.s = self.sl / pb.kt_ref; self.lam0 = 1 / pb.kt_ref
        self.Sd = A.dip_S(pb, A.dip_Z(pb, self.s))
        self.t1, self.r1 = A.flux(pb, self.Sd)
        self.k = pb.md.k[pb.fp].real
        self.fi, self.bi = A.trapped_idx(pb)
        m, n = self.inc, self.par; self.mn_f = [self.fi[m], self.fi[n]]; self.mn_b = [self.bi[m], self.bi[n]]
    def all(self, g):
        """incident-row results of every model: dict model -> (t row over trapped modes, R total, rad)."""
        pb, m, n = self.pb, self.inc, self.par; out = {}
        Pm = np.exp(1j * self.k * g)
        t0 = np.zeros(len(self.k), complex)
        t0[n] = self.t1[m, n] * (self.t1[m, m] * Pm[m] + self.t1[n, n] * Pm[n])
        t0[m] = self.t1[m, m]**2 * Pm[m] + self.t1[m, n] * self.t1[n, m] * Pm[n]
        out["M0"] = (t0, np.nan, np.nan)
        tf = self.t1 @ np.diag(Pm) @ self.t1
        out["M2f"] = (tf[m], 0.0, 1 - (abs(tf[m])**2).sum())
        for key, S in (("M1", sub_cascade(pb, self.Sd, g, self.mn_f, self.mn_b)),
                       ("M2", sub_cascade(pb, self.Sd, g, self.fi, self.bi)),
                       ("M3", A.cascade_modal(pb, self.Sd, g))):
            t, r = A.flux(pb, S); q = A.summary(t, r)
            out[key] = (t[m], q["R"][m].sum(), q["rad"][m])
            if key == "M3": out["M3_R"] = q["R"][m]
        return out

def extrema(f, gs, vals, kind):
    """local extrema of vals on the grid, refined by a bounded scalar search."""
    idx = [i for i in range(1, len(gs) - 1) if (vals[i] > vals[i - 1] and vals[i] >= vals[i + 1]) if kind == "max"] if kind == "max" else \
          [i for i in range(1, len(gs) - 1) if (vals[i] < vals[i - 1] and vals[i] <= vals[i + 1])]
    res = []
    for i in idx:
        sgn = -1 if kind == "max" else 1
        o = minimize_scalar(lambda g: sgn * f(g), bounds=(gs[i - 1], gs[i + 1]), method="bounded", options=dict(xatol=1e-7))
        res.append((o.x, f(o.x)))
    return res

if __name__ == "__main__":
    L = []; js = {}
    def P(s): L.append(s); print(s, flush=True)
    P("Step 3b: two-dip gap sweep (sweep2.py).  Partner power P_n = |t_mn|^2 for the incident mode m; g in lambda0.")
    for name in ("low", "low_half", "up"):
        M = Models(name); pb = M.pb; lam0 = M.lam0; m, n = M.inc, M.par; t_start = time.time()
        gl = np.round(np.arange(0, RANGE[name] + 1e-9, STEP), 6); rows = []
        for x in gl:
            o = M.all(x * lam0); rows.append(o)
        lab = [pb.lab[i] for i in pb.fp]
        keys = ("M0", "M1", "M2f", "M2", "M3")
        Pn = {k: np.array([abs(o[k][0][n])**2 for o in rows]) for k in keys}
        Pm = {k: np.array([abs(o[k][0][m])**2 for o in rows]) for k in keys}
        with open(os.path.join(A.OUT, f"sweep_{name}.csv"), "w") as fh:
            fh.write(f"# {name}: N = 2, Omega {pb.Om:.6f}, s/lambda0 {M.sl}, lambda0/h {lam0:.6f}, modes {lab}, incident {lab[m]}, partner {lab[n]}\n")
            fh.write("# t_<model>_<mode> re/im = flux-normalised amplitude of the incident mode into trapped mode; R_M3 = reflected (trapped) power; rad = 1 - T - R\n")
            hdr = ["g_over_lambda0", "g_over_h"] + [f"t_{k}_{lab[j]}_{c}" for k in keys for j in range(len(lab)) for c in ("re", "im")] + \
                  ["R_M1", "R_M2", "R_M3", "rad_M1", "rad_M2", "rad_M3"]
            fh.write(",".join(hdr) + "\n")
            for x, o in zip(gl, rows):
                v = [f"{x:.4f}", f"{x * lam0:.6f}"] + [f"{z:.9e}" for k in keys for t_ in o[k][0] for z in (t_.real, t_.imag)] + \
                    [f"{o[k][1]:.6e}" for k in ("M1", "M2", "M3")] + [f"{o[k][2]:.9e}" for k in ("M1", "M2", "M3")]
                fh.write(",".join(v) + "\n")
        pr = PRED[name]
        P(f"\n{name}: modes {lab}, incident {lab[m]}, partner {lab[n]}; one dip T_mn {abs(M.t1[m, n])**2:.6f}; sweep 0-{RANGE[name]} lambda0 step {STEP}; {time.time() - t_start:.0f} s")
        P(f"  partner power range: M0 {Pn['M0'].min():.6f}-{Pn['M0'].max():.6f}; M3 {Pn['M3'].min():.6f}-{Pn['M3'].max():.6f}")
        f3 = lambda g: abs(M.all(g * lam0)["M3"][0][n])**2
        cmp = {}
        for kind in ("max", "min"):
            ext = extrema(f3, gl, Pn["M3"], kind)
            pg = pr[f"g_{kind}_lambda0"]
            P(f"  M3 {kind}ima (g/lambda0, P_n):  " + "; ".join(f"{g:.4f}, {v:.6f}" for g, v in ext))
            P(f"  predicted {kind}ima (g/lambda0):  " + "; ".join(f"{g:.4f}" for g in pg) + f"  (value {pr['P_' + kind]:.6f})")
            pairs = []
            for g, v in ext:
                if pg:
                    j = int(np.argmin([abs(g - q) for q in pg])); pairs.append(dict(g_M3=g, P_M3=v, g_pred=pg[j], P_pred=pr["P_" + kind], dg=g - pg[j], dP=v - pr["P_" + kind]))
            for q in pairs:
                P(f"    computed {q['g_M3']:.4f} vs predicted {q['g_pred']:.4f}: dg = {q['dg']:+.4f} lambda0 ({q['dg'] * lam0:+.4f} h); P {q['P_M3']:.6f} vs {q['P_pred']:.6f}: dP = {q['dP']:+.6f}")
            cmp[kind] = pairs
        # error of each reduced model against M3 (absolute, complex partner amplitude and partner power) versus g
        P("  max |t_mn(model) - t_mn(M3)| and |P_n(model) - P_n(M3)| over g windows (lambda0):")
        wins = [(0, 0.5), (0.5, 1), (1, 2), (2, 5), (5, 10), (10, 20), (20, RANGE[name])]
        tn = {k: np.array([o[k][0][n] for o in rows]) for k in keys}
        tm = {k: np.array([o[k][0][m] for o in rows]) for k in keys}
        errs = {}
        for k in ("M0", "M1", "M2f", "M2"):
            line = []
            for a, b in wins:
                sel = (gl >= a) & (gl <= b)
                e1 = np.abs(tn[k][sel] - tn["M3"][sel]).max(); e2 = np.abs(Pn[k][sel] - Pn["M3"][sel]).max()
                e3 = np.abs(Pm[k][sel] - Pm["M3"][sel]).max(); line.append((a, b, e1, e2, e3))
            errs[k] = line
            P(f"    {k:4s}: " + "; ".join(f"[{a:g},{b:g}] {e1:.1e}/{e2:.1e}" for a, b, e1, e2, e3 in line))
        P("    (same, incident-mode power |P_m(model) - P_m(M3)|):")
        for k in ("M0", "M1", "M2f", "M2"):
            P(f"    {k:4s}: " + "; ".join(f"[{a:g},{b:g}] {e3:.1e}" for a, b, e1, e2, e3 in errs[k]))
        # power destination at the first computed partner minimum and maximum
        dest = {}
        for kind in ("min", "max"):
            if not cmp[kind]: continue
            g = cmp[kind][0]["g_M3"]; o = M.all(g * lam0)
            T3 = abs(o["M3"][0])**2; T2 = abs(o["M2"][0])**2; T0 = abs(o["M0"][0])**2
            dest[kind] = dict(g=g, T_M3=T3.tolist(), R_M3=float(o["M3"][1]), rad_M3=float(o["M3"][2]), T_M2=T2.tolist(), R_M2=float(o["M2"][1]), rad_M2=float(o["M2"][2]))
            P(f"  power destination at the first partner {kind}imum g/lambda0 = {g:.4f}:")
            P(f"    M3: T " + ", ".join(f"{lab[j]} {T3[j]:.6f}" for j in range(len(lab))) + f"; R {o['M3'][1]:.2e}; rad {o['M3'][2]:.6f}")
            P(f"    M2: T " + ", ".join(f"{lab[j]} {T2[j]:.6f}" for j in range(len(lab))) + f"; R {o['M2'][1]:.2e}; rad {o['M2'][2]:.6f}")
            P(f"    M0: partner {T0[n]:.6f}, incident {T0[m]:.6f}")
            one = abs(M.t1[m])**2; one_rad = 1 - one.sum() - (abs(M.r1[m])**2).sum()
            P(f"    one dip: T " + ", ".join(f"{lab[j]} {one[j]:.6f}" for j in range(len(lab))) + f"; rad {one_rad:.6f}; two independent dips would radiate about {1 - (1 - one_rad)**2:.6f}")
        rad3 = np.array([o["M3"][2] for o in rows]); rad2 = np.array([o["M2"][2] for o in rows])
        P(f"  radiated fraction M3: min {rad3.min():.6f} at {gl[rad3.argmin()]:.2f}, max {rad3.max():.6f} at {gl[rad3.argmax()]:.2f}, at the far end {rad3[-1]:.6f}; M2 range {rad2.min():.6f}-{rad2.max():.6f}")
        js[name] = dict(compare=cmp, errors={k: [list(map(float, e)) for e in v] for k, v in errs.items()}, destination=dest,
                        rad_M3=[float(rad3.min()), float(rad3.max())], rad_M2=[float(rad2.min()), float(rad2.max())])
    json.dump(js, open(os.path.join(A.OUT, "sweep.json"), "w"), indent=1)
    open(os.path.join(A.OUT, "sweep_compare.txt"), "w").write("\n".join(L) + "\n")
