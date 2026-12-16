"""Paper 2 follow-up, task A (open point a of docs/22): where does the power outside b0, b1, b2 go?
Tests the hypotheses H1-H4 written and committed first in out/followup/prediction_A.txt (commit efe581f).

  part "power"   : direct accounting (followup_power.Case.balance) at maxima and minima of P_out(g) for low, low_half
                   (and up), plus one dip alone; non-guided flux carried downstream of dip 2.
  part "spectrum": periods of P_out(g) (full trace, 5-50 lambda0 for the lower pair, 5-100 for up): free single-period
                   scan and a joint least-squares fit with the candidate periods; forward models over the trapped
                   modes (M2f) and over the trapped modes plus the slow mode (M2f+s), against the full trace.
  part "Ls"      : substrate depth Ls = 3, 6, 9, 12 h (PML 2 Ls / 3, same element size): mode list, P_out(g) for
                   low and low_half over 5-50 lambda0 (step 0.1), its period, and the balance at three gaps.
  part "slow"    : the slow mode: wavenumber, field profile across layer and substrate, substrate decay, share in the
                   PML, for every Ls, and the half-space branch of wp2 (pzt4c_map_g45.csv) at the same frequency.
P_out = 1 - T - R over b0, b1, b2 (lower pair) or b0..b4 (upper pair), whatever the code counts as trapped.
Run: python3 followup_A.py [power] [spectrum] [Ls] [slow]  -> out/followup/A_*.txt, .json, .csv, .png"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, csv, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import followup_power as FP
OUT = FP.OUTF; ARR = os.path.join(HERE, "out", "array")
KEEP = {"low": ["b0", "b1", "b2"], "low_half": ["b0", "b1", "b2"], "up": ["b0", "b1", "b2", "b3", "b4"]}
SLOW = {"low": 4.3210, "low_half": 4.3210, "up": 6.0200}     # reference Re k h of the slowest non-trapped mode (Ls 3)

def log(name):
    L = []
    def P(s=""):
        L.append(s); print(s, flush=True)
        open(os.path.join(OUT, name), "w").write("\n".join(L) + "\n")
    return P

def read_sweep(name):
    rows = [l for l in open(os.path.join(ARR, f"sweep_{name}.csv")) if not l.startswith("#")]
    hdr = rows[0].strip().split(","); X = np.array([[float(v) for v in r.split(",")] for r in rows[1:]])
    return X[:, 0], X[:, hdr.index("rad_M3")]

def extrema(g, y, lo, hi, kind):
    i = [j for j in range(1, len(g) - 1) if lo <= g[j] <= hi and
         ((y[j] > y[j - 1] and y[j] >= y[j + 1]) if kind == "max" else (y[j] < y[j - 1] and y[j] <= y[j + 1]))]
    return [float(g[j]) for j in i]

def pout(c, g, keep):
    a = c.amplitudes(g); Tk, Rk = c.trapped_powers(a, keep); return 1 - Tk.sum() - Rk.sum()

def single_dip(c):
    """one dip alone: same accounting (dip absorption + end-plane non-guided flux)."""
    N = c.N; S = c.Sd; e = np.zeros(N, complex); e[c.jinc] = 1
    r = S[:N, :N] @ e; t = S[N:, :N] @ e
    phiL, WL = c.flux(e, r); phiR, WR = c.flux(t, np.zeros(N))
    T = np.abs(t[c.ftr])**2 * c.Pf[c.ftr] / c.Pinc; R = np.abs(r[c.btr])**2 * np.abs(c.Pb[c.btr]) / c.Pinc
    pabs = c.dip_absorption(WL[:, None], WR[:, None])[0] / c.Pinc
    d = 1 - T.sum() - R.sum(); nR = phiR / c.Pinc - T.sum(); nL = 1 - phiL / c.Pinc - R.sum()
    return dict(deficit=d, pml=pabs, nong_R=nR, nong_L=nL, closure=pabs + nR + nL - d, t=t)

# ====================================================================================== part 1: power accounting
def part_power():
    P = log("A_power.txt"); js = {}
    P("Task A step 2: direct power accounting for N = 2 (full-trace modal cascade, scan mesh Ls 3 h, Lp 2 h).")
    P("All values are fractions of the incident power.  deficit = 1 - sum T - sum R (trapped modes of the code);")
    P("PML = power absorbed in the PML elements of dip 1 + gap + dip 2 (element matrices, independent of the fluxes);")
    P("end L / end R = non-guided flux through the left / right end plane; closure = PML + end L + end R - deficit.")
    P("down(x) = non-guided flux at distance x behind the right end plane (flat guide of the model continued);")
    P("slow(x) = own flux of the slow mode alone at that distance.  Gaps chosen at maxima and minima of P_out(g) of the")
    P("docs/22 sweep (out/array/sweep_<case>.csv, grid 0.02 lambda0); 'one dip' = the same accounting for one dip.\n")
    for name, lo, hi in (("low", 5, 50), ("low_half", 5, 50), ("up", 5, 40)):
        t0 = time.time(); c = FP.Case(name); lam = c.lam0
        g, y = read_sweep(name)
        mx, mn = extrema(g, y, lo, hi, "max"), extrema(g, y, lo, hi, "min")
        pick = [("max", x) for x in mx[:2]] + [("min", x) for x in mn[:2]]
        pick.sort(key=lambda z: z[1])
        res = c.balance([x * lam for _, x in pick], KEEP[name], SLOW[name])
        one = single_dip(c)
        js_ = []
        P(f"{name}: Omega {c.Om:.6f}, s/lambda0 {c.sl}, trapped {c.lab}, incident {c.lab[c.inc]}, slow mode k h = "
          f"{c.kf[res[0]['slow']]:.5f}; mirror check of the unmirrored dip chain {c.mirror_diff:.1e}; {time.time() - t0:.0f} s")
        P(f"  one dip : deficit {one['deficit']:.6f} = PML {one['pml']:.6f} + end L {one['nong_L']:.2e} + end R "
          f"{one['nong_R']:.6f}; closure {one['closure']:+.1e}; PML share {one['pml'] / one['deficit']:.1%}")
        P(f"  {'kind':4s} {'g/l0':>8s} {'P_out':>9s} {'deficit':>9s} {'PML dip1':>9s} {'PML gap':>9s} {'PML dip2':>9s} "
          f"{'end L':>8s} {'end R':>9s} {'closure':>8s} {'PML %':>6s} {'endR %':>6s}")
        for (kind, x), q in zip(pick, res):
            P(f"  {kind:4s} {x:8.2f} {q['out_keep']:9.6f} {q['deficit']:9.6f} {q['dip1_abs']:9.6f} {q['gap_abs']:9.6f} "
              f"{q['dip2_abs']:9.6f} {q['nong_L']:8.1e} {q['nong_R']:9.6f} {q['closure']:+8.1e} "
              f"{q['pml'] / q['deficit']:6.1%} {q['nong_R'] / q['deficit']:6.1%}")
        xs = [0, 2, 5, 20, 100, 300]
        P("  non-guided flux downstream of dip 2, down(x) / slow(x), x in lambda0: " + "  ".join(f"{x:g}" for x in xs))
        for (kind, x), q in zip(pick, res):
            d = c.downstream(q["a"], [z * lam for z in xs])
            js_s = q["slow"]; sl = [float(np.abs(q["a"]["t"][js_s] * np.exp(1j * c.kf[js_s] * z * lam))**2 * c.Pf[js_s] / c.Pinc) for z in xs]
            P(f"  {kind:4s} {x:8.2f}: " + "  ".join(f"{a_:.5f}/{b_:.5f}" for a_, b_ in zip(d, sl)))
            js_.append(dict(kind=kind, g_lambda0=x, P_out=q["out_keep"], deficit=q["deficit"], pml_dip1=q["dip1_abs"],
                            pml_gap=q["gap_abs"], pml_dip2=q["dip2_abs"], end_L=q["nong_L"], end_R=q["nong_R"],
                            closure=q["closure"], closure_parts=[q["c_dip1"], q["c_gap"], q["c_dip2"]],
                            downstream_x_lambda0=xs, downstream=list(map(float, d)), slow_own=sl))
        d1 = c.downstream(dict(t=one["t"]), [z * lam for z in xs])
        P("  one dip  : " + "  ".join(f"{a_:.5f}" for a_ in d1))
        P(f"  slow mode own decay of power over 100 lambda0: {np.exp(-2 * c.kf[res[0]['slow']].imag * 100 * lam):.4f}\n")
        js[name] = dict(one_dip=dict((k, float(v)) for k, v in one.items() if k != "t"), downstream_one=list(map(float, d1)),
                        gaps=js_, slow_k=[float(c.kf[res[0]['slow']].real), float(c.kf[res[0]['slow']].imag)])
    json.dump(js, open(os.path.join(OUT, "A_power.json"), "w"), indent=1)

# ====================================================================================== part 2: periods
CAND = {"low": {"b2-s": None, "b1-s": None, "b0-s": None, "b1-b2": None},
        "low_half": {"b2-s": None, "b1-s": None, "b0-s": None, "b1-b2": None},
        "up": {"b4-s": None, "b3-s": None, "b4-b2": None, "b3-b2": None, "b4-b3": None}}

def periods_of(c, name):
    lab = c.lab; k = {b: c.kf[c.ftr[lab.index(b)]].real for b in lab}
    k["s"] = c.kf[int(np.argmin(np.abs(c.kf - SLOW[name])))].real
    out = {}
    for key in CAND[name]:
        a, b = key.split("-"); out[key] = 2 * np.pi / abs(k[a] - k[b]) / c.lam0
    return out

def spectrum(g, y, periods_fixed):
    y = y - y.mean(); grid = np.linspace(1.5, 40, 3000); amp = []
    for T in grid:
        Am = np.c_[np.cos(2 * np.pi * g / T), np.sin(2 * np.pi * g / T), np.ones_like(g)]
        cf = np.linalg.lstsq(Am, y, rcond=None)[0]; amp.append(np.hypot(cf[0], cf[1]))
    amp = np.array(amp); pk = [i for i in range(1, len(amp) - 1) if amp[i] > amp[i - 1] and amp[i] >= amp[i + 1]]
    pk = sorted(pk, key=lambda i: -amp[i])[:5]
    cols = [np.ones_like(g)]
    for T in periods_fixed: cols += [np.cos(2 * np.pi * g / T), np.sin(2 * np.pi * g / T)]
    Am = np.array(cols).T; cf, *_ = np.linalg.lstsq(Am, y, rcond=None)
    fit_amp = [float(np.hypot(cf[1 + 2 * i], cf[2 + 2 * i])) for i in range(len(periods_fixed))]
    resid = float(np.sqrt(np.mean((y - Am @ cf)**2)))
    return [(float(grid[i]), float(amp[i])) for i in pk], fit_amp, resid, float(np.sqrt(np.mean(y**2)))

def part_spectrum():
    P = log("A_spectrum.txt"); js = {}
    P("Task A, H1: periods of P_out(g) (full trace M3) and forward models.  g in lambda0.")
    P("free scan: single sinusoid + constant fitted for each trial period (1.5-40 lambda0), the five largest local peaks")
    P("(period, amplitude).  joint fit: constant + one sinusoid for each candidate period, amplitudes and rms residual.")
    P("M2f = forward D P D over the trapped modes; M2f+s = the same over the trapped modes plus the slow mode s.\n")
    for name, lo, hi in (("low", 5, 50), ("low_half", 5, 50), ("up", 5, 100)):
        c = FP.Case(name, accounting=False); lam = c.lam0; keep = KEEP[name]
        gl = np.round(np.arange(lo, hi + 1e-9, 0.05), 4)
        y3 = np.array([pout(c, x * lam, keep) for x in gl])
        gs, ys = read_sweep(name); i0 = [int(np.argmin(abs(gs - x))) for x in gl[::100]]
        rep = max(abs(ys[i] - y3[j * 100]) for j, i in enumerate(i0))
        per = periods_of(c, name); keys = list(per)
        pk, fa, res, rms = spectrum(gl, y3, [per[k] for k in keys])
        P(f"{name}: candidate periods " + ", ".join(f"{k} {per[k]:.3f}" for k in keys) +
          f"; reproduction of the docs/22 sweep (every 5 lambda0): max diff {rep:.1e}")
        P(f"  P_out range {y3.min():.6f}-{y3.max():.6f}, rms about the mean {rms:.6f}")
        P("  free scan peaks: " + "; ".join(f"{T:.3f} ({a:.5f})" for T, a in pk))
        P("  joint fit amplitudes: " + ", ".join(f"{k} {a:.5f}" for k, a in zip(keys, fa)) + f"; rms residual {res:.6f}")
        # forward models
        N = c.N; RL = c.Sd[N:, :N]; js_s = int(np.argmin(np.abs(c.kf - SLOW[name])))
        kidx = [c.ftr[c.lab.index(b)] for b in keep]
        mods = {}
        for key, idx in (("M2f", list(c.ftr)), ("M2f+s", list(c.ftr) + [js_s])):
            Ts = RL[np.ix_(idx, idx)]; e = np.zeros(len(idx), complex); e[idx.index(c.jinc)] = 1
            pos = [idx.index(j) for j in kidx]; vals = []
            for x in gl:
                t = Ts @ (np.exp(1j * c.kf[idx] * x * lam) * (Ts @ e))
                vals.append(1 - float((np.abs(t[pos])**2 * c.Pf[kidx]).sum() / c.Pinc))
            mods[key] = np.array(vals)
        pp3 = y3.max() - y3.min()
        for key, v in mods.items():
            P(f"  {key:6s}: peak-to-peak {v.max() - v.min():.6f} against M3 {pp3:.6f} (ratio {(v.max() - v.min()) / pp3:.3f}); "
              f"max |P_out - M3| {np.abs(v - y3).max():.6f}; rms {np.sqrt(np.mean((v - y3)**2)):.6f}")
        P()
        js[name] = dict(periods=per, peaks=pk, joint_fit=dict(zip(keys, fa)), resid=res, rms=rms,
                        pp_M3=float(pp3), pp_M2f=float(np.ptp(mods["M2f"])), pp_M2fs=float(np.ptp(mods["M2f+s"])),
                        maxerr_M2f=float(np.abs(mods["M2f"] - y3).max()), maxerr_M2fs=float(np.abs(mods["M2f+s"] - y3).max()))
        with open(os.path.join(OUT, f"A_spectrum_{name}.csv"), "w") as fh:
            fh.write("g_over_lambda0,P_out_M3,P_out_M2f,P_out_M2f_s\n")
            for i, x in enumerate(gl): fh.write(f"{x:.4f},{y3[i]:.9e},{mods['M2f'][i]:.9e},{mods['M2f+s'][i]:.9e}\n")
    json.dump(js, open(os.path.join(OUT, "A_spectrum.json"), "w"), indent=1)

# ====================================================================================== part 3: substrate depth
LS = (3, 6, 9, 12)

def part_Ls():
    P = log("A_Ls.txt"); js = {}
    P("Task A step 3: substrate depth Ls (PML 2 Ls / 3, scan element size).  Sensitivity study, not a convergence proof.")
    P("P_out = power outside b0, b1, b2 (forward and reflected), full trace.  g in lambda0.\n")
    curves = {}
    for name in ("low_half", "low"):
        for Ls in LS:
            t0 = time.time(); cfg = FP.cfg_Ls(Ls); c = FP.Case(name, cfg=cfg); lam = c.lam0
            js_s = int(np.argmin(np.abs(c.kf - 4.3215)))
            nt = sorted([j for j in range(c.N) if j not in c.ftr], key=lambda j: c.kf[j].imag)[:3]
            P(f"{name}, Ls {Ls} h (nS {cfg['nS']}, Lp {cfg['Lp']:.1f} h, nP {cfg['nP']}): {c.N} modes; trapped "
              + ", ".join(f"{b} {c.kf[c.ftr[i]].real:.5f}{c.kf[c.ftr[i]].imag:+.1e}i" for i, b in enumerate(c.lab)))
            P(f"  slow mode {c.kf[js_s].real:.5f}{c.kf[js_s].imag:+.2e}i (trapped by the code criterion: {js_s in c.ftr}); "
              "slowest non-trapped: " + ", ".join(f"{c.kf[j].real:.4f}{c.kf[j].imag:+.4f}i" for j in nt))
            gl = np.round(np.arange(5, 50 + 1e-9, 0.1), 4)
            y = np.array([pout(c, x * lam, KEEP[name]) for x in gl]); curves[(name, Ls)] = y
            per = periods_of_ls(c, js_s)
            pk, fa, res, rms = spectrum(gl, y, [per["b2-s"], per["b1-s"], per["b1-b2"]])
            P(f"  P_out 5-50 lambda0: {y.min():.6f}-{y.max():.6f}; periods b2-s {per['b2-s']:.3f}, b1-s {per['b1-s']:.3f}; "
              f"free-scan peaks " + "; ".join(f"{T:.3f} ({a:.5f})" for T, a in pk[:3]) +
              f"; joint fit b2-s {fa[0]:.5f}, b1-s {fa[1]:.5f}, b1-b2 {fa[2]:.5f}")
            if Ls != LS[0]:
                d = np.abs(y - curves[(name, LS[0])]).max(); P(f"  max |P_out(Ls) - P_out(Ls 3)| over 5-50 lambda0: {d:.2e}")
            if name == "low_half":
                gg = [6.3766, 14.3274, 30.0]
                res_ = c.balance([x * lam for x in gg], KEEP[name], c.kf[js_s])
                for x, q in zip(gg, res_):
                    P(f"  g {x:7.3f}: P_out {q['out_keep']:.6f}; deficit (code trapped set) {q['deficit']:.6f}; PML "
                      f"{q['pml']:.6f} (dip1 {q['dip1_abs']:.6f}, gap {q['gap_abs']:.6f}, dip2 {q['dip2_abs']:.6f}); end R "
                      f"{q['nong_R']:.6f}; closure {q['closure']:+.1e}; T(slow) {q['T'][list(c.ftr).index(js_s)] if js_s in c.ftr else float('nan'):.6f}")
                js[f"{name}_Ls{Ls}_balance"] = [dict(g=x, P_out=q["out_keep"], deficit=q["deficit"], pml=q["pml"], end_R=q["nong_R"],
                                                     end_L=q["nong_L"], closure=q["closure"]) for x, q in zip(gg, res_)]
            js[f"{name}_Ls{Ls}"] = dict(slow=[float(c.kf[js_s].real), float(c.kf[js_s].imag)], slow_trapped=bool(js_s in c.ftr),
                                       trapped={b: [float(c.kf[c.ftr[i]].real), float(c.kf[c.ftr[i]].imag)] for i, b in enumerate(c.lab)},
                                       peaks=pk, periods=per, joint=fa, P_out_range=[float(y.min()), float(y.max())],
                                       seconds=round(time.time() - t0))
            P(f"  ({time.time() - t0:.0f} s)")
        P()
    with open(os.path.join(OUT, "A_Ls.csv"), "w") as fh:
        keys = list(curves); fh.write("g_over_lambda0," + ",".join(f"P_out_{n}_Ls{L}" for n, L in keys) + "\n")
        gl = np.round(np.arange(5, 50 + 1e-9, 0.1), 4)
        for i, x in enumerate(gl): fh.write(f"{x:.4f}," + ",".join(f"{curves[k][i]:.9e}" for k in keys) + "\n")
    json.dump(js, open(os.path.join(OUT, "A_Ls.json"), "w"), indent=1)

def periods_of_ls(c, js_s):
    k = {b: c.kf[c.ftr[c.lab.index(b)]].real for b in ("b0", "b1", "b2")}; ks = c.kf[js_s].real
    return {"b2-s": 2 * np.pi / abs(k["b2"] - ks) / c.lam0, "b1-s": 2 * np.pi / abs(k["b1"] - ks) / c.lam0,
            "b1-b2": 2 * np.pi / abs(k["b1"] - k["b2"]) / c.lam0}

# ====================================================================================== part 4: the slow mode
def part_slow():
    P = log("A_slow.txt"); js = {}
    rows = list(csv.DictReader(open(os.path.join(HERE, "..", "wp2", "out", "pzt4c_map_g45.csv"))))
    br = {}
    for r in rows: br.setdefault(int(r["branch"]), []).append((float(r["k_tilde"]), float(r["c_over_cL"]), float(r["c_lim"]),
                                                               float(r["layer_energy_fraction"])))
    P("Task A step 4: the slow mode of the lower pair (Omega 4.956508).  Lengths in h; x2 = 0 is the flat interface,")
    P("x2 = -1 the free surface, substrate 0 < x2 < Ls, PML Ls < x2 < Ls + Lp.  Profiles: |u| = (|u1|^2 + |u2|^2 + |u3|^2)^1/2")
    P("of the unit-norm SAFE eigenvector (u3 = antiplane SH component).\n")
    c3 = None; prof = {}
    for Ls in LS:
        cfg = FP.cfg_Ls(Ls); c = FP.Case("low", cfg=cfg, accounting=False); md = c.pb.md; mesh = c.pb.mesh
        js_s = int(np.argmin(np.abs(c.kf - 4.3215))); j = c.pb.fi[js_s]
        W = md.W[:, j].reshape(-1, 5); x = mesh.x[:-1]; u = np.sqrt((np.abs(W[:, :3])**2).sum(1)); u3 = np.abs(W[:, 2])
        u = u / u[np.argmin(abs(x - 0.0))]
        lay = (x <= 0); sub = (x > 0) & (x <= mesh.Ls); pml = x > mesh.Ls
        e = np.abs(W[:, :3])**2; tot = e.sum()
        # weight by quadrature-free node sum (indicative only): fraction of |u|^2 at layer / substrate / PML nodes
        fl, fs, fp = e[lay].sum() / tot, e[sub].sum() / tot, e[pml].sum() / tot
        # decay in the substrate: fit log|u| on 0.5 < x2 < min(Ls, 6) - 0.5
        sel = (x > 0.5) & (x < min(mesh.Ls, 9.0) - 0.3)
        kap = -np.polyfit(x[sel], np.log(u[sel]), 1)[0] if sel.sum() > 3 else np.nan
        P(f"Ls {Ls}: k h = {c.kf[js_s].real:.6f} {c.kf[js_s].imag:+.3e}i, c/cL = {c.Om / c.kf[js_s].real:.6f}, "
          f"trapped by the code criterion {js_s in c.ftr}; node share of |u|^2: layer {fl:.3f}, substrate {fs:.3f}, PML {fp:.4f}; "
          f"substrate decay rate of |u| (fit) {kap:.4f} /h (decay length {1 / kap:.2f} h); "
          f"|u|(Ls)/|u|(0) = {u[np.argmin(abs(x - mesh.Ls))]:.3e}")
        prof[Ls] = (x, u, u3 / u3[np.argmin(abs(x))] if u3[np.argmin(abs(x))] > 0 else u3)
        js[f"Ls{Ls}"] = dict(k=[float(c.kf[js_s].real), float(c.kf[js_s].imag)], trapped=bool(js_s in c.ftr),
                             share=[float(fl), float(fs), float(fp)], kappa=float(kap))
        if c3 is None: c3 = c
    # comparison with the half-space branches of WP2 at the same frequency
    Om = c3.Om; P("\nHalf-space dispersion (wp2/out/pzt4c_map_g45.csv, exact secular function of the layered half-space):")
    for b in sorted(br):
        a = np.array(sorted(br[b]))
        kt = a[:, 0]; om = 2 * np.pi * kt * a[:, 1]
        if om.min() <= Om <= om.max():
            i = np.searchsorted(om, Om) if np.all(np.diff(om) > 0) else None
            ktx = np.interp(Om, om, kt) if np.all(np.diff(om) > 0) else np.nan
            P(f"  branch {b}: at Omega {Om:.6f} k h = {2 * np.pi * ktx:.5f} (c/cL {Om / (2 * np.pi * ktx):.6f}); branch starts at "
              f"k~ {a[0, 0]:.3f}, c/cL {a[0, 1]:.6f}; limiting speed c_lim/cL {a[0, 2]:.6f}; layer energy fraction at the "
              f"nearest map point {a[np.argmin(abs(kt - ktx)), 3]:.3f}")
            js[f"branch{b}"] = dict(kh=float(2 * np.pi * ktx), c=float(Om / (2 * np.pi * ktx)))
        else:
            P(f"  branch {b}: no point at this frequency (Omega range of the map {om.min():.4f}-{om.max():.4f})")
    clim = br[0][0][2]; klim = Om / clim
    P(f"  limiting wavenumber of the substrate k_lim h = Omega / (c_lim/cL) = {klim:.5f}; slow mode k - k_lim = "
      f"{c3.kf[int(np.argmin(np.abs(c3.kf - 4.3215)))].real - klim:.5f} /h")
    json.dump(js, open(os.path.join(OUT, "A_slow.json"), "w"), indent=1)
    with open(os.path.join(OUT, "A_slow_profiles.csv"), "w") as fh:
        fh.write("# |u| of the slow mode normalised at the interface x2 = 0, per Ls (columns x2_Ls, u_Ls, u3_Ls)\n")
        n = max(len(v[0]) for v in prof.values())
        fh.write(",".join(f"x2_Ls{L},u_Ls{L},u3_Ls{L}" for L in prof) + "\n")
        for i in range(n):
            fh.write(",".join((f"{prof[L][0][i]:.6f},{prof[L][1][i]:.6e},{prof[L][2][i]:.6e}" if i < len(prof[L][0]) else ",,") for L in prof) + "\n")
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        for L in prof:
            ax[0].plot(prof[L][0], prof[L][1], label=f"Ls = {L} h"); ax[1].semilogy(prof[L][0], prof[L][1], label=f"Ls = {L} h")
        for a_ in ax:
            a_.axvline(0, color="k", lw=0.5); a_.set_xlabel("x2 / h (layer -1..0, substrate > 0)"); a_.legend(fontsize=8)
        ax[0].set_ylabel("|u| / |u(x2 = 0)|"); ax[0].set_title("slow mode, lower pair, Omega 4.9565")
        ax[1].set_title("same, log scale (PML begins at x2 = Ls)")
        fig.tight_layout(); fig.savefig(os.path.join(OUT, "A_slow_profiles.png"), dpi=130)
    except Exception as ex:
        P(f"figure not made: {ex}")

if __name__ == "__main__":
    parts = sys.argv[1:] or ["power", "spectrum", "Ls", "slow"]
    for p in parts: {"power": part_power, "spectrum": part_spectrum, "Ls": part_Ls, "slow": part_slow}[p]()
