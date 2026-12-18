"""Temperature pilot, Step 5 (branch paper2-temperature-draft, paper 2 draft, section "Coupled-mode prediction"):
first-order coupled-mode (perturbation) prediction of the partner power at the best points of Step 4, compared with the
full SEM value already stored in out/step4_best.csv.

Nothing new is written for the model itself: the coupled local-mode model of paper 1 (wp4/reduced.Local, imported
unchanged) gives, from the trapped modes of the uniform structure with the interface at depth d,
    k_n(d)  and  C_nm(d) = J(Phi~_n, H1 Phi_m - dPhi_m/dd) / J(Phi~_n, Phi_n),
and integrates  a_n' = i k_n a_n + d'(x1) sum_m C_nm a_m  over the parabolic dip.  The layer is the set-B layer at
temperature T (common_t.problem, unchanged); substrate, density, geometry fixed (no temperature data).

Points: the 11 lower-pair best points (b1 -> b2) and the 3 upper-pair best points (b3 -> b4) of out/step4_best.csv.
The SEM numbers are read from that file, not solved again.

For each point the script writes, step by step:
  eps = H0/s (H0 = 0.3 h, s = (s/lambda0) lambda0);
  Delta k = k_inc - k_out at d = 0 and d = H0, the mean kbar = (1/2) int_{-1}^{1} Delta k(H0(1 - t^2)) dt and the
  accumulated phase mismatch Delta phi = kbar s;
  |C_out,inc| at d = 0, its largest value over 0 <= d <= H0 and the d where it occurs;
  P_Born = |int d' C_out,inc exp(i phi) dx1|^2 (first order in the coupling; it is not bounded by 1);
  Local's own mode names (WP3 labels) are replaced by the branch labels b0, b1, ... (b0 = largest k) of common_t.branch,
  because the WP3 labels are not unique at some temperatures; the order of the modes is that of Local (pb.fp).
  P_2 = two-mode coupled-mode partner power (pair only), P_all = with all trapped modes of the point,
  and for the upper pair P_3 with b2 added (as paper 1, chk19_ablation);
  the differences to the SEM value.
Control: the same code at the paper-1 set-A point x12, r = 1, s/lambda0 = 10 (paper/data/mech_detuned.json, "pair").

Outputs (new files): out/step5_coupled_mode.csv, out/step5_curves.csv, out/step5_report.txt.
Run: python3 step5_coupled_mode.py   (4 worker processes)."""
import json, time
from multiprocessing import Pool
from common_t import *                   # single-thread BLAS before numpy; set-B layer at T; core as C
sys.path.insert(0, os.path.join(HERE, "..", "wp4"))
from reduced import Local                # paper-1 coupled local-mode model, unchanged

NPROC = 4
F_CSV, F_CUR, F_REP = (os.path.join(OUT, f) for f in ("step5_coupled_mode.csv", "step5_curves.csv", "step5_report.txt"))
BEST = pd.read_csv(os.path.join(OUT, "step4_best.csv"))
PAIRS = dict(low=dict(freq="x12", inc=1, out=2), up=dict(freq="x34", inc=3, out=4))
MECH = os.path.join(HERE, "..", "..", "..", "paper", "data", "mech_detuned.json")


def born(L, i, j, sl, N=20000):
    """first-order amplitude int d' C_ji exp(i int (k_i - k_j)) dx1 over the dip (midpoint rule)."""
    s = sl / L.pb.kt_ref; h = s / N
    x = (np.arange(N) + 0.5) * h - s / 2
    d = H0 * (1 - 4 * x**2 / s**2); dp = -8 * H0 * x / s**2
    dk = L.kf(d)[:, i] - L.kf(d)[:, j]
    phi = np.cumsum(dk) * h - 0.5 * dk * h
    return np.sum(dp * L.Cf(d)[:, j, i] * np.exp(1j * phi)) * h


def point(args):
    pair, T, r, sl, sem = args
    t0 = time.time(); p = PAIRS[pair]
    ref = C.Problem(p["freq"], C.SCAN)
    pb = problem(T, r * ref.Om, ref.kt_ref)
    lab = branch(pb)
    inv = {m: b for b, m in lab.items()}
    L = Local(pb, H0)
    # Local names its modes with the WP3 label pb.lab, which is not unique at every T here; Local keeps the order of
    # pb.fp, so its modes are renamed (attribute of this instance only) with the branch labels b0 = largest k.
    names_match = list(L.modes) == [inv[m] for m in pb.fp]
    L.modes = [inv[m] for m in pb.fp]
    name = {b: b for b in lab}
    inc, out = f"b{p['inc']}", f"b{p['out']}"
    i, j = L.modes.index(inc), L.modes.index(out)
    s = sl / pb.kt_ref
    tg, wg = np.polynomial.legendre.leggauss(200)
    dk = lambda d: L.kf(d)[..., i] - L.kf(d)[..., j]
    kbar = 0.5 * np.sum(wg * dk(H0 * (1 - tg**2)))
    dgrid = np.linspace(0, H0, 301); Cabs = np.abs(L.Cf(dgrid)[:, j, i])
    res = dict(pair=pair, T_C=T, r=r, s_over_lambda0=sl, s_h=s, eps=H0 / s, n_trapped=len(pb.fp),
               names_match=names_match, minmac=L.minmac,
               dk0_h=float(dk(0.0)), dkH0_h=float(dk(H0)), kbar_h=float(kbar), dphi=float(kbar * s),
               C0_h=float(Cabs[0]), Cmax_h=float(Cabs.max()), d_Cmax_h=float(dgrid[Cabs.argmax()]),
               P_born=float(abs(born(L, i, j, sl))**2))
    two = L.solve(sl, keep=[inc, out]); res["P_2"] = float(two["T"][0, 1])
    al = L.solve(sl); res["P_all"] = float(al["T"][i, j]); res["n_all"] = len(L.modes)
    res["P_3"] = np.nan
    if pair == "up" and "b2" in name:
        keep = [name["b2"], inc, out]; th = L.solve(sl, keep=keep); res["P_3"] = float(th["T"][1, 2])
    res["P_sem"] = sem
    for k in ("P_born", "P_2", "P_3", "P_all"):
        res["d" + k[1:]] = res[k] - sem
    res["seconds"] = round(time.time() - t0, 1)
    d61 = np.linspace(0, H0, 61)
    curves = [(pair, T, float(d), float(dk(d)), float(np.abs(L.Cf(d)[j, i]))) for d in d61]
    return res, curves


def control(_=None):
    """paper-1 set A, x12, r = 1, s/lambda0 = 10: two-mode value against paper/data/mech_detuned.json."""
    K.QM[0] = K.QREF[0]
    pb = C.Problem("x12", C.SCAN); L = Local(pb, H0)
    t = L.solve(10.0, keep=["b1", "b2"])["T"][0, 1]
    stored = json.load(open(MECH))["x12_r1.0"]["widths"]["10.0"]["pair"]["T"]
    return float(t), float(stored)


def main():
    tasks = [(x.pair, int(x.T_C), float(x.r_best), float(x.s_over_lambda0), float(x.partner)) for _, x in BEST.iterrows()]
    t0 = time.time()
    with Pool(NPROC) as pool:
        ctl = pool.apply_async(control)
        out = pool.map(point, tasks)
        ctl = ctl.get()
    rows = [o[0] for o in out]; cur = [c for o in out for c in o[1]]
    df = pd.DataFrame(rows); df.to_csv(F_CSV, index=False, float_format="%.10g")
    pd.DataFrame(cur, columns=["pair", "T_C", "d_h", "dk_h", "absC_h"]).to_csv(F_CUR, index=False, float_format="%.10g")
    L = [f"Step 5: coupled-mode (perturbation) prediction against the SEM partner power, {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}",
         f"Layer set B at T (full corrected Tang and Cao table); substrate, density, geometry fixed; H0/h = {H0}; scan mesh.",
         f"Control (set A, x12, r = 1, s/lambda0 = 10, two modes): {ctl[0]:.10f} here, {ctl[1]:.10f} stored "
         f"(paper/data/mech_detuned.json), difference {ctl[0] - ctl[1]:+.2e}.",
         f"Run time {time.time() - t0:.0f} s.", "",
         "pair T   r      s/l0  eps      dk0 h   dkH0 h  kbar h  dphi    |C0|h  |C|max h (d/h)  P_Born  P_2     P_3     P_all   P_SEM   P_2-SEM  P_all-SEM"]
    for x in rows:
        L.append(f"{x['pair']:<4} {x['T_C']:<3} {x['r']:.3f} {x['s_over_lambda0']:5.1f} {x['eps']:.5f} {x['dk0_h']:.4f}  "
                 f"{x['dkH0_h']:.4f}  {x['kbar_h']:.4f}  {x['dphi']:7.4f} {x['C0_h']:.4f} {x['Cmax_h']:.4f} ({x['d_Cmax_h']:.3f})  "
                 f"{x['P_born']:.4f}  {x['P_2']:.4f}  {x['P_3']:.4f}  {x['P_all']:.4f}  {x['P_sem']:.4f}  {x['d_2']:+.4f}  {x['d_all']:+.4f}")
    for pr in ("low", "up"):
        s = df[df.pair == pr]
        L.append(f"{pr}: P_2 - SEM from {s.d_2.min():+.4f} to {s.d_2.max():+.4f}; P_all - SEM from {s.d_all.min():+.4f} to "
                 f"{s.d_all.max():+.4f}; P_Born from {s.P_born.min():.3f} to {s.P_born.max():.3f}; min MAC {s.minmac.min():.5f}; "
                 f"labels of Local equal branch labels: {bool(s.names_match.all())}")
    open(F_REP, "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
