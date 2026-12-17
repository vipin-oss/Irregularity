"""Temperature pilot, Step 4 (branch temp-retune-curve, docs/29_temperature_retune_curve.md): retune curve r_best(T)
at all 11 temperatures of the full corrected Tang and Cao table, flat-guide quantities that may track it, and the same
local retune for the paper-1 upper pair at 20, 70 and 120 C.

Same set-up as Steps 1-3 (common_t.py and step3_freq_retune.py are imported and NOT changed): set-B layer from the full
corrected table, substrate and all other quantities fixed (no temperature data), wp4/core.solve with the scan mesh,
parabolic dip H0/h = 0.3, labels counted from the largest wavenumber (b0 = largest k).

Pairs
  low  paper-1 M1 -> M2, set B: incident b1, partner b2, frequency scale Omega0 and lambda0 of set A case x12 (as Step 3).
       Start values at 20, 70, 120 C: out/step3_best.csv ("refined max 1"); these three are not searched again.
  up   paper-1 M3 -> M4, set B: incident b3, partner b4, Omega0 and lambda0 of set A case x34.  Start value at 20 C:
       wp5_closure/out/ds2_x34.csv, row (case x34, set TC20, level C) = paper-1 Table 'opt' row 5
       (r 1.0294, s/lambda0 17.875, partner 0.9538).

Local search (both pairs): r on multiples of 0.002, s/lambda0 on multiples of 0.1; window +-0.01 in r and +-0.5 in
s/lambda0 (11 x 11 points) centred on the start point rounded to these steps; if the best point of the window lies on
its edge the window is re-centred there and scanned again (points already solved are read from disk), at most MAXMOVE
times.  An r is used only if the flat-guide step at r gives the same trapped-mode count as at the pair's reference
point (4 low, 5 up) and keeps the incident/partner identity against the window-centre r (MAC > 0.9 and best match).
Start of a new temperature: the best (r, s) of the nearest finished temperature (tie: the colder one); order below.

Stages (outputs in out/, written as produced; a stage that finds its rows on disk does not redo them):
  search  -> out/step4_refine.csv, out/step4_refine_flat.csv, out/step4_search_log.json
  checks  control at 20/70/120 C (Step 3 best points re-solved), reciprocity |T - T^T| and energy balance by a direct
          global solve (step3_freq_retune.energy_direct, unchanged) at the best point of every temperature (low pair)
          -> out/step4_checks.txt
  flatq   flat-guide quantities at every temperature of the pair -> out/step4_flatq.csv, out/step4_cutoff_log.csv
  report  -> out/step4_best.csv, out/step4_compare.csv, out/step4_report.txt
Run: python3 step4_retune_curve.py [stage ...]   (no argument: all stages; 4 worker processes)"""
import json, sys, time
from multiprocessing import Pool
from common_t import *                   # sets single-thread BLAS before numpy is imported
from scipy.optimize import brentq, minimize_scalar
import step3_freq_retune as S3          # reused unchanged: energy_direct (low pair), Step 3 outputs

NPROC, MAXMOVE = 4, 8
DR, DS, NW = 0.002, 0.1, 5               # steps and half-width (in steps) of the window
F_REF, F_REFFLAT = os.path.join(OUT, "step4_refine.csv"), os.path.join(OUT, "step4_refine_flat.csv")
F_LOG, F_CHK = os.path.join(OUT, "step4_search_log.json"), os.path.join(OUT, "step4_checks.txt")
F_FQ, F_CUT = os.path.join(OUT, "step4_flatq.csv"), os.path.join(OUT, "step4_cutoff_log.csv")
F_BEST, F_CMP, F_REP = (os.path.join(OUT, f) for f in ("step4_best.csv", "step4_compare.csv", "step4_report.txt"))
COLS = "pair,T_C,r,s_over_lambda0,partner,left_in_inc,reflected,outside,n_trapped,recip_defect"

_ds34 = pd.read_csv(os.path.join(HERE, "..", "wp5_closure", "out", "ds2_x34.csv"))
_up = _ds34[(_ds34.set == "TC20") & (_ds34.level == "C")].iloc[0]
_b3 = pd.read_csv(os.path.join(OUT, "step3_best.csv"))
STEP3 = {int(x["T"]): (float(x.r), float(x.s), float(x.partner)) for _, x in _b3[_b3.point == "refined max 1"].iterrows()}
PAIRS = {
    "low": dict(freq="x12", inc=1, out=2, n=4, temps=TEMPS, done=STEP3),
    "up": dict(freq="x34", inc=3, out=4, n=5, temps=[20, 70, 120],
               start=(float(_up.r), float(_up.s_over_lambda0), float(_up.value))),
}
_REF = {}


def ref(pair):
    """(Omega0, kt_ref) of the set-A case of the pair (Omega0 and lambda0 = h/kt_ref do not depend on T)."""
    if pair not in _REF:
        pr = C.Problem(PAIRS[pair]["freq"], C.SCAN)
        _REF[pair] = (pr.Om, pr.kt_ref)
    return _REF[pair]


def flat(pair, T, r):
    Om0, kt = ref(pair)
    pb = problem(T, r * Om0, kt)
    lab = branch(pb); n = len(pb.fp)
    k = {b: float(pb.md.k[i].real) for b, i in lab.items()}
    V = pb.md.W[:, [lab[f"b{q}"] for q in range(n)]] if n else None
    if n: V = V / np.linalg.norm(V, axis=0)
    return dict(n=n, k=k, V=V)


def ident_ok(pair, a, b):
    """incident and partner of b keep their label against a (MAC > 0.9 and best match)."""
    p = PAIRS[pair]
    if a["n"] != b["n"] or a["n"] <= p["out"]:
        return False, np.nan, np.nan
    M = np.abs(a["V"].conj().T @ b["V"]); ok = True
    for q in (p["inc"], p["out"]):
        ok &= int(np.argmax(M[:, q])) == q and M[q, q] > 0.9
    return bool(ok), float(M[p["inc"], p["inc"]]), float(M[p["out"], p["out"]])


def sem_task(args):
    pair, T, r, slist = args
    p = PAIRS[pair]; Om0, kt = ref(pair)
    pb = problem(T, r * Om0, kt)
    lab = branch(pb)
    i, j = pb.fp.index(lab[f"b{p['inc']}"]), pb.fp.index(lab[f"b{p['out']}"])
    rows = []
    for sl in slist:
        o = solve_T(pb, sl)
        rows.append(f"{pair},{T},{r:.4f},{sl:.4f},{o['T'][i, j]:.10f},{o['T'][i, i]:.10f},{o['R'][i].sum():.3e},"
                    f"{o['rad'][i]:.10f},{len(pb.fp)},{o['recip']:.2e}")
    return rows


def read(path, cols=COLS):
    return pd.read_csv(path) if os.path.exists(path) else pd.DataFrame(columns=cols.split(","))


def run_tasks(tasks):
    new = not os.path.exists(F_REF)
    with open(F_REF, "a") as fh, Pool(NPROC) as pool:
        if new: fh.write(COLS + "\n")
        for k_, rows in enumerate(pool.imap_unordered(sem_task, tasks)):
            fh.write("\n".join(rows) + "\n"); fh.flush()
            print(f"    {k_ + 1}/{len(tasks)} columns", flush=True)


def order(pair):
    """temperatures to search, each with the finished temperature it starts from (nearest; tie: colder)."""
    p = PAIRS[pair]; fin = list(p.get("done", {}))
    todo = [T for T in p["temps"] if T not in fin]
    seq = []
    if not fin:                                  # upper pair: 20 C from the stored paper-1 point
        seq.append((todo.pop(0), None)); fin.append(seq[0][0])
    while todo:
        cand = sorted(((min(abs(T - f) for f in fin), T) for T in todo))
        d, T = cand[0]
        src = min((f for f in fin if abs(T - f) == d))
        seq.append((T, src)); fin.append(T); todo.remove(T)
    return seq


def snap(x, step):
    return round(round(x / step) * step, 4)


def stage_search():
    fcache = {}
    if os.path.exists(F_REFFLAT):
        for _, x in pd.read_csv(F_REFFLAT).iterrows():
            fcache[(x.pair, int(x.T_C), round(x.r, 4), round(x.r_centre, 4))] = dict(
                n=int(x.n_trapped), m_inc=x.mac_inc, m_out=x.mac_out, ok=bool(x.ok))
    log = json.load(open(F_LOG)) if os.path.exists(F_LOG) else {}
    flats = {}

    def fl(pair, T, r):
        key = (pair, T, round(r, 4))
        if key not in flats: flats[key] = flat(pair, T, r)
        return flats[key]

    def fok(pair, T, r, rc):
        key = (pair, T, round(r, 4), round(rc, 4))
        if key not in fcache:
            a, b = fl(pair, T, rc), fl(pair, T, r)
            ok, m1, m2 = ident_ok(pair, a, b)
            fcache[key] = dict(n=b["n"], m_inc=m1, m_out=m2, ok=bool(ok and b["n"] == PAIRS[pair]["n"]))
        return fcache[key]["ok"]

    for pair in ("low", "up"):
        p = PAIRS[pair]; best = {T: v for T, v in p.get("done", {}).items()}
        for T, src in order(pair):
            key = f"{pair}_{T}"
            if key in log and log[key][-1]["final"]:
                best[T] = (log[key][-1]["best_r"], log[key][-1]["best_s"], log[key][-1]["best"]); continue
            r0, s0 = (p["start"][:2] if src is None else best[src][:2])
            rc, sc = snap(r0, DR), snap(s0, DS)
            log[key] = []
            for move in range(MAXMOVE + 1):
                rs = [snap(rc + q * DR, DR) for q in range(-NW, NW + 1)]
                ss = [snap(sc + q * DS, DS) for q in range(-NW, NW + 1)]
                rs_ok = [r for r in rs if fok(pair, T, r, rc)]
                have = read(F_REF); h = have[(have.pair == pair) & (have.T_C == T)]
                tasks = []
                for r in rs_ok:
                    g = h[np.isclose(h.r, r)]
                    miss = [s for s in ss if not np.isclose(g.s_over_lambda0, s, atol=1e-6).any()]
                    if miss: tasks.append((pair, T, r, miss))
                print(f"search {pair} {T} C (from {src if src else 'paper-1 point'}) move {move}: centre r {rc:.4f} "
                      f"s {sc:.1f}, {len(rs) - len(rs_ok)} r excluded by flat check, "
                      f"{sum(len(t[3]) for t in tasks)} solves", flush=True)
                if tasks: run_tasks(tasks)
                have = read(F_REF)
                w = have[(have.pair == pair) & (have.T_C == T) & have.r.apply(lambda x: any(np.isclose(x, r) for r in rs_ok))
                         & have.s_over_lambda0.apply(lambda x: any(np.isclose(x, s, atol=1e-6) for s in ss))]
                b = w.loc[w.partner.idxmax()]
                edge_r = np.isclose(b.r, min(rs_ok)) or np.isclose(b.r, max(rs_ok))
                edge_s = np.isclose(b.s_over_lambda0, min(ss)) or np.isclose(b.s_over_lambda0, max(ss))
                excl = len(rs_ok) < len(rs)
                final = not (edge_r or edge_s) or move == MAXMOVE
                log[key].append(dict(move=move, src=src, rc=rc, sc=sc, n_r=len(rs_ok), excluded_r=len(rs) - len(rs_ok),
                                     best_r=float(b.r), best_s=float(b.s_over_lambda0), best=float(b.partner),
                                     edge_r=bool(edge_r), edge_s=bool(edge_s), final=bool(final),
                                     max_moves_reached=bool(move == MAXMOVE and (edge_r or edge_s))))
                json.dump(log, open(F_LOG, "w"), indent=1)
                with open(F_REFFLAT, "w") as fh:
                    fh.write("pair,T_C,r,r_centre,n_trapped,mac_inc,mac_out,ok\n")
                    for (pp, TT, r, c), x in sorted(fcache.items()):
                        fh.write(f"{pp},{TT},{r:.4f},{c:.4f},{x['n']},{x['m_inc']:.6f},{x['m_out']:.6f},{int(x['ok'])}\n")
                if final:
                    break
                rc, sc = float(b.r), float(b.s_over_lambda0)
            best[T] = (float(b.r), float(b.s_over_lambda0), float(b.partner))
            print(f"  -> {pair} {T} C best r {b.r:.4f} s {b.s_over_lambda0:.1f} partner {b.partner:.6f}", flush=True)


def best_table():
    """best point per pair and temperature: Step 3 rows for low 20/70/120, the final search window otherwise."""
    log = json.load(open(F_LOG)); have = read(F_REF); rows = []
    for pair, p in PAIRS.items():
        for T in p["temps"]:
            if pair == "low" and T in STEP3:
                r, s, v = STEP3[T]; src, moves, edge = "Step 3", "-", False
            else:
                e = log[f"{pair}_{T}"][-1]; r, s, v = e["best_r"], e["best_s"], e["best"]
                src = e["src"] if e["src"] is not None else "paper-1 point"; moves = e["move"]
                edge = e["max_moves_reached"]
            rows.append(dict(pair=pair, T_C=T, r=r, s=s, partner=v, src=src, moves=moves, edge=edge))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ checks
def check_task(a):
    pair, T, r, s = a
    o = sem_task((pair, T, r, [s]))[0].split(",")
    e = S3.energy_direct(T, r, s) if pair == "low" else None
    return pair, T, r, s, o, e


def stage_checks():
    bt = best_table()
    L = ["Step 3 best points at 20, 70, 120 C re-solved (wp4/core.solve, scan mesh) against out/step3_best.csv:"]
    for T, (r, s, v) in STEP3.items():
        x = float(sem_task(("low", T, r, [s]))[0].split(",")[4])
        L.append(f"  {T} C r {r:.4f} s/l0 {s:.1f}: {x:.10f} vs {v:.10f}, difference {x - v:+.1e}")
    x = float(sem_task(("low", 20, R_B, [S_B]))[0].split(",")[4])
    L.append(f"  paper-1 point 20 C r {R_B:.6f} s/l0 {S_B:.6f}: {x:.10f} vs {P_B:.10f}, difference {x - P_B:+.1e}")
    r0, s0, v0 = PAIRS["up"]["start"]
    x = float(sem_task(("up", 20, r0, [s0]))[0].split(",")[4])
    L.append(f"  upper pair paper-1 point 20 C r {r0:.6f} s/l0 {s0:.6f}: {x:.10f} vs {v0:.10f} (ds2_x34.csv), "
             f"difference {x - v0:+.1e}")
    L.append("")
    L.append("Best points: reciprocity defect |T - T^T| (core.solve) and, for the lower pair, energy balance of a direct "
             "global solve (fe2d.Dip2D + fe2d.scatter, scan mesh, incident b1; step3_freq_retune.energy_direct)")
    L.append(" pair  T   r       s/l0   partner(SEM)  partner(direct)  diff      recip     outside(SEM)  "
             "outside(direct)  PML absorbed  non-guided end flux  closure in-out-abs")
    tasks = [(x.pair, int(x.T_C), float(x.r), float(x.s)) for _, x in bt.iterrows()]
    with Pool(NPROC) as pool:
        res = sorted(pool.map(check_task, tasks), key=lambda z: (z[0] != "low", z[1]))
    for pair, T, r, s, o, e in res:
        ps, rec, out = float(o[4]), o[9], float(o[7])
        if e:
            L.append(f" {pair:4s} {T:3d} {r:.4f} {s:6.2f}  {ps:.8f}    {e['partner']:.8f}       {e['partner'] - ps:+.1e}  "
                     f"{rec}  {out:.6f}      {e['inferred']:.6f}         {e['pml']:.6f}      {e['nong']:+.6f}            "
                     f"{e['bal']:+.1e}")
        else:
            L.append(f" {pair:4s} {T:3d} {r:.4f} {s:6.2f}  {ps:.8f}    (not run)        -         {rec}  {out:.6f}")
    open(F_CHK, "w").write("\n".join(L) + "\n"); print("\n".join(L))


# ------------------------------------------------------------------ flat-guide quantities
def kq(pair, T, r, what):
    p = PAIRS[pair]; f = flat(pair, T, r)
    if f["n"] <= p["out"]: return np.nan
    k1, k2 = f["k"][f"b{p['inc']}"], f["k"][f"b{p['out']}"]
    return {"k_inc": k1, "k_out": k2, "gap": k1 - k2}[what]


def iso_r(pair, T, what, target, lo, hi):
    """r in [lo, hi] at which the quantity at T equals target (bracketed by a 0.01 scan, then brentq)."""
    rs = np.round(np.arange(lo, hi + 1e-9, 0.01), 4); v = np.array([kq(pair, T, r, what) - target for r in rs])
    for q in range(len(rs) - 1):
        if np.isfinite(v[q]) and np.isfinite(v[q + 1]) and v[q] * v[q + 1] <= 0:
            return brentq(lambda r: kq(pair, T, r, what) - target, rs[q], rs[q + 1], xtol=1e-7)
    return np.nan


def min_gap(pair, T, lo=1.0, hi=1.3):
    """nearest approach of incident and partner (smallest k_inc - k_out) for r in [lo, hi]: 0.01 scan, then bounded
    minimisation in the two neighbouring intervals; 'interior' False if the scan minimum is at an end."""
    rs = np.round(np.arange(lo, hi + 1e-9, 0.01), 4); g = np.array([kq(pair, T, r, "gap") for r in rs])
    q = int(np.nanargmin(g)); interior = 0 < q < len(rs) - 1 and np.isfinite(g[q - 1]) and np.isfinite(g[q + 1])
    if not interior:
        return float(rs[q]), float(g[q]), False
    m = minimize_scalar(lambda r: kq(pair, T, r, "gap"), bounds=(rs[q - 1], rs[q + 1]), method="bounded",
                        options=dict(xatol=1e-6))
    return float(m.x), float(m.fun), True


def cutoff(pair, T, nmode, lo, hi, log):
    """lowest r at which mode b<nmode> is trapped (trapped count on the scan mesh rises from nmode to nmode+1):
    0.02 scan from lo, then bisection to 1e-5.  Uses the solver's trapped-mode test (|Im k| and PML-fraction
    tolerances, substrate truncated at Ls = 3 h), so it is a property of this discretisation."""
    Om0, kt = ref(pair)
    cnt = lambda r: len(problem(T, r * Om0, kt).fp)
    rs = np.round(np.arange(lo, hi + 1e-9, 0.02), 4); prev = None
    for r in rs:
        c = cnt(r)
        if prev is not None and prev[1] <= nmode < c:
            a, b = prev[0], r
            while b - a > 1e-5:
                m = 0.5 * (a + b)
                if cnt(m) > nmode: b = m
                else: a = m
            log.append(f"{pair},{T},b{nmode},{a:.6f},{b:.6f},{prev[1]},{c}")
            return 0.5 * (a + b)
        prev = (r, c)
    log.append(f"{pair},{T},b{nmode},nan,nan,,")
    return np.nan


def flatq_task(a):
    pair, T, r_best, ref_vals = a
    p = PAIRS[pair]; f = flat(pair, T, r_best)
    k1, k2 = f["k"][f"b{p['inc']}"], f["k"][f"b{p['out']}"]
    rx, gx, inter = min_gap(pair, T)
    log = []
    lo_c = {"low": 0.6, "up": 0.6}[pair]
    rc_out = cutoff(pair, T, p["out"], lo_c, 1.5, log)
    rc_next = cutoff(pair, T, p["out"] + 1, lo_c, 1.5, log)
    iso = {w: iso_r(pair, T, w, ref_vals[w], 0.9, 1.4) for w in ("k_inc", "k_out", "gap")}
    return dict(pair=pair, T_C=T, r_best=r_best, n_trapped=f["n"], k_inc_h=k1, k_out_h=k2, gap_h=k1 - k2,
                r_iso_k_inc=iso["k_inc"], r_iso_k_out=iso["k_out"], r_iso_gap=iso["gap"], r_x=rx, gap_min_h=gx,
                r_x_interior=inter, r_cut_out=rc_out, r_cut_next=rc_next), log


def stage_flatq():
    if os.path.exists(F_FQ):
        print("flatq: on disk"); return
    bt = best_table(); tasks = []
    for pair in PAIRS:
        b = bt[bt.pair == pair]; r20 = float(b[b.T_C == 20].r.iloc[0])
        f20 = flat(pair, 20, r20); p = PAIRS[pair]
        k1, k2 = f20["k"][f"b{p['inc']}"], f20["k"][f"b{p['out']}"]
        rv = dict(k_inc=k1, k_out=k2, gap=k1 - k2)
        tasks += [(pair, int(x.T_C), float(x.r), rv) for _, x in b.iterrows()]
    with Pool(NPROC) as pool:
        res = pool.map(flatq_task, tasks)
    pd.DataFrame([x for x, _ in res]).to_csv(F_FQ, index=False, float_format="%.10g")
    with open(F_CUT, "w") as fh:
        fh.write("pair,T_C,mode,r_lo,r_hi,count_below,count_above\n")
        for _, lg in res: fh.write("\n".join(lg) + "\n")


# ------------------------------------------------------------------ report
CAND = [("r_iso_gap", "(a) r with gap k_inc h - k_out h equal to its value at r_best(20 C), 20 C"),
        ("r_iso_k_inc", "(a) r with k_inc h equal to its value at r_best(20 C), 20 C"),
        ("r_iso_k_out", "(a) r with k_out h equal to its value at r_best(20 C), 20 C"),
        ("r_x", "(b) nearest approach of incident and partner (min gap) in r 1.0-1.3"),
        ("r_cut_out", "(c) cut-off of the partner mode (trapped count rises past it)"),
        ("r_cut_next", "(c) cut-off of the next mode (partner index + 1)")]


def stage_report():
    bt = best_table(); fq = pd.read_csv(F_FQ); have = read(F_REF)
    L = ["Temperature pilot, Step 4: retune curve r_best(T) and flat-guide quantities.  Set-B layer from the full "
         "corrected Tang and Cao table; substrate CoFe2O4, layer density and permeability, geometry (H0/h 0.3), "
         "Omega0 and lambda0 fixed (no temperature data).  wp4/core.solve, scan mesh.  Local numerical results for "
         "this data set; not global optima, not experimental.", ""]
    rows = []
    for pair in PAIRS:
        n_new = int(((have.pair == pair)).sum())
        L.append(f"Pair {pair} (incident b{PAIRS[pair]['inc']}, partner b{PAIRS[pair]['out']}); SEM solves in the "
                 f"local search (out/step4_refine.csv): {n_new}")
        L.append("  T(C)  start     moves  r_best   s/l0  partner     left_in_inc  reflected  outside    n  recip")
        for _, x in bt[bt.pair == pair].iterrows():
            h = have[(have.pair == pair) & (have.T_C == x.T_C) & np.isclose(have.r, x.r)
                     & np.isclose(have.s_over_lambda0, x.s, atol=1e-6)]
            if len(h):
                y = h.iloc[0]; left, refl, out, n, rec = y.left_in_inc, y.reflected, y.outside, int(y.n_trapped), y.recip_defect
            else:
                y = S3.read_rows(S3.F_REF)
                y = y[(y.T_C == x.T_C) & np.isclose(y.r, x.r) & np.isclose(y.s_over_lambda0, x.s, atol=1e-6)].iloc[0]
                left, refl, out, n, rec = y.left_in_b1, y.reflected, y.outside, int(y.n_trapped), y.recip_defect
            L.append(f"  {x.T_C:4d}  {str(x.src):9s} {str(x.moves):5s}  {x.r:.4f}  {x.s:4.1f}  {x.partner:.6f}    "
                     f"{left:.6f}     {refl:.2e}   {out:.6f}   {n}  {rec:.1e}" + ("  [max moves, on edge]" if x.edge else ""))
            rows.append(dict(pair=pair, T_C=x.T_C, r_best=x.r, s_over_lambda0=x.s, partner=x.partner, left_in_inc=left,
                             reflected=refl, outside=out, n_trapped=n, recip_defect=rec, start=x.src, moves=x.moves))
        L.append("")
    pd.DataFrame(rows).to_csv(F_BEST, index=False, float_format="%.10g")
    cmp_rows = []
    for pair in PAIRS:
        f = fq[fq.pair == pair].sort_values("T_C"); f20 = f[f.T_C == 20].iloc[0]
        rat = (f.r_best / f20.r_best).values
        L.append(f"Pair {pair}: flat-guide quantities (k h; r = Omega/Omega0 of case {PAIRS[pair]['freq']})")
        L.append("  T(C)  r_best  k_inc h  k_out h  gap h    r_iso_gap  r_iso_kinc r_iso_kout r_x      gap_min  "
                 "r_cut_out  r_cut_next  n")
        for _, x in f.iterrows():
            L.append(f"  {x.T_C:4d}  {x.r_best:.4f}  {x.k_inc_h:.4f}   {x.k_out_h:.4f}   {x.gap_h:.4f}   {x.r_iso_gap:.5f}    "
                     f"{x.r_iso_k_inc:.5f}    {x.r_iso_k_out:.5f}    {x.r_x:.5f}{'' if x.r_x_interior else '*'}  "
                     f"{x.gap_min_h:.4f}   {x.r_cut_out:.5f}    {x.r_cut_next:.5f}     {x.n_trapped}")
        L.append("  (* = minimum at the end of the 1.0-1.3 range, not interior)")
        L.append(f"  ratio comparison: rho_best(T) = r_best(T)/r_best(20) against rho_q(T) = q(T)/q(20) for each candidate q"
                 f" ({len(f)} temperatures; 20 C is 0 by construction for every q)")
        L.append("    candidate     max|diff|   mean|diff|  mean|diff| without 20 C   " + "  ".join(f"{T:>7d}" for T in f.T_C))
        L.append("    rho_best      " + " " * 38 + "  ".join(f"{v:7.4f}" for v in rat))
        for q, desc in CAND:
            rq = (f[q] / f20[q]).values; d = rq - rat
            if np.all(np.isnan(d)):
                L.append(f"    {q:13s} not available"); continue
            L.append(f"    {q:13s} {np.nanmax(abs(d)):.5f}     {np.nanmean(abs(d)):.5f}      {np.nanmean(abs(d[1:])):.5f}"
                     f"                  " + "  ".join(f"{v:7.4f}" for v in rq))
            cmp_rows.append(dict(pair=pair, candidate=q, description=desc, max_abs_diff=np.nanmax(abs(d)),
                                 mean_abs_diff=np.nanmean(abs(d)), mean_abs_diff_excl_20=np.nanmean(abs(d[1:])),
                                 n_temps=int(np.isfinite(d).sum())))
        c = pd.DataFrame([x for x in cmp_rows if x["pair"] == pair]).sort_values("max_abs_diff")
        L.append(f"  closest by max|diff|: {c.iloc[0].candidate} ({c.iloc[0].max_abs_diff:.5f}); by mean|diff|: "
                 f"{c.sort_values('mean_abs_diff').iloc[0].candidate} ({c.mean_abs_diff.min():.5f}). Resolution of "
                 f"rho_best: about {DR / f20.r_best:.4f} (r step {DR}).")
        L.append("")
    pd.DataFrame(cmp_rows).to_csv(F_CMP, index=False, float_format="%.6g")
    lo, up = bt[bt.pair == "low"].set_index("T_C"), bt[bt.pair == "up"].set_index("T_C")
    L.append("r shift 20 -> 70 and 20 -> 120 C in percent of r_best(20):")
    for nm, b in (("low", lo), ("up", up)):
        L.append(f"  {nm}: " + ", ".join(f"{T} C {100 * (b.loc[T].r / b.loc[20].r - 1):+.2f} %" for T in (70, 120)))
    open(F_REP, "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    stages = sys.argv[1:] or ["search", "checks", "flatq", "report"]
    t0 = time.time()
    for st in stages:
        print(f"=== stage {st} ({time.time() - t0:.0f} s)", flush=True)
        globals()["stage_" + st]()
    print(f"total {time.time() - t0:.0f} s")
