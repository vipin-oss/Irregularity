"""Temperature pilot, Step 3 (branch temp-freq-retune, docs/28_temperature_freq_retune.md): frequency re-tuning test.

Question: at 70 and 120 C, can a change of frequency alone, with the dip width re-tuned, bring the b1 -> b2 partner
power of the one-dip SEM back towards its 20 C value?  Same set-up as Steps 1-2 (common_t.py, unchanged): set-B layer
from the full corrected Tang and Cao table, substrate and all other quantities fixed (no temperature data),
wp4/core.solve with the scan mesh, parabolic dip H0/h = 0.3, labels from the largest wavenumber (b0 = largest k).

Stages (all outputs in out/, written as they are produced; a stage that finds its rows on disk does not redo them):
  flat    for T = 20, 70, 120 C and r = Omega/Omega0 = 1.00 .. 1.25 (step 0.01): flat-guide SAFE step, trapped-mode
          count, k_b1, k_b2, gap, MAC of b1 and b2 against the previous r.  An r is skipped for the SEM if the count
          is not 4 or b1/b2 identity is lost (MAC < 0.9, or the best MAC match is another mode).
          -> out/step3_flat.csv
  grid    SEM partner power on s/lambda0 = 5 .. 15 (step 0.5) at every r that is not skipped.  -> out/step3_grid.csv
  refine  for each T: the global grid maximum and the second best grid local maximum (8-neighbour test; points on the
          edge of the grid are listed but not refined) are refined
          by a local scan, step 0.002 in r and 0.1 in s/lambda0, window +-0.01 in r and +-0.5 in s/lambda0 around the
          grid point; if the best refined point lies on the window edge the window is moved there and scanned again
          (at most 4 moves, never outside the grid domain).  Refinement r values get the same flat checks (count 4, MAC > 0.9 against the grid r
          at the window centre).  -> out/step3_refine.csv, out/step3_refine_flat.csv
  checks  control at the paper-1 point (20 C, r = 1.0847..., s/lambda0 = 9.707...), reciprocity |T - T^T| and an
          energy balance at the best points: a direct global solve of the same dip (WP3 fe2d.Dip2D + fe2d.scatter,
          same scan mesh and material, not the column cascade of wp4/core) with the power absorbed in the PML and the
          non-guided flux through the end planes computed from the field, as in wp4/radiation.py.
          -> out/step3_checks.txt
  report  -> out/step3_report.txt, out/step3_best.csv
Run: python3 step3_freq_retune.py [stage ...]   (no argument: all stages; 4 worker processes)"""
import json, sys, time
from multiprocessing import Pool
from common_t import *
import fe2d as F

NPROC = 4
TS = (20, 70, 120)
RGRID = np.round(np.arange(1.00, 1.25 + 1e-9, 0.01), 2)
SGRID = np.round(np.arange(5.0, 15.0 + 1e-9, 0.5), 1)
DR, DS, WR, WS = 0.002, 0.1, 0.01, 0.5
F_FLAT, F_GRID = os.path.join(OUT, "step3_flat.csv"), os.path.join(OUT, "step3_grid.csv")
F_REF, F_REFFLAT = os.path.join(OUT, "step3_refine.csv"), os.path.join(OUT, "step3_refine_flat.csv")
F_CHK, F_REP, F_BEST = (os.path.join(OUT, f) for f in ("step3_checks.txt", "step3_report.txt", "step3_best.csv"))
SOL_COLS = "T_C,r,s_over_lambda0,partner_T12,left_in_b1,reflected,outside,n_trapped,recip_defect"
_OM = {}


def om_kt():
    if not _OM:
        _OM["v"] = reference()
    return _OM["v"]


def flat_info(T, r):
    Om0, kt = om_kt()
    pb = problem(T, r * Om0, kt)
    lab = branch(pb); n = len(pb.fp)
    k = {b: float(pb.md.k[i].real) for b, i in lab.items()}
    V = pb.md.W[:, [lab[b] for b in sorted(lab, key=lambda b: int(b[1:]))]]
    V = V / np.linalg.norm(V, axis=0)
    return dict(n=n, k=k, V=V)          # columns of V: b0, b1, ... (largest k first)


def mac_check(prev, cur):
    """MAC of b1 and b2 of cur against prev (labels from the largest k).  ok: best match is the same label and > 0.9"""
    if prev is None:
        return np.nan, np.nan, True
    M = np.abs(prev["V"].conj().T @ cur["V"])
    ok, vals = True, []
    for q in (1, 2):
        if q >= M.shape[0] or q >= M.shape[1]:
            return np.nan, np.nan, False
        vals.append(M[q, q]); ok &= int(np.argmax(M[:, q])) == q and M[q, q] > 0.9
    return vals[0], vals[1], bool(ok)


def sem_task(args):
    """one (T, r): flat problem once, SEM at every width in the list; returns result rows."""
    T, r, slist = args
    Om0, kt = om_kt()
    pb = problem(T, r * Om0, kt)
    lab = branch(pb)
    idx = {b: pb.fp.index(i) for b, i in lab.items()}; i, j = idx["b1"], idx["b2"]
    rows = []
    for sl in slist:
        o = solve_T(pb, sl)
        rows.append(dict(T=T, r=r, s=sl, partner=float(o["T"][i, j]), same=float(o["T"][i, i]),
                         refl=float(o["R"][i].sum()), outside=float(o["rad"][i]), n=len(pb.fp), recip=float(o["recip"]),
                         outside_min=float(o["rad"].min())))
    return rows


def fmt(x):
    return (f"{x['T']},{x['r']:.4f},{x['s']:.4f},{x['partner']:.10f},{x['same']:.10f},{x['refl']:.3e},"
            f"{x['outside']:.10f},{x['n']},{x['recip']:.2e}")


def read_rows(path):
    if not os.path.exists(path):
        return pd.DataFrame(columns=SOL_COLS.split(","))
    return pd.read_csv(path)


def run_tasks(tasks, path, header=SOL_COLS):
    new = not os.path.exists(path)
    with open(path, "a") as fh, Pool(NPROC) as pool:
        if new:
            fh.write(header + "\n")
        done = 0
        for rows in pool.imap_unordered(sem_task, tasks):
            for x in rows:
                fh.write(fmt(x) + "\n")
            fh.flush(); done += 1
            print(f"  {done}/{len(tasks)} r-columns done (T {rows[0]['T']}, r {rows[0]['r']:.4f})", flush=True)


# ------------------------------------------------------------------ stage flat
def stage_flat():
    if os.path.exists(F_FLAT):
        print("flat: on disk"); return
    lines = ["T_C,r,n_trapped,k_b1_h,k_b2_h,gap_h,mac_b1,mac_b2,skip,reason"]
    for T in TS:
        prev = None
        for r in RGRID:
            cur = flat_info(T, r)
            m1, m2, ok = mac_check(prev, cur)
            reason = []
            if cur["n"] != 4: reason.append(f"trapped count {cur['n']}")
            if not ok: reason.append("b1/b2 identity lost (MAC)")
            k1, k2 = cur["k"].get("b1", np.nan), cur["k"].get("b2", np.nan)
            lines.append(f"{T},{r:.2f},{cur['n']},{k1:.10f},{k2:.10f},{k1 - k2:.10f},{m1:.6f},{m2:.6f},"
                         f"{int(bool(reason))},{'; '.join(reason)}")
            print(lines[-1], flush=True)
            prev = cur
    open(F_FLAT, "w").write("\n".join(lines) + "\n")


def valid_r(T):
    fl = pd.read_csv(F_FLAT)
    return [round(float(r), 2) for r in fl[(fl.T_C == T) & (fl.skip == 0)].r]


# ------------------------------------------------------------------ stage grid
def stage_grid():
    have = read_rows(F_GRID)
    tasks = []
    for T in TS:
        for r in valid_r(T):
            got = have[(have.T_C == T) & (np.isclose(have.r, r))]
            if len(got) < len(SGRID):
                tasks.append((T, r, [float(s) for s in SGRID if not np.isclose(got.s_over_lambda0, s).any()]))
    n = sum(len(t[2]) for t in tasks)
    print(f"grid: {n} SEM solves in {len(tasks)} r-columns to run", flush=True)
    if tasks:
        run_tasks(tasks, F_GRID)


def grid_matrix(T):
    g = read_rows(F_GRID); g = g[g.T_C == T]
    P = np.full((len(RGRID), len(SGRID)), np.nan)
    for _, x in g.iterrows():
        a = int(np.argmin(abs(RGRID - x.r))); b = int(np.argmin(abs(SGRID - x.s_over_lambda0)))
        if np.isclose(RGRID[a], x.r) and np.isclose(SGRID[b], x.s_over_lambda0):
            P[a, b] = x.partner_T12
    return P


def local_maxima(P):
    """grid points not below any valid 8-neighbour (and above at least one); sorted by value, best first."""
    out = []
    for a in range(P.shape[0]):
        for b in range(P.shape[1]):
            v = P[a, b]
            if np.isnan(v): continue
            nb = [P[a + da, b + db] for da in (-1, 0, 1) for db in (-1, 0, 1)
                  if (da or db) and 0 <= a + da < P.shape[0] and 0 <= b + db < P.shape[1] and not np.isnan(P[a + da, b + db])]
            if nb and v >= max(nb) and v > min(nb):
                edge = a in (0, P.shape[0] - 1) or b in (0, P.shape[1] - 1)
                out.append((v, a, b, edge))
    return sorted(out, reverse=True)


# ------------------------------------------------------------------ stage refine
def refine_flat_ok(T, r, r_centre, cache):
    key = (T, round(r, 4), round(r_centre, 4))
    if key not in cache:
        ref, cur = flat_info(T, r_centre), flat_info(T, r)
        m1, m2, ok = mac_check(ref, cur)
        cache[key] = dict(n=cur["n"], k1=cur["k"].get("b1", np.nan), k2=cur["k"].get("b2", np.nan), m1=m1, m2=m2,
                          ok=bool(ok and cur["n"] == 4))
    return cache[key]


def stage_refine():
    flatcache, flatlines = {}, []
    if os.path.exists(F_REFFLAT):
        for _, x in pd.read_csv(F_REFFLAT).iterrows():
            flatcache[(int(x.T_C), round(x.r, 4), round(x.r_centre, 4))] = dict(
                n=int(x.n_trapped), k1=x.k_b1_h, k2=x.k_b2_h, m1=x.mac_b1, m2=x.mac_b2, ok=bool(x.ok))
    log = {}
    for T in TS:
        P = grid_matrix(T); lm = local_maxima(P)
        log[T] = []
        seeds = [m for m in lm if not m[3]][:2]          # interior local maxima only (an edge point is listed, not refined)
        for rank, (v, a, b, edge) in enumerate(seeds):
            rc, sc = float(RGRID[a]), float(SGRID[b])
            for move in range(5):
                rs = np.round(np.arange(rc - WR, rc + WR + 1e-9, DR), 4)
                ss = np.round(np.arange(sc - WS, sc + WS + 1e-9, DS), 4)
                rs = rs[(rs >= RGRID[0] - 1e-9) & (rs <= RGRID[-1] + 1e-9)]       # stay inside the scanned domain
                ss = ss[(ss >= SGRID[0] - 1e-9) & (ss <= SGRID[-1] + 1e-9)]
                rs = [r for r in rs if refine_flat_ok(T, r, round(rc, 2) if move == 0 else rc, flatcache)["ok"]]
                have = read_rows(F_REF)
                tasks = []
                for r in rs:
                    got = have[(have.T_C == T) & np.isclose(have.r, r)]
                    miss = [float(s) for s in ss if not np.isclose(got.s_over_lambda0, s, atol=1e-6).any()]
                    if miss: tasks.append((T, float(r), miss))
                print(f"refine T {T} seed {rank + 1} move {move}: centre r {rc:.4f} s {sc:.3f}, "
                      f"{sum(len(t[2]) for t in tasks)} solves", flush=True)
                if tasks: run_tasks(tasks, F_REF)
                have = read_rows(F_REF)
                w = have[(have.T_C == T) & have.r.apply(lambda x: any(np.isclose(x, r) for r in rs))
                         & have.s_over_lambda0.apply(lambda x: any(np.isclose(x, s, atol=1e-6) for s in ss))]
                best = w.loc[w.partner_T12.idxmax()]
                on_edge = (np.isclose(best.r, min(rs)) or np.isclose(best.r, max(rs))
                           or np.isclose(best.s_over_lambda0, ss.min()) or np.isclose(best.s_over_lambda0, ss.max()))
                log[T].append(dict(seed=rank + 1, move=move, rc=rc, sc=sc, best_r=float(best.r), best_s=float(best.s_over_lambda0),
                                   best=float(best.partner_T12), edge=bool(on_edge), n_r=len(rs)))
                at_domain = (np.isclose(best.r, RGRID[0]) or np.isclose(best.r, RGRID[-1])
                             or np.isclose(best.s_over_lambda0, SGRID[0]) or np.isclose(best.s_over_lambda0, SGRID[-1]))
                log[T][-1]["domain_edge"] = bool(at_domain)
                if not on_edge or at_domain:
                    break
                rc, sc = float(best.r), float(best.s_over_lambda0)
    with open(F_REFFLAT, "w") as fh:
        fh.write("T_C,r,r_centre,n_trapped,k_b1_h,k_b2_h,mac_b1,mac_b2,ok\n")
        for (T, r, rcen), x in sorted(flatcache.items()):
            fh.write(f"{T},{r:.4f},{rcen:.4f},{x['n']},{x['k1']:.10f},{x['k2']:.10f},{x['m1']:.6f},{x['m2']:.6f},{int(x['ok'])}\n")
    json.dump(log, open(os.path.join(OUT, "step3_refine_log.json"), "w"), indent=1)


# ------------------------------------------------------------------ stage checks
def energy_direct(T, r, sl):
    """direct global solve (WP3 fe2d.Dip2D, scan mesh), incident b1 from the left: power absorbed in the PML and the
    non-guided end flux, as wp4/radiation.py (there for set A and the WP3 mesh).  Returns fractions of the incident
    power and the flux balance of the dip domain (in - out - absorbed)."""
    Om0, kt = om_kt()
    pb = problem(T, r * Om0, kt)
    K.QM[0] = K.qm(tang_cao_T(T))
    md, mesh, Om = pb.md, pb.mesh, pb.Om; s = sl / pb.kt_ref
    inc = branch(pb)["b1"]
    dip = F.Dip2D(mesh, K.QM, H0, s, pb.cfg["margin"], pb.cfg["epu"])
    out, info = F.scatter(dip, md, Om, inc_left=[inc]); w = out[0]["w"]
    zero = (0 * K.QM[0][0], 0 * K.QM[0][1])
    m2 = RS_mesh(pb.cfg); m2.mat = np.where(mesh.pml, mesh.mat, 2)
    A_pml = F.Dip2D(m2, list(K.QM) + [zero], H0, s, pb.cfg["margin"], pb.cfg["epu"]).assemble(Om)
    P_abs = -0.5 * Om * np.imag(np.vdot(w, A_pml @ w))
    f = md.fwd; Wf, Wb, Ff, Fb = md.W[:, f], md.W[:, ~f], md.F[:, f], md.F[:, ~f]
    fi = list(np.where(f)[0]); bi = list(np.where(~f)[0]); j = fi.index(inc)
    ab = np.array([out[0]["refl"][n] for n in bi]); af = np.array([out[0]["trans"][n] for n in fi])
    WL = Wf[:, j] + Wb @ ab; FL = Ff[:, j] + Fb @ ab; WR = Wf @ af; FR = Ff @ af
    flux = lambda W_, F_: 0.5 * Om * np.imag(np.vdot(W_, F_))
    Pi = md.P[inc]
    in_left, out_right = flux(WL, FL), flux(WR, FR)
    gT = sum(abs(out[0]["trans"][n])**2 * md.P[n] for n in pb.fp)
    gR = sum(abs(out[0]["refl"][n])**2 * abs(md.P[n]) for n in pb.bp)
    nong = (out_right - gT) + (Pi - in_left - gR)
    i2 = branch(pb)["b2"]
    return dict(partner=float(abs(out[0]["trans"][i2])**2 * md.P[i2] / Pi), inferred=float(1 - (gT + gR) / Pi),
                pml=float(P_abs / Pi), nong=float(nong / Pi), direct=float((P_abs + nong) / Pi),
                bal=float((in_left - out_right - P_abs) / Pi))


def RS_mesh(cfg):
    return C.RS.mesh_of(cfg)


def best_points():
    """per T and seed: the best refined point (last move of that seed)."""
    ref = read_rows(F_REF); log = json.load(open(os.path.join(OUT, "step3_refine_log.json")))
    pts = []
    for T in TS:
        seen = []
        for e in log[str(T)]:
            if e["edge"] and any(x["seed"] == e["seed"] and x["move"] > e["move"] for x in log[str(T)]):
                continue
            x = ref[(ref.T_C == T) & np.isclose(ref.r, e["best_r"]) & np.isclose(ref.s_over_lambda0, e["best_s"], atol=1e-6)].iloc[0]
            key = (round(x.r, 4), round(x.s_over_lambda0, 4))
            if key in seen: continue
            seen.append(key)
            pts.append(dict(T=T, seed=e["seed"], edge=e["edge"], row=x))
    return pts


def stage_checks():
    Om0, kt = om_kt()
    L = []
    o = sem_task((20, R_B, [S_B]))[0]
    L.append(f"control: 20 C, r = {R_B:.10f}, s/lambda0 = {S_B:.6f}: partner {o['partner']:.10f}; paper-1 value "
             f"{P_B:.10f}; difference {o['partner'] - P_B:+.2e}; recip defect {o['recip']:.1e}")
    pts = best_points()
    L.append("")
    L.append("best points: reciprocity defect |T - T^T| (wp4/core.solve, scan mesh) and energy balance from a direct "
             "global solve (fe2d.Dip2D + fe2d.scatter, scan mesh, incident b1)")
    L.append(" T  seed  r        s/l0     partner(SEM)  partner(direct)  recip     outside(SEM)  outside(1-guided,direct)  "
             "PML absorbed  non-guided end flux  sum(direct)  closure in-out-abs")
    rows = [(20, 0, R_B, S_B)] + [(p["T"], p["seed"], float(p["row"].r), float(p["row"].s_over_lambda0)) for p in pts]
    for T, seed, r, sl in rows:
        o = sem_task((T, r, [sl]))[0]; e = energy_direct(T, r, sl)
        L.append(f" {T:3d} {seed if seed else 'ref':>4} {r:.4f}  {sl:7.4f}  {o['partner']:.8f}    {e['partner']:.8f}      "
                 f"{o['recip']:.1e}  {o['outside']:.6f}      {e['inferred']:.6f}                  {e['pml']:.6f}      "
                 f"{e['nong']:+.6f}            {e['direct']:.6f}     {e['bal']:+.1e}")
        print(L[-1], flush=True)
    open(F_CHK, "w").write("\n".join(L) + "\n")


# ------------------------------------------------------------------ stage report
def stage_report():
    fl = pd.read_csv(F_FLAT); g = read_rows(F_GRID); ref = read_rows(F_REF)
    L = ["Temperature pilot, Step 3: frequency re-tuning (r and s/lambda0), set-B layer, one-dip SEM, H0/h 0.3, scan mesh.",
         "Substrate CoFe2O4, layer density and permeability, c_L, rho0, lambda0 fixed (no temperature data).",
         f"Grid r = {RGRID[0]:.2f}..{RGRID[-1]:.2f} step 0.01, s/lambda0 = {SGRID[0]}..{SGRID[-1]} step 0.5; "
         f"refinement step {DR} in r, {DS} in s/lambda0.", ""]
    L.append("Flat-guide step: r values skipped for the SEM (trapped count not 4, or b1/b2 MAC < 0.9 vs previous r):")
    for T in TS:
        sk = fl[(fl.T_C == T) & (fl.skip == 1)]
        L.append(f" {T} C: " + ("none" if sk.empty else "; ".join(f"r {x.r:.2f} ({x.reason})" for _, x in sk.iterrows())))
        f = fl[fl.T_C == T]
        L.append(f"   trapped counts over the grid: {sorted(set(f.n_trapped))}; smallest MAC b1 {f.mac_b1.min():.4f}, "
                 f"b2 {f.mac_b2.min():.4f}; gap k_b1-k_b2 h {f.gap_h.min():.4f}..{f.gap_h.max():.4f}")
    L.append("")
    best, tab = {}, []
    pts = best_points()
    L.append(" T(C)  point            r        s/lambda0  partner T12   left in b1   reflected   outside      n   recip")
    for T in TS:
        P = grid_matrix(T); a, b = np.unravel_index(np.nanargmax(P), P.shape)
        gx = g[(g.T_C == T) & np.isclose(g.r, RGRID[a]) & np.isclose(g.s_over_lambda0, SGRID[b])].iloc[0]
        lm = local_maxima(P)
        for name, x in [("grid max", gx)] + [(f"refined max {p['seed']}" + (" [edge]" if p["edge"] else ""), p["row"])
                                            for p in pts if p["T"] == T]:
            L.append(f" {T:4d}  {name:16s} {x.r:.4f}   {x.s_over_lambda0:7.3f}   {x.partner_T12:.6f}    "
                     f"{x.left_in_b1:.6f}     {x.reflected:.2e}    {x.outside:.6f}   {int(x.n_trapped)}   {x.recip_defect:.1e}")
            tab.append(dict(T=T, point=name, r=x.r, s=x.s_over_lambda0, partner=x.partner_T12, left=x.left_in_b1,
                            refl=x.reflected, outside=x.outside, n=int(x.n_trapped)))
        first = [p for p in pts if p["T"] == T and p["seed"] == 1][0]["row"]
        best[T] = first
        L.append(f"       grid local maxima (value, r, s): " + "; ".join(
            f"{v:.4f} ({RGRID[a_]:.2f}, {SGRID[b_]:.1f}{', edge' if e else ''})" for v, a_, b_, e in lm[:6])
            + (f" (+{len(lm) - 6} more)" if len(lm) > 6 else ""))
    L.append("")
    b20 = best[20]
    for T in (70, 120):
        x = best[T]; d = x.partner_T12 - b20.partner_T12
        out = "(a) recovered to within 0.01 of the 20 C best" if d >= -0.01 else (
            "(b) partly recovered" if x.partner_T12 > PAPER_W[T] + 1e-3 else "(c) not recovered")
        L.append(f" {T} C: best r {x.r:.4f} (shift {x.r - b20.r:+.4f} vs 20 C best r {b20.r:.4f}), s/lambda0 "
                 f"{x.s_over_lambda0:.3f}; partner {x.partner_T12:.6f} vs 20 C best {b20.partner_T12:.6f} "
                 f"(difference {d:+.4f}, ratio {x.partner_T12 / b20.partner_T12:.4f}); fixed-r best width (Step 2) "
                 f"{PAPER_W[T]:.6f} -> outcome {out}")
    L.append(f" step 7 rule: 120 C best {best[120].partner_T12:.6f} {'>=' if best[120].partner_T12 >= 0.85 else '<'} 0.85")
    open(F_REP, "w").write("\n".join(L) + "\n"); print("\n".join(L))
    pd.DataFrame(tab).to_csv(F_BEST, index=False, float_format="%.10g")


# Step 2 (out/step2_sem.csv): best width at the paper-1 frequency (r fixed).  Outcome rule used in the report:
# (a) best partner power within 0.01 of the 20 C best; (b) not (a) but more than 0.001 above the Step 2 fixed-r best
# width value at the same T; (c) otherwise.
_S2 = pd.read_csv(os.path.join(OUT, "step2_sem.csv"))
PAPER_W = {int(T): float(_S2[(_S2.T_C == T) & _S2.case.str.startswith("(c)")].partner_T12.iloc[0]) for T in (20, 70, 120)}

if __name__ == "__main__":
    stages = sys.argv[1:] or ["flat", "grid", "refine", "checks", "report"]
    t0 = time.time()
    for st in stages:
        print(f"=== stage {st} ({time.time() - t0:.0f} s)", flush=True)
        globals()["stage_" + st]()
    print(f"total {time.time() - t0:.0f} s")
