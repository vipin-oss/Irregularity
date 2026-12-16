"""Paper 2, independent check (docs/24), task B: substrate depth study for the upper pair (case up, b3 -> b4).

Repeats the power accounting of docs/23 section 4 (followup_A.py part "Ls") for case up at the two gaps
g = 100.648 and 104.527 lambda0 (the first M3 maximum and minimum of docs/23 section 6), Ls = 3, 6, 9, 12 h,
PML Lp = 2 Ls / 3, scan element size (followup_power.cfg_Ls).  Prediction written first: out/independent/prediction_B.txt.

Reported per Ls and gap:
  * the mode list: trapped modes (code criterion of wp4: |Im k| < 1e-4 |Re k|, < 5 % of |W|^2 in the PML), and the
    slowest non-trapped forward modes with their phase speed Omega / Re k against the substrate limiting speed;
  * P_out = 1 - sum T - sum R over b0..b4 (power outside the trapped modes b0..b4), the deficit over the code's trapped
    set (differs from P_out only if a further mode is trapped), T into any further trapped mode;
  * the direct split of the deficit: PML absorption in dip 1, in the gap and in dip 2, non-guided flux through the
    right and the left end plane, and the closure of this bookkeeping;
  * the non-guided flux at distances x behind dip 2 (flat guide continued, PML of the model), and the partner power.
Uses followup_power.py unchanged.  Run: python3 followup_upLs.py  -> out/independent/B_upLs.txt, .json"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import followup_power as FP
OUT = os.path.join(HERE, "out", "independent"); os.makedirs(OUT, exist_ok=True)
LS = (3, 6, 9, 12)
GAPS = (100.648, 104.527)
KEEP = ["b0", "b1", "b2", "b3", "b4"]
C_LIM = 1.14961130          # substrate limiting speed / c_L (wp2 map, column c_lim)
XS = (0.0, 5.0, 20.0, 100.0)


def main():
    L = []; js = {}
    def P(s=""):
        L.append(s); print(s, flush=True)
        open(os.path.join(OUT, "B_upLs.txt"), "w").write("\n".join(L) + "\n")
    P("Task B: upper pair (case up, b3 -> b4, Omega 7.592830, s/lambda0 6.75), substrate depth Ls = 3, 6, 9, 12 h, PML 2 Ls / 3.")
    P("Full-trace cascade (M3) and direct power accounting of docs/23 section 2.  Fractions of the incident power.  Sensitivity")
    P("study of one discretisation, not a convergence proof.  Prediction written first: out/independent/prediction_B.txt.\n")
    for Ls in LS:
        t0 = time.time(); cfg = FP.cfg_Ls(Ls); c = FP.Case("up", cfg=cfg); lam = c.lam0
        klim = c.Om / C_LIM
        extra = [b for b in c.lab if b not in KEEP]
        nt = sorted([j for j in range(c.N) if j not in c.ftr], key=lambda j: c.kf[j].imag)[:4]
        P(f"Ls {Ls} h (nS {cfg['nS']}, Lp {cfg['Lp']:.1f} h, nP {cfg['nP']}): {c.N} modes; trapped "
          + ", ".join(f"{b} {c.kf[c.ftr[i]].real:.5f}{c.kf[c.ftr[i]].imag:+.1e}i" for i, b in enumerate(c.lab)))
        P(f"  trapped modes beyond b0..b4: {extra if extra else 'none'};  k_lim h = Omega / c_lim = {klim:.5f}")
        P("  slowest-decaying non-trapped forward modes (k h, c/cL = Omega / Re k): "
          + "; ".join(f"{c.kf[j].real:.4f}{c.kf[j].imag:+.4f}i ({c.Om / c.kf[j].real:.4f})" for j in nt))
        sub = [j for j in range(c.N) if j not in c.ftr and c.kf[j].real > klim and abs(c.kf[j].imag) < 0.05 * c.kf[j].real]
        P(f"  non-trapped modes with Re k > k_lim (phase speed below c_lim) and |Im k| < 0.05 Re k: "
          + (", ".join(f"{c.kf[j].real:.4f}{c.kf[j].imag:+.4f}i" for j in sub) if sub else "none"))
        res = c.balance([x * lam for x in GAPS], KEEP, 6.0200)
        rec = dict(N=c.N, trapped={b: [float(c.kf[c.ftr[i]].real), float(c.kf[c.ftr[i]].imag)] for i, b in enumerate(c.lab)},
                   extra_trapped=extra, k_lim=float(klim), slowest=[[float(c.kf[j].real), float(c.kf[j].imag)] for j in nt],
                   subsonic_untrapped=[[float(c.kf[j].real), float(c.kf[j].imag)] for j in sub], gaps={})
        for x, q in zip(GAPS, res):
            T = q["T"]; par = float(T[c.par]); ext = {b: float(T[c.lab.index(b)]) for b in extra}
            ds = c.downstream(q["a"], [xx * lam for xx in XS])
            top = "; ".join(f"{p_:.4f} in {k_.real:.4f}{k_.imag:+.4f}i (c/cL {c.Om / k_.real:.3f})" for p_, k_ in q["own_top"][:3])
            P(f"  g {x:8.3f} lambda0: partner P {par:.6f}; P_out (outside b0..b4) {q['out_keep']:.6f}; deficit (code trapped set) "
              f"{q['deficit']:.6f}; T into further trapped modes {ext if ext else '-'}")
            P(f"      PML {q['pml']:.6f} (dip1 {q['dip1_abs']:.6f}, gap {q['gap_abs']:.6f}, dip2 {q['dip2_abs']:.6f}); end R {q['nong_R']:.6f}; "
              f"end L {q['nong_L']:.2e}; closure {q['closure']:+.1e}; PML share of the deficit {q['pml'] / q['deficit']:.3f}")
            P("      non-guided flux behind dip 2 at x = " + ", ".join(f"{xx:g}: {v:.6f}" for xx, v in zip(XS, ds)) + " lambda0")
            P(f"      largest own fluxes of non-trapped modes at the right port: {top}")
            rec["gaps"][str(x)] = dict(partner=par, P_out=float(q["out_keep"]), deficit=float(q["deficit"]), T_extra=ext,
                                       pml=float(q["pml"]), dip1=float(q["dip1_abs"]), gap=float(q["gap_abs"]), dip2=float(q["dip2_abs"]),
                                       end_R=float(q["nong_R"]), end_L=float(q["nong_L"]), closure=float(q["closure"]),
                                       downstream=dict(zip([str(v) for v in XS], [float(v) for v in ds])))
        rec["seconds"] = round(time.time() - t0); js[f"Ls{Ls}"] = rec
        P(f"  ({rec['seconds']} s)\n")
        json.dump(js, open(os.path.join(OUT, "B_upLs.json"), "w"), indent=1)
    base = js["Ls3"]["gaps"]
    for x in GAPS:
        k = str(x)
        P(f"g {x} lambda0: max |P_out(Ls) - P_out(Ls 3)| = {max(abs(js[f'Ls{l}']['gaps'][k]['P_out'] - base[k]['P_out']) for l in LS):.2e}; "
          f"max |partner(Ls) - partner(Ls 3)| = {max(abs(js[f'Ls{l}']['gaps'][k]['partner'] - base[k]['partner']) for l in LS):.2e}")


if __name__ == "__main__":
    main()
