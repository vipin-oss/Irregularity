"""Compare the free-plate SH solver with Kubrusly et al. (2019) Figs 12 and 13.
Inputs: out/kubrusly_benchmark.csv (this solver), and in paper/verification/kubrusly2019/:
  fig12_fig13_curves_digitised.csv, fig12_fig13_symbols_digitised.csv (digitised from the published figure, not the
  authors' data) and dib2018_tables_9_10_15_16.csv (the authors' tabulated FEM and experimental values, Data in Brief 2018).
Outputs: figures in paper/verification/kubrusly2019/figs/, and out/compare_table.csv, out/compare_summary.md."""
import os, csv, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
VER = os.path.normpath(os.path.join(HERE, "..", "..", "..", "paper", "verification", "kubrusly2019"))
FIGS = os.path.join(VER, "figs"); os.makedirs(FIGS, exist_ok=True); OUT = os.path.join(HERE, "out")
UNC = {("fig12", "a"): 0.004, ("fig12", "b"): 0.006, ("fig13", "a"): 0.006, ("fig13", "b"): 0.004}
def rows(p): return [r for r in csv.DictReader(l for l in open(p) if not l.startswith("#"))]
sol = rows(os.path.join(OUT, "kubrusly_benchmark.csv"))
cur = rows(os.path.join(VER, "fig12_fig13_curves_digitised.csv"))
sym = rows(os.path.join(VER, "fig12_fig13_symbols_digitised.csv"))
dib = rows(os.path.join(VER, "dib2018_tables_9_10_15_16.csv"))
FIG = {0.25: "fig12", 0.75: "fig13"}; DP = {0.25: 25, 0.75: 75}
PANEL = {"R11": "a", "R10": "a", "TT11": "b", "TT10": "b"}
VARS = [("mono", "single 367 kHz, gated paths", "C0", "--"), ("monoP", "single 367 kHz + probe filter", "C1", "--"),
        ("burstP", "8-cycle Hann burst + probe filter", "C3", "-"),
        ("burstPrect", "8-cycle plain (rectangular) burst + probe filter", "C2", "-"), ("full", "single 367 kHz, whole trapezoid, ungated", "0.6", ":")]
def sol_curve(d, var, q):
    s = sorted([(float(r["ell_lam"]), float(r[f"{var}_{q}"])) for r in sol if abs(float(r["depth"]) - d) < 1e-9])
    return np.array(s).T
def dig_curve(d, q):
    s = sorted([(float(r["l_over_lambda"]), float(r["value"])) for r in cur
                if r["figure"] == FIG[d] and r["quantity"] == q])
    return np.array(s).T if s else None
def dig_at(d, q, x, win=0.03):
    c = dig_curve(d, q)
    if c is None: return None
    m = np.abs(c[0] - x) <= win
    if m.sum() < 2: return None
    return float(np.polyval(np.polyfit(c[0][m], c[1][m], 1), x))
# ---- figures
for d in (0.25, 0.75):
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, qs in zip(axs, (("R11", "R10"), ("TT11", "TT10"))):
        for q, mk in zip(qs, ("o", "s")):
            c = dig_curve(d, q)
            if c is not None: ax.plot(c[0], c[1], ".", ms=1.5, color="k", label=f"{q} paper FEM (digitised)")
            for var, lab, col, ls in VARS:
                x, y = sol_curve(d, var, q); ax.plot(x, y, ls, color=col, lw=1.2, label=f"{q} {lab}")
            tf = [(float(r["l_over_lambda"]), float(r["value"])) for r in dib
                  if r["quantity"] == q and int(r["depth_pct"]) == DP[d] and r["source"] == "FEM"]
            te = [(float(r["l_over_lambda"]), float(r["value"])) for r in dib
                  if r["quantity"] == q and int(r["depth_pct"]) == DP[d] and r["source"] == "Exp"]
            ax.plot(*np.array(tf).T, "x", color="k", ms=7, label=f"{q} paper FEM (tabulated)")
            ax.plot(*np.array(te).T, mk, mfc="none", mec="g", ms=8, label=f"{q} experiment (tabulated)")
        ax.set_xlabel("taper length / 10 mm"); ax.set_xlim(0, 4); ax.grid(alpha=0.3)
        ax.set_ylabel("R" if qs[0] == "R11" else "TT")
    axs[1].legend(fontsize=6, ncol=1, loc="best"); axs[0].legend(fontsize=6, loc="best")
    fig.suptitle(f"SH1 incident, {DP[d]}% one-sided thinning, 8 mm Al (Kubrusly et al. 2019, {FIG[d].replace('fig', 'Fig. ')})")
    fig.tight_layout(); fig.savefig(os.path.join(FIGS, f"{FIG[d]}_comparison.png"), dpi=150); plt.close(fig)
# ---- table at the experimental positions
tab = []
for r in dib:
    d = 0.25 if r["depth_pct"] == "25" else 0.75; q = r["quantity"]; x = float(r["l_over_lambda"])
    if r["source"] != "FEM": continue
    exp = [float(e["value"]) for e in dib if e["quantity"] == q and e["depth_pct"] == r["depth_pct"]
           and e["source"] == "Exp" and e["alpha_deg"] == r["alpha_deg"]]
    srow = [s for s in sol if abs(float(s["depth"]) - d) < 1e-9 and abs(float(s["ell_lam"]) - round(x, 5)) < 2e-5]
    if not srow:  # interpolate on the grid
        vals = {var: float(np.interp(x, *sol_curve(d, var, q))) for var, *_ in VARS}
    else:
        vals = {var: float(srow[0][f"{var}_{q}"]) for var, *_ in VARS}
    dg = dig_at(d, q, x)
    tab.append(dict(depth_pct=r["depth_pct"], quantity=q, alpha_deg=r["alpha_deg"], l_over_lambda=f"{x:.4f}",
                    paper_FEM=float(r["value"]), paper_exp=(exp[0] if exp else ""),
                    digitised_curve=("" if dg is None else round(dg, 4)), digitisation_unc=UNC[(FIG[d], PANEL[q])],
                    **{f"solver_{k}": round(v, 4) for k, v in vals.items()},
                    diff_burstP_vs_FEM=round(vals["burstP"] - float(r["value"]), 4),
                    diff_burstPrect_vs_FEM=round(vals["burstPrect"] - float(r["value"]), 4),
                    diff_monoP_vs_FEM=round(vals["monoP"] - float(r["value"]), 4),
                    diff_burstP_vs_exp=("" if not exp else round(vals["burstP"] - exp[0], 4)),
                    diff_burstPrect_vs_exp=("" if not exp else round(vals["burstPrect"] - exp[0], 4)),
                    diff_paperFEM_vs_exp=("" if not exp else round(float(r["value"]) - exp[0], 4))))
with open(os.path.join(OUT, "compare_table.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(tab[0].keys())); w.writeheader(); w.writerows(tab)
# ---- summary
L = ["Maximum absolute difference at the tabulated taper angles (paper FEM: 8 angles; experiment: 4 or 7 angles).", "",
     "| depth | quantity | mono vs paper FEM | monoP vs paper FEM | Hann burst+probe vs paper FEM | plain burst+probe vs paper FEM | plain burst+probe vs exp | paper FEM vs exp |",
     "|---|---|---|---|---|---|---|---|"]
for dp in ("25", "75"):
    for q in ("R11", "R10", "TT11", "TT10"):
        t = [r for r in tab if r["depth_pct"] == dp and r["quantity"] == q]
        m = lambda key: np.abs([r[key] for r in t if r[key] != ""]).max()
        c = np.abs([r["solver_mono"] - r["paper_FEM"] for r in t]).max()
        L.append(f"| {dp}% | {q} | {c:.3f} | {m('diff_monoP_vs_FEM'):.3f} | {m('diff_burstP_vs_FEM'):.3f} | {m('diff_burstPrect_vs_FEM'):.3f} | {m('diff_burstPrect_vs_exp'):.3f} | {m('diff_paperFEM_vs_exp'):.3f} |")
open(os.path.join(OUT, "compare_summary.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
