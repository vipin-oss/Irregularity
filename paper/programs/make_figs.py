"""All manuscript figures from stored data.  python3 make_figs.py [f2 f3 ...]; no argument = all available."""
import sys, json, numpy as np, pandas as pd
from pcommon import *
from style import *
PDIR = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(PDIR, "..", "figures"); T = os.path.join(ROOT, "code", "thermo_inclined")
opt = json.load(open(os.path.join(DATA, "optima.json")))
def save(f, n): f.savefig(os.path.join(FIG, n + ".pdf"), dpi=400); f.savefig(os.path.join(FIG, n + ".png"), dpi=400); plt.close(f)
def D(n): return np.load(os.path.join(DATA, n))

def scan(case, H):
    d = pd.read_csv(os.path.join(T, "wp4", "out", "scan", f"{case}_H{H}.csv"), comment="#")
    return d

INC = {"x12": "b1", "x34": "b3"}; OUT = {"x12": "b2", "x34": "b4"}
def lab(b): return f"$M_{b[1:]}$"

def geometry():
    import render_geometry as R
    import matplotlib.patheffects as pe
    from matplotlib.gridspec import GridSpec
    img, (u0, u1, w0, w1) = R.render(S_px=230, ss=2)
    f = plt.figure(figsize=(W, 5.4)); gs = GridSpec(2, 1, height_ratios=[1.45, 1], figure=f, hspace=0.12)
    a = f.add_subplot(gs[0]); a.imshow(img, extent=(u0, u1, w0, w1), interpolation="lanczos", zorder=0); a.set_axis_off(); a.set_title("(a)", loc="left", pad=2)
    halo = [pe.withStroke(linewidth=2.2, foreground="white")]; dark = [pe.withStroke(linewidth=2.0, foreground="#10203a")]
    def P(x, y, z): u, w, _ = R.proj([x, y, z]); return float(u), float(w)
    A = lambda xy, xytext, col, **kw: a.annotate("", xy, xytext, arrowprops=dict(arrowstyle="-|>", color=col, lw=1.3, mutation_scale=9, shrinkA=0, shrinkB=0, **kw))
    box = dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", lw=0.6)
    # propagation arrows above the structure
    A(P(-1.6, 1.9, 2.0), P(-4.9, 1.9, 2.0), "#0033CC"); a.text(*P(-3.25, 1.9, 2.25), "incident mode", color="#0033CC", fontsize=8.5, ha="center", fontweight="bold")
    A(P(4.9, 1.9, 2.0), P(1.6, 1.9, 2.0), "#CC2200"); a.text(*P(3.25, 1.9, 2.25), "transmitted modes", color="#CC2200", fontsize=8.5, ha="center", fontweight="bold")
    # callouts outside the object
    a.annotate("PZT-4 layer,\npoled at 45°", xy=P(-1.6, 2.2, 1.0), xytext=(0.3, 4.2), fontsize=8.5, ha="center", va="center", bbox=box, arrowprops=dict(arrowstyle="-|>", color="0.25", lw=0.9, mutation_scale=8))
    a.annotate("CoFe$_2$O$_4$ substrate\n(half-space)", xy=P(-4.6, 0.0, -1.0), xytext=P(-6.9, -0.6, -2.0), fontsize=8.5, ha="center", va="center", bbox=box, arrowprops=dict(arrowstyle="-|>", color="0.25", lw=0.9, mutation_scale=8))
    a.annotate("parabolic dip\n(depth exaggerated)", xy=P(0.0, 0.4, -R.dip(np.array(0.0))), xytext=P(0.4, -1.0, -2.35), fontsize=8.5, ha="center", va="center", bbox=box, arrowprops=dict(arrowstyle="-|>", color="0.25", lw=0.9, mutation_scale=8))
    a.annotate("PML", xy=P(R.LX - 0.4, 1.5, 1.0), xytext=P(R.LX + 0.1, 2.9, 2.2), fontsize=8.5, ha="center", va="center", bbox=box, arrowprops=dict(arrowstyle="-|>", color="0.25", lw=0.9, mutation_scale=8))
    a.annotate("PML", xy=P(-R.LX + 0.4, 2.0, 1.0), xytext=(-5.4, 4.2), fontsize=8.5, ha="center", va="center", bbox=box, arrowprops=dict(arrowstyle="-|>", color="0.25", lw=0.9, mutation_scale=8))
    # poling axis on the cut face of the layer, direction (0, -sin g, cos g) in (x1, x2, x3)
    g = np.deg2rad(45.0); p0 = np.array([-0.9, R.YC, 0.12]); dv = 0.95 * np.array([0.0, np.cos(g), np.sin(g)])
    a.annotate("", P(*(p0 + dv)), P(*p0), arrowprops=dict(arrowstyle="-|>", color="#2A0A14", lw=2.2, mutation_scale=12, path_effects=[pe.withStroke(linewidth=4.0, foreground="white")]))
    a.text(*P(-0.9, R.YC - 0.05, 1.25), r"poling axis", fontsize=8, color="#2A0A14", ha="center", path_effects=halo)
    # coordinate triad
    o = np.array([u0 + 0.9, w0 + 1.2])
    for pt, name, off in ((np.array(R.proj([1, 0, 0])[:2]), "$x_1$", (0.12, -0.22)), (np.array(R.proj([0, 1, 0])[:2]), "$x_3$", (0.08, 0.02)), (np.array(R.proj([0, 0, -1])[:2]), "$x_2$", (0.10, -0.20))):
        a.annotate("", o + 0.9*pt, o, arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2, mutation_scale=9)); a.text(*(o + 0.9*pt + np.array(off)), name, fontsize=9, ha="center")
    a.set_xlim(u0 - 1.7, u1 + 0.5); a.set_ylim(w0 - 0.3, w1 + 0.9)
    b = f.add_subplot(gs[1]); x = np.linspace(-5, 5, 801); s, H0 = 6.0, 0.3; d = np.where(abs(x) <= s/2, H0*(1-4*x**2/s**2), 0)
    LAY, SUB = "#F7A850", "#5B8FCF"
    b.fill_between(x, -1, d, color=LAY, alpha=0.95, lw=0); b.fill_between(x, d, 2.2, color=SUB, alpha=0.9, lw=0); b.fill_between(x, 2.2, 3.0, color="#C9CCD3", lw=0)
    b.plot(x, d, "k", lw=1); b.axhline(-1, color="k", lw=1)
    b.annotate("", (0, H0), (0, 0), arrowprops=dict(arrowstyle="<->", lw=0.8)); b.text(0.25, 0.15, "$H_0$", va="center")
    b.annotate("", (s/2, -0.25), (-s/2, -0.25), arrowprops=dict(arrowstyle="<->", lw=0.8)); b.text(0, -0.35, "$s$", ha="center")
    b.text(-4.8, -0.5, "PZT-4 layer, poled at 45°", va="center"); b.text(-4.8, 1.3, "CoFe$_2$O$_4$ substrate"); b.text(0, 2.75, "PML", ha="center")
    for x0, t_, c_ in ((-4.8, "incident mode", "#0072BD"), (2.4, "transmitted", "#D95319")):
        b.annotate("", (x0+1.9, -1.2), (x0, -1.2), arrowprops=dict(arrowstyle="->", color=c_)); b.text(x0, -1.3, t_, color=c_, fontsize=8)
    b.set_xlim(-5, 5); b.set_ylim(3.0, -1.6); b.set_xlabel("$x_1/h$"); b.set_ylabel("$x_2/h$"); b.set_title("(b)", loc="left")
    f.savefig(os.path.join(FIG, "fig01_geometry.pdf"), dpi=300); f.savefig(os.path.join(FIG, "fig01_geometry.png"), dpi=220); plt.close(f)

def f2():
    r = np.loadtxt(os.path.join(DATA, "bench.csv"), delimiter=",", skiprows=1)
    f, ax = grid(2, 2, 4.6)
    a = ax[0, 0]; a.plot(r[:, 1], r[:, 3], "o", ms=3.5, mfc="none", color=BRICK, label="closed form [Liu et al.]")
    a.plot(r[:, 1], r[:, 2], ".", ms=3, color=NAVY, label="present"); a.set_xlabel("$kh$"); a.set_ylabel("$c/c_L$"); a.legend()
    a = ax[0, 1]; a.semilogy(r[:, 1], np.abs(r[:, 2]/r[:, 3]-1)+1e-16, "o", ms=3, color=NAVY); a.set_xlabel("$kh$"); a.set_ylabel("relative difference in $c$")
    a = ax[1, 0]; cv = json.load(open(os.path.join(DATA, "conv.json")))
    for q, (tag, v) in enumerate(cv.items()):
        p = [x["p"] for x in v[:-1]]; a.semilogy(p, [abs(x["partner"]-v[-1]["partner"]) for x in v[:-1]], "os"[q]+LS[q], color=C[q],
                                                 label="$M_1\\to M_2$, set A" if tag.startswith("x12") else "$M_3\\to M_4$, set B")
    a.set_xlabel("polynomial order $p$"); a.set_ylabel("$|T_p-T_7|$"); a.set_xticks([3, 4, 5, 6]); a.legend()
    a = ax[1, 1]; d = pd.read_csv(os.path.join(T, "wp4", "out", "independent.csv"), comment="#")
    a.plot([0, 1], [0, 1], color=GREY, lw=0.8); a.plot(d.T_ref, d.T_indep, "o", ms=3.5, mfc="none", color=NAVY, label="width scans")
    ind = json.load(open(os.path.join(DATA, "indep.json")))
    best = {}
    for k, v in ind.items():
        t = k.rsplit("_", 1)[0]
        if t not in best or v["ndof"] > best[t]["ndof"]: best[t] = v
    a.plot([v["sem_partner"] for v in best.values()], [v["partner"] for v in best.values()], "D", ms=5, color=BRICK, label="optima")
    a.set_xlabel("spectral-element power fraction"); a.set_ylabel("finite-element power fraction"); a.legend()
    save(f, "fig02_verification")

def f3():
    CC = C + [PURPLE]; LL = LS + [(0, (5, 1, 1, 1, 1, 1))]
    z = D("disp.npz"); Om, K, P = z["Om"], z["K_CLEVITE"], z["P_CLEVITE"]
    f, ax = grid(2, 2, 4.8)
    a = ax[0, 0]
    for n in range(5): a.plot(Om, K[:, n], color=CC[n], ls=LL[n], label=f"$M_{n}$")
    a.set_ylabel("$kh$"); a.legend(ncol=2)
    for a, (i, j, om) in zip([ax[0, 1], ax[1, 0]], [(1, 2, float(z["Om_x12"])), (3, 4, float(z["Om_x34"]))]):
        m = (Om > om-0.8) & (Om < om+0.8)
        for n in (i, j): a.plot(Om[m], K[m, n], color=CC[n], ls=LL[n], label=f"$M_{n}$")
        a.legend(loc="upper left")
        a.axvline(om, color=GREY, lw=0.7, ls=":"); a.set_ylabel("$kh$")
        ins = a.inset_axes([0.52, 0.09, 0.44, 0.34]); ins.plot(Om[m], K[m, i] - K[m, j], color=PURPLE, lw=1.4); ins.axvline(om, color=GREY, lw=0.7, ls=":")
        ins.set_title(r"$(k_%d-k_%d)\,h$" % (i, j), fontsize=8, pad=1); ins.tick_params(labelsize=7.5, length=2.5, pad=1.5); ins.locator_params(nbins=3)
    a = ax[1, 1]; m = (Om > 4) & (Om < 7)
    for q, n in enumerate((1, 2)):
        for comp, ls in ((2, "-"), (1, "--")):
            a.plot(Om[m], P[m, n, comp], color=C[n], ls=ls, label=f"$M_{n}$, $u_{comp+1}$")
    a.axvline(float(z["Om_x12"]), color=GREY, lw=0.7, ls=":"); a.set_ylabel("displacement energy share"); a.legend(ncol=2, fontsize=7, loc="upper center"); a.set_ylim(0, 1.0)
    for a in ax.flat: a.set_xlabel(r"$\Omega=\omega h/c_L$")
    save(f, "fig03_dispersion")

def f4():
    z = D("disp.npz"); om = float(z["Om_x12"])
    f, ax = grid(2, 3, 4.4, sharey=True)
    mesh = RS.mesh_of(FINE); x = mesh.x[:-1]
    for col, r in enumerate((0.85, 1.0, 1.15)):
        md = F.Modes(F.safe_matrices(mesh, QM), om*r); tr = RS.trapped(md); tr = sorted(tr, key=lambda i: -md.k[i].real)
        for row, n in enumerate((1, 2)):
            W = md.W[:, tr[n]].reshape(-1, NF)[:, :3]
            ref = W.flat[np.argmax(np.abs(W))]; W = W / ref; W = np.column_stack([W[:, 0].imag, W[:, 1].real, W[:, 2].real]); a = ax[row, col]
            for q in range(3): a.plot(W[:, q], x, color=C[q], ls=LS[q], label=("Im $u_1$", "Re $u_2$", "Re $u_3$")[q])
            a.axhline(0, color="k", lw=0.6); a.set_ylim(1.5, -1); a.set_xlim(-1.15, 1.15)
            if row == 1: a.set_xlabel("normalised displacement")
            if row == 0: a.set_title(f"$\\Omega/\\Omega_c={r:g}$", fontsize=9)
    for row, a in enumerate(ax[:, 0]): a.set_ylabel(f"$M_{row+1}$:  $x_2/h$", fontsize=9)
    top_legend(f, ax[0, 0], 3); save(f, "fig04_modes")

def f5():
    f, ax = grid(2, 2, 4.6, sharex=True)
    for a, (case, H) in zip(ax.flat, [("x12", 0.3), ("x34", 0.3), ("x12", 0.1), ("x34", 0.1)]):
        d = scan(case, H); d = d[(d.incident == INC[case]) & (d.s_over_lambda <= 60)]
        t = d[d.kind == "T"].pivot_table(index="s_over_lambda", columns="outgoing", values="power")
        rest = t.drop(columns=[INC[case], OUT[case]]).sum(axis=1)
        rad = 1 - d[d.kind.isin(["T", "R"])].groupby("s_over_lambda").power.sum()
        for q, (v, l) in enumerate([(t[OUT[case]], "partner"), (t[INC[case]], "incident mode"), (rest, "other trapped"), (rad, "radiated")]):
            a.plot(v.index, v.values, color=C[q], ls=LS[q], label=l)
        a.set_ylim(0, 1.02); a.set_title(a.get_title(loc="left") + (" $M_1$ incident" if case == "x12" else " $M_3$ incident") + f", $H_0/h={H}$", loc="left", fontsize=9)
    for a in ax[1]: a.set_xlabel(r"$s/\lambda_0$")
    for a in ax[:, 0]: a.set_ylabel("power fraction")
    top_legend(f, ax[0, 0]); save(f, "fig05_width")

def f6():
    f, ax = grid(2, 2, 5.0, sharex=True, sharey=True)
    lev = np.linspace(0, 1, 11)
    for a, (case, name) in zip(ax.flat, [("x12", "CLEVITE"), ("x12", "TC20"), ("x34", "CLEVITE"), ("x34", "TC20")]):
        z = D(f"map_{case}_{name}.npz"); assert z["done"].all() if z["done"].ndim else True
        Tm = z["T"][:, :, 0]
        im = a.contourf(z["s"], z["r"], Tm, levels=lev, cmap="YlGnBu", extend="neither")
        cs = a.contour(z["s"], z["r"], Tm, levels=[0.5, 0.9], colors=["black", "black"], linewidths=[0.7, 1.1], linestyles=["--", "-"])
        a.clabel(cs, levels=[0.5], fmt="%.1f", fontsize=6.5, inline=True)
        key = f"{case}_{name}" if f"{case}_{name}" in opt else f"{case}_{name}_w40"; o = opt[key]
        a.plot(o["s"], o["r"], "*", ms=9, mfc="white", mec="black", mew=0.6)
        a.set_title(("(%s) " % "abcd"[list(ax.flat).index(a)]) + ("$M_1\\to M_2$" if case == "x12" else "$M_3\\to M_4$") + (", set A" if name == "CLEVITE" else ", set B"), loc="left", fontsize=9)
    for a in ax[1]: a.set_xlabel(r"$s/\lambda_0$")
    for a in ax[:, 0]: a.set_ylabel(r"$\Omega/\Omega_0$")
    f.colorbar(im, ax=ax, label="partner power", shrink=0.85, ticks=np.linspace(0, 1, 6)); save(f, "fig06_maps")

def mech(case): return np.load(os.path.join(T, "wp4", "out", "mech", f"{case}_H0.3.npz"))
def f7():
    f, ax = grid(2, 2, 4.6, sharex=True)
    col5 = C + [PURPLE]; ls5 = LS + [(0, (5, 1, 1, 1, 1, 1))]
    for col, case in enumerate(("x12", "x34")):
        z = mech(case); m = [str(x) for x in z["modes"]]; d = z["d"]; i = m.index(INC[case])
        for b in sorted(m):
            n = m.index(b); q = int(b[1:])
            ax[0, col].plot(d, z["k"][:, n], color=col5[q], ls=ls5[q], lw=1.8, label=lab(b))
            if n != i: ax[1, col].plot(d, np.abs(z["C"][:, i, n]), color=col5[q], ls=ls5[q], lw=1.8)
        ax[1, col].set_xlabel("local depth $d/h$")
    ax[0, 0].set_ylabel("local $kh$"); ax[1, 0].set_ylabel(r"$|C_{\mathrm{inc},n}|$")
    ax[0, 0].set_title(r"(a) $M_1$ incident", loc="left"); ax[0, 1].set_title(r"(b) $M_3$ incident", loc="left"); ax[1, 0].set_title(r"(c) $M_1$ incident", loc="left"); ax[1, 1].set_title(r"(d) $M_3$ incident", loc="left")
    top_legend(f, ax[0, 1], 5); save(f, "fig07_local")

def f8():
    f, ax = grid(2, 2, 4.4, sharex=True)
    for a, (case, col) in zip(ax.flat, [("x12", "partner"), ("x34", "partner"), ("x12", "err"), ("x34", "err")]):
        z = mech(case); m = [str(x) for x in z["modes"]]; k = m.index(OUT[case] if col == "partner" else INC[case]) if col != "err" else m.index(OUT[case])
        d = scan(case, 0.3); d = d[(d.incident == INC[case]) & (d.kind == "T") & (d.outgoing == m[k]) & (d.s_over_lambda <= 60)].sort_values("s_over_lambda")
        sl = z["sl"]; sel = sl <= 60
        if col != "err":
            a.plot(d.s_over_lambda, d.power, color=NAVY, ls="-", lw=1.9, label="full two-dimensional solution (SEM)")
            a.plot(sl[sel], z["all"][sel, k], color=BRICK, ls="--", lw=1.7, label="all trapped local modes")
            a.plot(sl[sel], z["two"][sel, k], color=TEAL, ls="-.", lw=1.7, label="two local modes")
            if case == "x12":
                fu = np.interp(sl, d.s_over_lambda, d.power); dd = np.abs(z["two"][:, k] - fu); dd[sl > 30] = 0; s_pk = sl[int(np.argmax(dd))]
                w = (sl > s_pk - 0.45) & (sl < s_pk + 0.45); ys = np.concatenate([fu[w], z["all"][w, k], z["two"][w, k]]); pad = 0.25 * np.ptp(ys)
                ins = (s_pk - 0.45, s_pk + 0.45, ys.min() - pad, ys.max() + pad)
            a.set_ylabel(lab(m[k]) + " power"); a.set_ylim(0, 1.02)
        else:
            for key, c, ls in (("all", BRICK, "--"), ("two", TEAL, "-.")):
                a.semilogy(d.s_over_lambda, np.abs(np.interp(d.s_over_lambda, sl, z[key][:, k]) - d.power) + 1e-7, color=c, ls=ls, lw=1.7)
            a.set_ylabel("absolute difference"); a.set_xlabel(r"$s/\lambda_0$")
    for a, t in zip(ax.flat, (r"(a) $M_1\to M_2$", r"(b) $M_3\to M_4$", r"(c) $M_1\to M_2$, error", r"(d) $M_3\to M_4$, error")): a.set_title(t, loc="left")
    zoom_inset(ax[0, 0], [0.57, 0.62, 0.39, 0.30], (ins[0], ins[1]), (ins[2], ins[3]))
    top_legend(f, ax[0, 0], 3); save(f, "fig08_reduced")

def f9():
    f, ax = grid(2, 2, 4.4, sharex=True)
    for col, case in enumerate(("x12", "x34")):
        d = scan(case, 0.3); e = d[(d.incident == INC[case]) & (d.s_over_lambda <= 60)]
        g = e.groupby(["s_over_lambda", "kind"]).power.sum().unstack()
        rad = 1 - g[["T", "R"]].sum(axis=1)
        ax[0, col].semilogy(g.index, g["T"], color=NAVY, label="trapped, transmitted")
        ax[0, col].semilogy(g.index, np.maximum(g["R"], 1e-10), color=BRICK, ls="--", label="trapped, reflected")
        ax[0, col].semilogy(g.index, np.maximum(rad, 1e-10), color=SAGE, ls="-.", label="radiated")
        t = d[d.kind == "T"]; t = t.pivot_table(index="s_over_lambda", columns=["incident", "outgoing"], values="power"); t = t[t.index <= 60]
        a_, b_ = INC[case], OUT[case]
        ax[1, col].semilogy(t.index, np.abs(t[(a_, b_)] - t[(b_, a_)]) + 1e-12, color=NAVY)
        ax[1, col].set_xlabel(r"$s/\lambda_0$")
    ax[0, 0].set_ylabel("power fraction"); ax[1, 0].set_ylabel(r"$|T_{mn}-T_{nm}|$")
    top_legend(f, ax[0, 0], 3); save(f, "fig09_balance")

def f10():
    z = D("field.npz"); f, ax = grid(4, 2, 7.2, sharex="row")
    tags = ["x12_max", "x12_cross", "x12_node", "x34_max"]
    ROWN = {"x12_max": "lower-pair optimum", "x12_cross": "reference frequency", "x12_node": "conversion node", "x34_max": "upper-pair optimum"}
    for row, t in enumerate(tags):
        U = z[t + "_U"]; X, Y = z[t + "_X1"], z[t + "_X2"]; r, sl, s, Tp = z[t + "_meta"]
        for col, comp in enumerate((0, 2)):
            a = ax[row, col]; v = np.real(U[:, :, comp]); vm = np.abs(np.real(U[:, :, :3])).max()
            im = a.pcolormesh(X, Y, v / vm, cmap="RdBu_r", vmin=-1, vmax=1, shading="nearest", rasterized=True)
            a.set_ylim(1.2, -1); a.plot(X[:, 0], np.where(abs(X[:, 0]) <= s/2, 0.3*(1-4*X[:, 0]**2/s**2), 0), "k", lw=0.6)
            a.text(0.015, 0.06, f"({'abcdefgh'[2*row+col]}) $u_{comp+1}$", transform=a.transAxes, fontsize=8.5, va="bottom", ha="left", bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.2))
        pair = "$M_1\\to M_2$, set A" if t.startswith("x12") else "$M_3\\to M_4$, set B"
        ax[row, 0].set_title(ROWN[t] + ":  " + pair, loc="left", fontsize=8.5, fontweight="bold")
        ax[row, 1].set_title(f"$\\Omega/\\Omega_0={r:.2f}$, $s/\\lambda_0={sl:.1f}$, $T={Tp:.2f}$", loc="left", fontsize=8.5)
    for a in ax[-1]: a.set_xlabel("$x_1/h$")
    for a in ax[:, 0]: a.set_ylabel("$x_2/h$")
    f.colorbar(im, ax=ax, label="real part, divided by the largest $|\\mathrm{Re}\\,u|$ of its row", shrink=0.6); save(f, "fig10_fields")

def f11():
    z = D("edge.npz"); s = z["s"]; d = pd.read_csv(os.path.join(T, "wp4_addendum", "out", "edge_asym.csv"))
    f, ax = grid(2, 2, 4.4)
    for col, case in enumerate(("x12", "x34")):
        for q, fr in enumerate((0.0, 0.15, 0.3, 0.5)):
            ax[0, col].plot(s, z[f"{case}_{fr}"], color=C[q], ls=LS[q], label="sharp edges" if fr == 0 else f"rounded, $f={fr}$")
        ax[0, col].set_xlabel(r"$s/\lambda_0$")
        e = d[(d.case == case) & (d.H0 == 0.3)].sort_values("s_over_lambda"); a = ax[1, col]
        a.loglog(e.s_over_lambda, e.estimate, "k--", lw=1, label="leading-order estimate")
        a.loglog(e.s_over_lambda, e.reduced_max, "o-", color=NAVY, ms=3.5, label="coupled modes")
        m = e.fe_max.notna(); a.loglog(e.s_over_lambda[m], e.fe_max[m], "D", color=BRICK, mfc="none", ms=6, label="two-dimensional solution")
        a.set_xlabel(r"$s/\lambda_0$")
    ax[0, 0].set_ylabel("partner power"); ax[1, 0].set_ylabel("maximum over one period")
    for c_, t in enumerate((r"$M_1\to M_2$", r"$M_3\to M_4$")):
        ax[0, c_].set_title(ax[0, c_].get_title(loc="left") + " " + t, loc="left", fontsize=9); ax[1, c_].set_title(ax[1, c_].get_title(loc="left") + " " + t, loc="left", fontsize=9)
    h0, l0 = ax[0, 0].get_legend_handles_labels(); h1, l1 = ax[1, 0].get_legend_handles_labels()
    ax[0, 0].legend(h0, l0, fontsize=7, loc="upper right"); ax[1, 0].legend(h1, l1, fontsize=7, loc="lower left"); save(f, "fig11_edges")

def f13():
    z = D("materials.npz"); s = z["s"]; f, ax = grid(2, 2, 4.4, sharex=True, sharey=True)
    for col, case in enumerate(("x12", "x34")):
        for row, name in enumerate(("CLEVITE", "TC20")):
            a = ax[row, col]
            for q, (tag, l) in enumerate((("same", r"$\Omega=\Omega_0$"), ("own", "set's own crossing"), ("opt", "local optimum frequency"))):
                a.plot(s, z[f"{case}_{name}_{tag}"], color=C[q], ls=LS[q], label=l)
            a.set_title(a.get_title(loc="left") + (" $M_1\\to M_2$" if case == "x12" else " $M_3\\to M_4$") + (", set A" if name == "CLEVITE" else ", set B"), loc="left", fontsize=9)
            a.set_ylim(bottom=0)
    for a in ax[1]: a.set_xlabel(r"$s/\lambda_0$")
    for a in ax[:, 0]: a.set_ylabel("partner power")
    top_legend(f, ax[0, 0], 3); save(f, "fig13_materials")

def f14():
    f, ax = grid(2, 2, 4.4, sharex=True)
    for col, case in enumerate(("x12", "x34")):
        d = pd.read_csv(os.path.join(T, "wp4_addendum", "out", f"freq_{case}.csv"))
        for q, st in enumerate(("peak1", "node1", "peak2")):
            e = d[d["set"] == st].sort_values("r"); l = f"$s/\\lambda_0={e.s_over_lambda0.iloc[0]:g}$"
            ax[0, col].plot(e.r, e.partner, color=C[q % 4], ls=LS[q % 4], label=l); ax[1, col].semilogy(e.r, np.maximum(e.radiated, 1e-6), color=C[q % 4], ls=LS[q % 4])
        ax[0, col].legend(fontsize=7); ax[1, col].set_xlabel(r"$\Omega/\Omega_0$")
    ax[0, 0].set_ylabel("partner power"); ax[1, 0].set_ylabel("radiated power"); save(f, "fig14_frequency")

def f16():
    f, ax = plt.subplots(1, 2, figsize=(W, 3.6), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1])); b, c = ax
    w = D("map_x34_CLEVITE_long.npz"); T2 = np.array(w["T"], float); T2[T2 <= 0] = np.nan; ok = ~np.all(np.isnan(T2), axis=1)
    im = b.pcolormesh(w["s"], w["r"][ok], T2[ok], cmap="YlGnBu", vmin=0, vmax=1, shading="nearest", rasterized=True)
    o = opt["x34_CLEVITE_long"]; b.plot(o["s"], o["r"], "*", ms=9, mfc="white", mec="black", mew=0.6)
    b.set_xlabel(r"$s/\lambda_0$"); b.set_ylabel(r"$\Omega/\Omega_0$"); b.set_title(r"(a) $M_3\to M_4$, set A, sampled values", loc="left", fontsize=9)
    b.add_patch(plt.Rectangle((54, 0.915), 9.0, 0.012, fill=False, ec="black", lw=1.0))
    f.colorbar(im, ax=b, label="partner power", ticks=np.linspace(0, 1, 6))
    q = np.load(os.path.join(DATA, "map_x34_peak_zoom.npz")); Tq = q["T"]; S, R = np.meshgrid(q["s"], q["r"])
    im2 = c.contourf(q["s"], q["r"], Tq, levels=np.linspace(0.6, 1.0, 17), cmap="YlGnBu", extend="min")
    cs = c.contour(q["s"], q["r"], Tq, levels=[0.95], colors="black", linewidths=0.8); c.clabel(cs, fmt="%.2f", fontsize=6.5)
    c.plot(S.ravel(), R.ravel(), ".", ms=1.5, color="black", alpha=0.5)
    ro = json.load(open(os.path.join(DATA, "reopt_long.json")))["refined_A"]
    c.plot(o["s"], o["r"], "*", ms=14, mfc="white", mec="black", mew=0.9, label="scan optimum", zorder=5)
    c.plot(ro["s_over_lambda0"], ro["r"], "D", ms=8, mfc="magenta", mec="black", mew=0.9, label="refined optimum", zorder=6)
    ds = ro["s_over_lambda0"] - o["s"]; dr = ro["r"] - o["r"]
    c.annotate(r"$\Delta(s/\lambda_0)=%+.2f$" "\n" r"$\Delta(\Omega/\Omega_0)=%+.4f$" % (ds, dr), xy=(ro["s_over_lambda0"], ro["r"]), xytext=(0.04, 0.96), textcoords="axes fraction", fontsize=7.5, va="top", ha="left", bbox=dict(fc="white", ec="0.6", alpha=0.9, boxstyle="round,pad=0.25"), arrowprops=dict(arrowstyle="-", color="0.3", lw=0.7))
    c.set_xlabel(r"$s/\lambda_0$"); c.set_ylabel(r"$\Omega/\Omega_0$"); c.set_title("(b) neighbourhood of the maximum (7 × 7 nodes)", loc="left", fontsize=9)
    f.colorbar(im2, ax=c, label="partner power (zoom scale 0.6–1)", ticks=[0.6, 0.8, 1.0]); c.legend(loc="lower left", fontsize=7.5, frameon=True, framealpha=0.9)
    save(f, "fig16_longmap")

def f17():
    f, ax = grid(2, 2, 4.4)
    def ld(tag):
        d = np.loadtxt(os.path.join(DATA, f"edge_decomp_{tag}.csv"), delimiter=",", skiprows=1)
        return dict(s=d[:, 0], ex=d[:, 1] + 1j*d[:, 2], born=d[:, 3] + 1j*d[:, 4], E=d[:, 5] + 1j*d[:, 6], R=d[:, 7] + 1j*d[:, 8], dphi=d[:, 9])
    for a, tag, ttl, smin in ((ax[0, 0], "x12_r1.0", r"(a) $M_1\to M_2$, $\Omega=\Omega_0$", 14), (ax[0, 1], "x34_r0.9206", r"(b) $M_3\to M_4$, $\Omega=0.9206\,\Omega_0$", 14)):
        d = ld(tag); m = d["s"] >= smin
        a.plot(d["s"][m], abs(d["ex"][m])**2, color=NAVY, label="coupled modes")
        a.plot(d["s"][m], abs(d["born"][m])**2, color=BRICK, ls="--", label="first order")
        a.plot(d["s"][m], abs(d["E"][m])**2, color=SAGE, ls="-.", label="leading edge term")
        a.set_title(ttl, loc="left", fontsize=9); a.set_xlabel(r"$s/\lambda_0$"); a.set_ylim(bottom=0); a.axhline(1, color=GREY, lw=0.7, ls=":")
    ax[0, 0].set_ylabel(r"$|t|^2$"); top_legend(f, ax[0, 0], ncol=3)
    from scipy.signal import argrelextrema
    for tag, c, l, lab in (("x12_r1.0", NAVY, "-", r"$M_1\to M_2$, $\Omega_0$"), ("x34_r1.0", BRICK, "--", r"$M_3\to M_4$, $\Omega_0$"), ("x34_r0.9206", SAGE, "-.", r"$M_3\to M_4$, $0.9206\,\Omega_0$")):
        d = ld(tag); pk = argrelextrema(abs(d["ex"])**2, np.greater)[0]; pk = pk[d["s"][pk] >= 14]
        off = d["dphi"][pk] / np.pi - 2 * np.round(d["dphi"][pk] / (2 * np.pi))
        ax[1, 0].plot(d["s"][pk], off, color=c, ls=l, marker="o", ms=3, label=lab)
        ax[1, 1].semilogy(d["s"][pk], abs(d["R"][pk]) / abs(d["E"][pk]), color=c, ls=l, marker="o", ms=3, label=lab)
    ax[1, 0].axhline(0, color="k", lw=0.6); ax[1, 0].set_ylabel(r"offset of the maximum from $2\pi N$ ($\pi$)"); ax[1, 0].set_title("(c)", loc="left", fontsize=9)
    ax[1, 1].axhline(1, color="k", lw=0.6); ax[1, 1].set_ylabel("remainder / edge term")
    from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
    ax[1, 1].yaxis.set_major_locator(FixedLocator([0.2, 0.5, 1, 2, 5])); ax[1, 1].yaxis.set_major_formatter(FixedFormatter(["0.2", "0.5", "1", "2", "5"])); ax[1, 1].yaxis.set_minor_formatter(NullFormatter()); ax[1, 1].set_title("(d)", loc="left", fontsize=9)
    for a in ax[1]: a.set_xlabel(r"$s/\lambda_0$")
    handles, labels = ax[1, 0].get_legend_handles_labels()
    f.legend(handles, labels, loc="outside lower center", ncol=3, fontsize=7)
    save(f, "fig17_edge_phase")

if __name__ == "__main__":
    failures = []
    for n in (sys.argv[1:] or ["geometry", "f2", "f3", "f4", "f5", "f6", "f7", "f8", "f9", "f10", "f11", "f12", "f13", "f14", "f16", "f17"]):
        try: globals()[n](); print(n, "ok")
        except Exception as e:
            print(n, "FAIL", type(e).__name__, e)
            failures.append(n)
    if failures:
        sys.exit(1)
