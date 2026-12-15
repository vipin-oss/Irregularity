s = open("make_figs.py").read()
def rep(a, b, n=1):
    global s
    assert s.count(a) >= 1, a; s = s.replace(a, b)
# mode shapes: u1 is in quadrature with u2, u3
rep('W = np.real(W / ref); a = ax[row, col]', 'W = W / ref; W = np.column_stack([W[:, 0].imag, W[:, 1].real, W[:, 2].real]); a = ax[row, col]')
rep('label=f"$u_{q+1}$")', 'label=("Im $u_1$", "Re $u_2$", "Re $u_3$")[q])')
rep('for comp, ls in ((2, "-"), (0, "--")):', 'for comp, ls in ((2, "-"), (1, "--")):')
rep('a.set_ylim(0, 1.35)', 'a.set_ylim(0, 1.25)')
# panel descriptions go into titles
rep('a.set_ylim(0, 1.02); a.text(0.98, 0.93, ("$M_1$ incident" if case == "x12" else "$M_3$ incident") + f", $H_0/h={H}$", transform=a.transAxes, ha="right", fontsize=8)',
    'a.set_ylim(0, 1.02); a.set_title(a.get_title(loc="left") + (" $M_1$ incident" if case == "x12" else " $M_3$ incident") + f", $H_0/h={H}$", loc="left", fontsize=9)')
rep('a.text(0.97, 0.9, ("$M_1\\\\to M_2$" if c == "x12" else "$M_3\\\\to M_4$") + f", $H_0/h={H}$", transform=a.transAxes, ha="right", fontsize=8)',
    'a.set_title(a.get_title(loc="left") + (" $M_1\\\\to M_2$" if c == "x12" else " $M_3\\\\to M_4$") + f", $H_0/h={H}$", loc="left", fontsize=9)')
rep('a.text(0.98, 0.93, ("$M_1\\\\to M_2$" if case == "x12" else "$M_3\\\\to M_4$") + (", set A" if name == "CLEVITE" else ", set B"), transform=a.transAxes, ha="right", fontsize=8)\n            a.set_ylim(0, 1.12)',
    'a.set_title(a.get_title(loc="left") + (" $M_1\\\\to M_2$" if case == "x12" else " $M_3\\\\to M_4$") + (", set A" if name == "CLEVITE" else ", set B"), loc="left", fontsize=9)\n            a.set_ylim(0, 1.05)')
# local spectrum: one colour per mode index, legends clear of curves
a0 = s.index("def f7():"); a1 = s.index("def f8():")
s = s[:a0] + '''def f7():
    f, ax = grid(2, 2, 4.6, sharex=True)
    col5 = [NAVY, BRICK, SAGE, OCHRE, GREY]; ls5 = ["-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1))]
    for col, case in enumerate(("x12", "x34")):
        z = mech(case); m = [str(x) for x in z["modes"]]; d = z["d"]; i = m.index(INC[case])
        for b in sorted(m):
            n = m.index(b); q = int(b[1:])
            ax[0, col].plot(d, z["k"][:, n], color=col5[q], ls=ls5[q], label=lab(b))
            if n != i: ax[1, col].plot(d, np.abs(z["C"][:, i, n]), color=col5[q], ls=ls5[q])
        ax[1, col].set_xlabel("local depth $d/h$")
    ax[0, 0].set_ylabel("local $kh$"); ax[1, 0].set_ylabel(r"$|C_{\\mathrm{inc},n}|$")
    top_legend(f, ax[0, 1], 5); save(f, "fig07_local")

''' + s[a1:]
# geometry
rep('a.set_xlabel("$x_1/h$", labelpad=-8); a.set_ylabel("$x_3/h$", labelpad=-8); a.set_zlabel("$x_2/h$", labelpad=-8)',
    'a.set_xlabel("$x_1/h$", labelpad=-6); a.set_ylabel("$x_3/h$", labelpad=-10); a.set_yticks([]); a.set_zticks([-1, 0, 1, 2]); a.set_zlabel("$x_2/h$", labelpad=-8)')
rep('b.text(-4.8, -0.55, "PZT-4 layer,\\npoling at 45°")', 'b.text(-4.8, -0.35, "PZT-4 layer,\\npoled at 45°")')
rep('(-4.8, "incident mode"), (2.3, "transmitted modes")', '(-4.8, "incident mode"), (2.4, "transmitted")')
rep('(x0+1.9, -0.75), (x0, -0.75)', '(x0+1.9, -1.2), (x0, -1.2)'); rep('b.text(x0, -0.82, t', 'b.text(x0, -1.3, t')
rep('b.set_ylim(3.0, -1.25)', 'b.set_ylim(3.0, -1.6)')
open("make_figs.py", "w").write(s)
