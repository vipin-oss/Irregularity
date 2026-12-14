"""WP4-F: independent solver (indep.py) versus the WP4 production solver.  -> out/independent.txt / .csv
The only inputs taken from the production side are the wavenumbers used to pick the same physical modes."""
import numpy as np, csv
from indep import Model, Ports, pick, solve as isolve
import core
from common4 import *

POINTS = [("x12", 0.0, 8.0), ("x12", 0.3, 5.0), ("x12", 0.3, 8.0), ("x12", 0.3, 14.0), ("x12", 0.3, 20.0),
          ("x34", 0.0, 8.0), ("x34", 0.1, 20.0), ("x34", 0.3, 5.0), ("x34", 0.3, 8.0), ("x34", 0.3, 14.0), ("x34", 0.3, 20.0)]
MESH = [("I-coarse", dict(hx=0.18, nl=4, ns=7, npml=5)), ("I-fine", dict(hx=0.12, nl=6, ns=10, npml=6))]

def main():
    import sys
    global POINTS
    tag = ""
    if len(sys.argv) > 1:                      # extra points: CASE H0 s/lambda ...  (written to independent_maxima.*)
        a = sys.argv[1:]; POINTS = [(c, float(h), float(x)) for c, h, x in zip(a[::3], a[1::3], a[2::3])]; tag = "_maxima"
    lines = [core.header("PZT4_CLEVITE", "independent verification; 'ref' = core.py on the fine WP3 vertical mesh")]
    rows = []; pbs = {}; ports = {}
    for case, H0, sl in POINTS:
        if case not in pbs: pbs[case] = core.Problem(case, core.FINE)
        pb = pbs[case]; o = core.solve(pb, H0, sl); m = o["modes"]; i = m.index(INC[case])
        kt = o["k"].real / (2 * np.pi)
        for name, kw in MESH:
            if (case, name) not in ports:
                M = Model(**kw); ports[(case, name)] = (M, Ports(M, pb.Om))
            M, pt = ports[(case, name)]
            q = isolve(M, pb.Om, H0, sl / pb.kt_ref, kt, pt=pt)
            dT = q["T"][i] - o["T"][i]
            # same-mode and partner phases (both referred to x1 = 0 with the respective solver's wavenumbers)
            dph = {x: np.angle(q["t"][i, j] / o["t"][i, j]) for j, x in enumerate(m) if o["T"][i, j] > 0.01}
            lines.append(f"{case} H0 {H0} s/l {sl:g} {name} ({q['ndof']} dof): max |k - k_ref|/(2 pi) {np.abs(q['k']/(2*np.pi)-kt).max():.1e}")
            for j, x in enumerate(m):
                lines.append(f"    {x}: T ref {o['T'][i, j]:.5f}  indep {q['T'][i, j]:.5f}  diff {dT[j]:+.1e}"
                             + (f"  phase diff {dph[x]:+.1e} rad" if x in dph else ""))
                rows.append([case, H0, sl, name, x, o["T"][i, j], q["T"][i, j], dph.get(x, "")])
            lines.append(f"    reflected ref {o['R'][i].sum():.1e} indep {q['R'][i].sum():.1e}; radiated ref {o['rad'][i]:.5f} indep {q['rad'][i]:.5f}")
            print("\n".join(lines[-len(m) - 2:]), flush=True)
            open(core.OUT + f"/independent{tag}.txt", "w").write("\n".join(lines) + "\n")
    with open(core.OUT + f"/independent{tag}.csv", "w") as f:
        f.write("# " + core.header("PZT4_CLEVITE") + "\n"); w = csv.writer(f)
        w.writerow("case H0 s_over_lambda indep_mesh outgoing T_ref T_indep phase_diff".split()); w.writerows(rows)

if __name__ == "__main__":
    main()
