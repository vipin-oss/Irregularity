"""WP3: sensitivity of the dip scattering to the substrate truncation (PML strength, PML length/resolution,
substrate depth).  Data set PZT4_CLEVITE, gamma 45 deg, heat off, H0 = 0.3, s/lambda = 5.
Usage: python3 pml_study.py CASE  (CASE = x12 or x34) -> out/pml_study_CASE.txt
For each variant: trapped wavenumbers, power fractions of the incident mode of the WKB comparison
(transmitted/reflected into each trapped mode, radiated = rest) and the transmitted phase."""
import sys, time
from common3 import *
import fe2d as F
import run_scatter as RS
name = sys.argv[1]
b_inc, kt_inc, c_inc = RS.FREQ[name]; Om = 2 * np.pi * kt_inc * c_inc; H0 = 0.3; s = 5 / kt_inc
VAR = [("base (Ls 3, Lp 2, nP 4, beta 3)", {}),
       ("beta 0.75", dict(beta=0.75)), ("beta 1.5", dict(beta=1.5)), ("beta 6", dict(beta=6.0)), ("beta 12", dict(beta=12.0)),
       ("beta 6, nP 8", dict(beta=6.0, nP=8)), ("beta 12, nP 8", dict(beta=12.0, nP=8)), ("beta 12, nP 16", dict(beta=12.0, nP=16)),
       ("beta 3, nP 8", dict(nP=8)), ("Lp 4, nP 8, beta 3", dict(Lp=4.0, nP=8)), ("Lp 4, nP 8, beta 1.5", dict(Lp=4.0, nP=8, beta=1.5)),
       ("Lp 4, nP 16, beta 6", dict(Lp=4.0, nP=16, beta=6.0)),
       ("Ls 6, nS 12, beta 3", dict(Ls=6.0, nS=12)), ("Ls 6, nS 12, Lp 4, nP 16, beta 6", dict(Ls=6.0, nS=12, Lp=4.0, nP=16, beta=6.0))]
lines = []; P = lambda x: (lines.append(x), print(x, flush=True))
P(header("PZT4_CLEVITE", "gamma 45 deg, heat off, dT = 0"))
P(f"PML / truncation study: case {name} (Omega {Om:.6f}), H0 = {H0}, s/lambda = 5; incident = branch b{b_inc}")
for nm, ch in VAR:
    cfg = dict(RS.BASE); cfg.update(ch); mesh = RS.mesh_of(cfg); t0 = time.time()
    md = F.Modes(F.safe_matrices(mesh, RS.QM), Om); fp = RS.trapped(md); pr = md.pair(); bp = [pr[i] for i in fp]
    lab = {i: f"b{RS.label(md.k[i].real/(2*np.pi), Om/md.k[i].real)}" for i in fp}
    for i in fp: lab[pr[i]] = lab[i]
    inc = [i for i in fp if lab[i] == f"b{b_inc}"][0]
    out, info = F.scatter(F.Dip2D(mesh, RS.QM, H0, s, cfg["margin"], cfg["epu"]), md, Om, inc_left=[inc])
    T, R = RS.power_table(md, out[0], inc, fp, bp); rad = 1 - sum(T.values()) - sum(R.values())
    L = s + 2 * cfg["margin"]; ph = np.angle(out[0]["trans"][inc] / np.exp(1j * md.k[inc] * L))
    P(f"  {nm:36s} {info['ndof']:6d} dof {time.time()-t0:4.0f} s | T " + ", ".join(f"{lab[n]} {T[n]:.5f}" for n in fp)
      + f" | R max {max(R.values()):.1e} | radiated {rad:.5f} | phase {ph:+.5f}")
save3(f"pml_study_{name}.txt", lines)
