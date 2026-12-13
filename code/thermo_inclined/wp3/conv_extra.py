"""WP3: p- and h-refinement check of the dip S-matrix at the two other test frequencies (liu10, x34),
H0 = 0.3, s/lambda = 5, all trapped modes incident.  Usage: python3 conv_extra.py CASE -> out/conv_extra_CASE.txt"""
import sys, time
from common3 import *
import fe2d as F
import run_scatter as RS
name = sys.argv[1]; b, kt, c = RS.FREQ[name]; Om = 2*np.pi*kt*c; s = 5/kt; H0 = 0.3
lines = []; P = lambda x: (lines.append(x), print(x, flush=True))
P(header("PZT4_CLEVITE", "gamma 45 deg, heat off, dT = 0"))
P(f"refinement check: case {name} (Omega {Om:.6f}), H0 = {H0}, s/lambda = 5; max change of power fractions / phases vs base, per incident mode")
ref = None
for nm, ch in (("base p 6, 2 el/unit", {}), ("p 8", dict(p=8)), ("3 el/unit", dict(epu=3.0)), ("p 8, 3 el/unit", dict(p=8, epu=3.0))):
    cfg = dict(RS.BASE); cfg.update(ch); mesh = RS.mesh_of(cfg); t0 = time.time()
    md = F.Modes(F.safe_matrices(mesh, RS.QM), Om); fp = RS.trapped(md); pr = md.pair(); bp = [pr[i] for i in fp]
    lab = [f"b{RS.label(md.k[i].real/(2*np.pi), Om/md.k[i].real)}" for i in fp]
    out, info = F.scatter(F.Dip2D(mesh, RS.QM, H0, s, cfg["margin"], cfg["epu"]), md, Om, inc_left=fp)
    L = s + 2*cfg["margin"]; v = {}
    for a, m in enumerate(fp):
        T, R = RS.power_table(md, out[a], m, fp, bp)
        v[lab[a]] = (np.array(list(T.values()) + list(R.values())), np.angle(out[a]["trans"][m]/np.exp(1j*md.k[m]*L)))
    if ref is None: ref = v
    P(f"  {nm:22s} {info['ndof']:6d} dof {time.time()-t0:4.0f} s | " + "; ".join(
        f"inc {l}: dP {np.abs(v[l][0]-ref[l][0]).max():.1e}, dphase {abs(np.angle(np.exp(1j*(v[l][1]-ref[l][1])))):.1e}" for l in lab))
save3(f"conv_extra_{name}.txt", lines)
