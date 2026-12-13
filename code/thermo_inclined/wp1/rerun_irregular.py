"""WP1 rerun of ../scan_irregular.py with solver_v2 (old: ../scan_irregular.txt).
Same profile, nodes and definitions, plus: convergence/residual/decay checks at every node, the
EXCESS attenuation over the dip relative to the flat guide, the sorted index of the flat root, and
the smallest MAC between neighbouring local modes along the dip (an adiabaticity indicator: a low
value means the local mode changes character inside the dip, so single-mode WKB is doubtful).
Usage: python3 rerun_irregular.py GAMMA DT  -> out/rerun_irregular_gGAMMA_dTDT.txt"""
import sys, re
from common import *
from tracking import spectrum, track_gamma
g, dT = float(sys.argv[1]), float(sys.argv[2])
LS = dict(law="LS", tau0=1e-12); lines = []
P = lambda s: (lines.append(s), print(s, flush=True))
old = open(os.path.join(HERE, "..", "scan_irregular.txt")).read().splitlines()
clim = c_limit(media(0)[1])
tL, tS = media(g, True, dT)
t, w = np.polynomial.legendre.leggauss(21)
order = np.argsort(np.abs(t))[::-1]
for kt in (0.2, 0.3, 0.5, 0.75, 1.0):
    s0 = media(0, False, dT)[0]["s0"]
    cliu = roots_in_c(2*np.pi*kt, 0.5*CL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0", sigma0_L=s0)[0]
    path, mm, _ = track_gamma(kt, cliu, [0.0, g] if g else [0.0], clim, dT=dT)
    r = path[g]
    sp = spectrum(kt, *media(g, False, dT), clim); ri = int(np.argmin([abs(q.c - r.c) for q in sp]))
    k0 = 2*np.pi*kt/H
    c, ic = S2.solve_c(r.c, k0, H, tL, tS, LS)
    om = (k0*c).real
    kf, ikf = S2.solve_k(k0 + 0j, om, H, tL, tS, LS)
    for ratio in (0.0, 0.1, 0.2, 0.3):
        ks = np.zeros(21, complex); kprev = kf; ok = True; modes = [None]*21; worst = 0.0
        for i in order:
            Hl = H + ratio*H*(1 - t[i]**2)
            kprev, inf = S2.solve_k(kprev, om, Hl, tL, tS, LS)
            ok &= S2.accept(inf); worst = max(worst, inf["smin"])
            ks[i] = kprev; modes[i] = S2.Mode(inf["system"])
        minmac = min(S2.mac(modes[order[j]], modes[order[j+1]]) for j in range(20))
        mk = np.sum(w*ks)/2
        ceff = om/mk.real
        o = [l for l in old if l.startswith(f"gamma={int(g):2d} dT={int(dT):3d} k~={kt:.2f} H0/h={ratio:.1f}")]
        oc = float(re.search(r"c_eff/c_sh=(\S+)", o[0]).group(1)) if o else np.nan
        P(f"gamma={g:g} dT={dT:g} k~={kt:.2f} H0/h={ratio:.1f}: c_eff/cL {ceff/CL:.8f} (old {oc:.8f}, diff {ceff/CL-oc:+.1e}) "
          f"<Im k>h {mk.imag*H:+.3e}  excess (<Im k>-Im k_flat)h {(mk.imag-kf.imag)*H:+.3e}  "
          f"flat root = sorted {ri} of {len(sp)} (SHint {r.sh:.3f})  min MAC along dip {minmac:.4f}  all nodes ok {ok} (max smin {worst:.0e})")
save(f"rerun_irregular_g{g:g}_dT{dT:g}.txt", lines)
