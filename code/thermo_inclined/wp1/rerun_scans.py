"""WP1 reruns of the earlier scans with solver_v2 and MAC-tracked branches.
  python3 rerun_scans.py gamma      -> out/rerun_scan_gamma.txt     (old: ../scan_gamma.txt)
  python3 rerun_scans.py laws       -> out/rerun_compare_laws.txt   (old: ../compare_laws.txt)
  python3 rerun_scans.py dT         -> out/rerun_scan_dT.txt        (old: ../scan_dT.txt)
Branches are followed in gamma from Liu's fundamental Love mode with the heat coupling off (the
branch is a property of the conservative spectrum); the heat-on root is then solved from it.
Both attenuations are given: temporal omega_I/omega at real k, spatial k_I/k at real omega."""
import sys, re
from common import *
from tracking import spectrum, track_gamma
which = sys.argv[1]; lines = []
P = lambda s: (lines.append(s), print(s, flush=True))
clim = c_limit(media(0)[1])
def liu(kt, s0=0.0):
    return roots_in_c(2*np.pi*kt, 0.5*CL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4,
                      elec="open0", mag="open0", sigma0_L=s0)[0]
def heat_on(r, g, h, model, dT=0.0):
    k = 2*np.pi*r.kt/h
    tL, tS = media(g, True, dT)
    c, info = S2.solve_c(r.c, k, h, tL, tS, model)
    om = (k*c).real
    kk, ik = S2.solve_k(k + 0j, om, h, tL, tS, model)
    ok = S2.accept(info) and S2.accept(ik)
    return c, kk, ok, S2.Mode(info["system"]).sh_fraction()

if which == "gamma":
    old = open(os.path.join(HERE, "..", "scan_gamma.txt")).read().splitlines()
    P("Rerun of scan_gamma (Liu mode 1 vs gamma, Fourier).  'old' = value in ../scan_gamma.txt.")
    for kt in (0.3, 1.0):
        path, mm, _ = track_gamma(kt, liu(kt), list(np.arange(0, 46, 5.0)), clim)
        P(f"k~={kt}: gamma tracking min MAC {mm:.3f}")
        for h in (1e-3, 1e-6, 1e-8):
            for g in sorted(path):
                r = path[g]; c, kk, ok, sh = heat_on(r, g, h, FOURIER)
                o = [l for l in old if l.startswith(f"k~={kt} h={h:.0e} gamma={g:2.0f}")]
                oc = float(re.search(r"Fourier (\S+)", o[0]).group(1)) if o else np.nan
                P(f"  k~={kt} h={h:.0e} gamma={g:2.0f}: off {r.c.real/CL:.10f} on {c.real/CL:.10f} (old {oc:.10f}, diff {c.real/CL-oc:+.1e}) "
                  f"dRe/c {(c.real-r.c.real)/r.c.real:+.2e} wI/w {c.imag/c.real:+.2e} kI/k {kk.imag/kk.real:+.2e} "
                  f"SHint {r.sh:.3f} SHiface {r.sh_iface:.3f} ok {ok}")
    save("rerun_scan_gamma.txt", lines)

if which == "laws":
    LAWS = [dict(law="fourier"), dict(law="LS", tau0=1e-12), dict(law="DPL", tauq=1e-12, tauT=0.5e-12),
            dict(law="MGT", tau=1e-12, kstar_ratio=1e11)]
    P("Rerun of compare_laws: gamma 45, k~ 1, BOTH adiabatic branches next to the avoided crossing.")
    P("Old file used only c/cL = 0.98815 (adiabatic root 2) and reported Im c/Re c (temporal).")
    sp = spectrum(1.0, *media(45), clim)
    for j in (1, 2):
        r = sp[j]
        P(f" root {j}: heat-off c/cL = {r.c.real/CL:.10f}, integrated SH {r.sh:.3f}, interface SH {r.sh_iface:.3f}")
        for h in (1e-3, 1e-6, 1e-7, 1e-8, 1e-9):
            row = []
            for L in LAWS:
                c, kk, ok, _ = heat_on(r, 45, h, L)
                row.append(f"{L['law']}: dRe/c {(c.real-r.c.real)/r.c.real:+.3e} wI/w {c.imag/c.real:+.3e} kI/k {kk.imag/kk.real:+.3e}{'' if ok else ' (NOT ACCEPTED)'}")
            P(f"  h={h:.0e} | " + " | ".join(row))
    save("rerun_compare_laws.txt", lines)

if which == "dT":
    old = open(os.path.join(HERE, "..", "scan_dT.txt")).read().splitlines()
    P("Rerun of scan_dT (LS tau0 1 ps, h = 1 um), branch tracked in gamma by MAC from Liu mode 1 at each dT.")
    LS = dict(law="LS", tau0=1e-12)
    for dT in (0, 100):
        for kt in (0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0):
            s0 = media(0, False, dT)[0]["s0"]
            path, mm, jend = track_gamma(kt, liu(kt, s0), [0.0, 30.0, 45.0], clim, dT=dT)
            for g in (0.0, 30.0, 45.0):
                r = path[g]; c, kk, ok, sh = heat_on(r, g, H, LS, dT)
                o = [l for l in old if l.startswith(f"dT={dT:3d} k~={kt:.2f} gamma={g:4.1f}")]
                oc = float(re.search(r"c/c_sh=(\S+)", o[0]).group(1)) if o else np.nan
                osh = float(re.search(r"SH fraction=(\S+)", o[0]).group(1)) if o else np.nan
                sp = spectrum(kt, *media(g, False, dT), clim)
                ri = int(np.argmin([abs(q.c - r.c) for q in sp]))
                P(f"dT={dT:3d} k~={kt:.2f} gamma={g:4.1f}: c/cL {c.real/CL:.8f} (old {oc:.8f}, {'SAME' if abs(c.real/CL-oc)<2e-8 else 'DIFFERENT'}) "
                  f"wI/w {c.imag/c.real:+.2e} kI/k {kk.imag/kk.real:+.2e} SHint {r.sh:.3f} SHiface {r.sh_iface:.3f} (old {osh:.3f}) "
                  f"sorted root {ri} of {len(sp)}, min MAC {mm:.3f} ok {ok}")
    save("rerun_scan_dT.txt", lines)
