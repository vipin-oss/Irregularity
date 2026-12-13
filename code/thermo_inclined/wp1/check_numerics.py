"""WP1 numerics: (1) error floor of the root solver vs the size of the heat effect;
(2) substrate decay test Im(k p) > 0 vs the old Im(p) > 0 for complex k;
(3) temporal vs spatial attenuation and the conversion k_I = -omega_I / v_g.
Writes out/check_numerics.txt."""
from common import *
import solver as S1
lines = []
P = lambda s: (lines.append(s), print(s, flush=True))
LAWS = [dict(law="fourier"), dict(law="LS", tau0=1e-12), dict(law="DPL", tauq=1e-12, tauT=0.5e-12),
        dict(law="MGT", tau=1e-12, kstar_ratio=1e11)]
CASES = [(0, 1.0, 1.0169827868), (45, 1.0, 0.9426930341), (45, 1.0, 0.9881502491)]
HS = [1e-3, 1e-6, 1e-7, 1e-8]

P("1. Error floor.  Same root solved with variants: QZ vs explicit inverse, 3 random P matrices,")
P("   referencing threshold 3/5/8, Muller start spacing 1e-5/1e-7/1e-9.  Spread = max |c_i - c_ref|/|c|.")
P("   Compared with the heat-coupling shift |c_on - c_off|/|c| (Fourier) and |Im c|/|c|.")
for g, kt, cg in CASES:
    k_ = 2*np.pi*kt
    for h in HS:
        k = k_/h
        toff, _ = media(g), None
        c_off, i_off = S2.solve_c(cg*CL + 0j, k, h, *media(g), FOURIER)
        tL, tS = media(g, True)
        ref, info = S2.solve_c(c_off, k, h, tL, tS, FOURIER)
        var = []
        for method in ("qz", "inv"):
            for seed in (1, 2, 3):
                Pm = np.random.default_rng(seed); Pm = Pm.standard_normal((12, 6)) + 1j*Pm.standard_normal((12, 6))
                for th in (3.0, 5.0, 8.0):
                    for rel in (1e-5, 1e-7, 1e-9):
                        c, inf = S2.solve_c(c_off, k, h, tL, tS, FOURIER, rel=rel, method=method, P=Pm, thresh=th)
                        var.append((abs(c - ref)/abs(ref), abs(c.imag - ref.imag)/abs(ref), inf["converged"], inf["smin"]))
        old = S1.find_root(c_off, k_, h, tL, tS, FOURIER)
        spread = max(v[0] for v in var); spread_im = max(v[1] for v in var)
        P(f"  gamma={g:2d} k~={kt} c/cL={ref.real/CL:.10f} h={h:.0e}: spread Re {spread:.1e}, Im {spread_im:.1e} "
          f"(all converged {all(v[2] for v in var)}, max smin {max(v[3] for v in var):.0e}); "
          f"heat shift Re {abs(ref.real - c_off.real)/abs(ref):.2e}, |Im c|/c {abs(ref.imag)/abs(ref):.2e}; "
          f"old solver - new {abs(old - ref)/abs(ref):.1e}")

P("")
P("2. Substrate decay test for complex k (fixed real omega).  New: Im(k p) > 0; old: Im(p) > 0.")
P("   For each spatial root: number of decaying waves, smallest margin h*Im(k p) of the chosen six,")
P("   largest h*Im(k p) of the rejected six, and whether the old rule would pick a different set.")
def decay_compare(S):
    return None
for g, kt, cg in CASES:
    for h in (1e-6, 1e-8):
        k0 = 2*np.pi*kt/h
        tL, tS = media(g, True)
        c, _ = S2.solve_c(cg*CL + 0j, k0, h, tL, tS, dict(law="LS", tau0=1e-12))
        om = (k0*c).real
        kk, inf = S2.solve_k(k0 + 0j, om, h, tL, tS, dict(law="LS", tau0=1e-12))
        F, G = S1.heat_factors(dict(law="LS", tau0=1e-12), om)
        pS, _, _ = S2.partial_waves(tS, om, kk, F, G)
        new = set(np.argsort(-(kk*pS).imag)[:6]); old = set(np.argsort(-pS.imag)[:6])
        P(f"  gamma={g:2d} k~={kt} h={h:.0e}: Im k/Re k = {kk.imag/kk.real:+.2e}, n_decay {inf['n_decay']}, "
          f"margin {inf['decay_margin']:.3f}, rejected max {inf['reject_max']:.3f}, same set as old rule: {new == old}")
# a case near the limiting speed, with exaggerated damping, where the two rules can differ
P("  Stress test near the limiting speed: c = 0.9999 c_lim, k = k_r (1 + i eta):")
tL, tS = media(45, True); clim = c_limit(media(45)[1])
for eta in (1e-7, 1e-4, 1e-2):
    k = (2*np.pi/H)*(1 + 1j*eta); om = (2*np.pi/H)*0.9999*clim
    pS, _, _ = S2.partial_waves(tS, om, k, 1.0, 1.0)
    pe = pS[np.abs(pS) < 50]; ke = k*pe
    nnew = np.sum(ke.imag > 0); nold = np.sum(pe.imag > 0)
    P(f"    eta={eta:.0e}: elastic waves with Im(kp)>0: {nnew}, with Im(p)>0: {nold}; smallest |Im p| = {np.min(abs(pe.imag)):.2e}")

P("")
P("3. Temporal vs spatial attenuation (gamma 45, k~ = 1, mode at c/cL ~ 0.9427 and 0.9882).")
P("   temporal: real k, omega_I = k Im c.  spatial: real omega = Re(k c), solve for complex k.")
P("   v_g from the heat-off branch (central difference).  Check k_I against -omega_I/v_g and -omega_I/c.")
for g, kt, cg in CASES[1:]:
    for h in HS:
        k = 2*np.pi*kt/h
        c_off, _ = S2.solve_c(cg*CL + 0j, k, h, *media(g), FOURIER)
        dk = 1e-5*k
        cp, _ = S2.solve_c(c_off, k + dk, h, *media(g), FOURIER); cm, _ = S2.solve_c(c_off, k - dk, h, *media(g), FOURIER)
        vg = (((k + dk)*cp - (k - dk)*cm)/(2*dk)).real
        row = []
        for L in LAWS:
            c, _ = S2.solve_c(c_off, k, h, *media(g, True), L)
            wI = k*c.imag; om = (k*c).real
            kk, inf = S2.solve_k(k + 0j, om, h, *media(g, True), L)
            row.append(f"{L['law']}: wI/w {wI/om:+.3e} kI/k {kk.imag/kk.real:+.3e} "
                       f"[kI/(-wI/vg) {kk.imag/(-wI/vg):.6f}, kI/(-wI/c) {kk.imag/(-wI/c_off.real):.4f}]")
        P(f"  c/cL={c_off.real/CL:.6f} h={h:.0e} vg/c={vg/c_off.real:.4f} | " + " | ".join(row))
save("check_numerics.txt", lines)
