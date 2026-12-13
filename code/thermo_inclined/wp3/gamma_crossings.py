"""WP3 part A (PZT4_CLEVITE, heat off, h = 1 um).
A1. Continuation in gamma (0 -> 45 deg) of Liu's fundamental Love mode at fixed k~ = 0.75 and 1.0.
    Every gamma step links the full trapped spectrum by MAC (Hungarian assignment); an ambiguous link is
    never accepted (step halved down to 0.01 deg, then UnresolvedLink).  The SH fraction is only reported.
A2. Avoided crossings near k~ = 0.925 (branches 1,2) and 1.135 (branches 3,4): fine adaptive tracking,
    minimum separation, character exchange (cross-MAC before/after), SH / layer fractions, profiles.
Writes out/gamma_crossings.txt, out/crossings_tracks.csv, fig_A_crossings.png, fig_A_profiles.png."""
from common3 import *
from tracking import spectrum, link, track, UnresolvedLink
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
DS = "PZT4_CLEVITE"
lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
P(header(DS, "heat off, h = 1 um, dT = 0"))
tL, tS = media3(45, DS); clim = c_limit(tS)
P(f"c_lim/cL at gamma 45 = {clim/CL:.6f}")

P("A1. gamma continuation of Liu's fundamental Love mode")
gpaths = {}
for kt in (0.75, 1.0):
    g, dg = 0.0, 2.5
    sp = spectrum(kt, *media3(0, DS), clim)
    cliu = roots_in_c(2*np.pi*kt, 0.5*CL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0")[0]
    j = int(np.argmin([abs(r.c.real - cliu) for r in sp])); j0 = j
    P(f"  k~={kt}: Liu (closed form, Table 1 data) c/cL = {cliu/CL:.10f}; PZT4_CLEVITE root {j} of {len(sp)} at gamma 0: "
      f"{sp[j].c.real/CL:.10f} (rel. diff {abs(sp[j].c.real-cliu)/cliu:.1e}, SH {sp[j].sh:.3f})")
    path = [(0.0, sp[j], j, 1.0, 0.0)]; nhalf = 0
    while g < 45 - 1e-9:
        gn = min(g + dg, 45.0)
        spn = spectrum(kt, *media3(gn, DS), clim)
        pairs, ok, mn, ru, M = link(sp, spn)
        if not ok and dg > 0.01:
            dg /= 2; nhalf += 1; continue
        if not ok:
            raise UnresolvedLink(f"gamma tracking k~={kt}: {g:.4f}->{gn:.4f} deg, min MAC {mn:.3f}, runner-up {ru:.3f}")
        jn = dict(pairs)[j]
        path.append((gn, spn[jn], jn, M[j, jn], max(np.delete(M[j], jn).max(initial=0), np.delete(M[:, jn], j).max(initial=0))))
        g, sp, j = gn, spn, jn; dg = min(2.5, dg * 2)
    gpaths[kt] = path
    P(f"    {len(path)-1} gamma steps, {nhalf} halvings, min MAC on the followed mode {min(p[3] for p in path[1:]):.4f}, "
      f"max runner-up {max(p[4] for p in path[1:]):.4f}")
    for gg, r, jj, mac, ru in path:
        if abs(gg/5 - round(gg/5)) < 1e-9 or gg == 45:
            P(f"      gamma {gg:5.2f}: c/cL {r.c.real/CL:.8f}, sorted root {jj}, SH {r.sh:.3f}, layer {r.layer:.3f}")
    end = path[-1][1]
    P(f"    -> at 45 deg Liu's mode is sorted root {path[-1][2]} (sorted root {j0} at 0 deg): c/cL = {end.c.real/CL:.10f}, "
      f"SH {end.sh:.3f}, interface SH {end.sh_iface:.3f}")

P("A2. avoided crossings at gamma 45")
cross = {}
for (a, b), (k0, k1, step) in {(1, 2): (0.85, 1.00, 0.0025), (3, 4): (1.05, 1.22, 0.0025)}.items():
    kts = np.round(np.arange(k0, k1 + 1e-9, step), 6)
    br, steps, ks = track(kts, tL, tS, clim, min_step=1e-5, log=None)
    nl = [len(x) for x in br]
    P(f"  window k~ {k0}-{k1} (start step {step}): {len(ks)} points, {len(br)} branches, min accepted MAC "
      f"{min(s['minmac'] for s in steps):.4f}, max runner-up {max(s['runner'] for s in steps):.4f}")
    # branches present over the whole window, sorted by speed at the start
    full = [x for x in br if abs(x[0].kt - k0) < 1e-9 and abs(x[-1].kt - k1) < 1e-9]
    full.sort(key=lambda x: x[0].c.real)
    # identify the two branches by global index: count all branches below in the full spectrum at k0
    sp0 = spectrum(k0, tL, tS, clim)
    idx = {i: int(np.argmin([abs(r.c - x[0].c) for r in sp0])) for i, x in enumerate(full)}
    ia = [i for i in idx if idx[i] == a][0]; ib = [i for i in idx if idx[i] == b][0]
    A = {round(r.kt, 6): r for r in full[ia]}; B = {round(r.kt, 6): r for r in full[ib]}
    q = sorted(set(A) & set(B)); gaps = np.array([(B[x].c.real - A[x].c.real)/CL for x in q])
    jm = int(np.argmin(gaps)); kmin = q[jm]
    # refine the minimum with a parabola through the three nearest points
    if 0 < jm < len(q) - 1:
        xx = np.array(q[jm-1:jm+2]); yy = gaps[jm-1:jm+2]; cf = np.polyfit(xx, yy, 2)
        kv = -cf[1]/(2*cf[0]); gv = np.polyval(cf, kv)
    else:
        kv, gv = kmin, gaps[jm]
    P(f"  branches {a},{b}: min separation on grid {gaps[jm]:.6f} cL at k~ = {kmin:.5f}; parabolic estimate {gv:.6f} cL at k~ = {kv:.5f}")
    ka, kb = q[0], q[-1]
    m_ab = S2.mac(A[ka].mode, B[kb].mode); m_ba = S2.mac(B[ka].mode, A[kb].mode)
    m_aa = S2.mac(A[ka].mode, A[kb].mode); m_bb = S2.mac(B[ka].mode, B[kb].mode)
    P(f"    character exchange across the window: MAC(lower@{ka}, upper@{kb}) = {m_ab:.3f}, MAC(upper@{ka}, lower@{kb}) = {m_ba:.3f}; "
      f"same-branch MAC lower {m_aa:.3f}, upper {m_bb:.3f}")
    for x in (ka, q[max(jm-8, 0)], kmin, q[min(jm+8, len(q)-1)], kb):
        P(f"    k~={x:.4f}: lower c/cL {A[x].c.real/CL:.6f} SH {A[x].sh:.3f} layer {A[x].layer:.3f} | "
          f"upper c/cL {B[x].c.real/CL:.6f} SH {B[x].sh:.3f} layer {B[x].layer:.3f}")
    cross[(a, b)] = (q, A, B, kmin)
with open(os.path.join(OUT3, "crossings_tracks.csv"), "w") as f:
    f.write("# " + header(DS) + "\ncrossing,branch,k_tilde,c_over_cL,SH_integrated,layer_fraction\n")
    for (a, b), (q, A, B, _) in cross.items():
        for x in q:
            f.write(f"{a}-{b},{a},{x:.6f},{A[x].c.real/CL:.12f},{A[x].sh:.6f},{A[x].layer:.6f}\n")
            f.write(f"{a}-{b},{b},{x:.6f},{B[x].c.real/CL:.12f},{B[x].sh:.6f},{B[x].layer:.6f}\n")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for n, ((a, b), (q, A, B, km)) in enumerate(cross.items()):
    for D, lab in ((A, f"branch {a}"), (B, f"branch {b}")):
        sc = ax[n].scatter(q, [D[x].c.real/CL for x in q], c=[D[x].sh for x in q], vmin=0, vmax=1, s=6, cmap="viridis")
    ax[n].axvline(km, ls=":", c="k"); ax[n].set_xlabel("k~ = kh/2π"); ax[n].set_ylabel("c / cL")
    ax[n].set_title(f"{DS}, γ = 45°: branches {a},{b}", fontsize=9)
plt.colorbar(sc, ax=ax[1], label="SH kinetic-energy fraction")
fig.tight_layout(); fig.savefig(os.path.join(HERE3, "fig_A_crossings.png"), dpi=150)
fig, axs = plt.subplots(2, 3, figsize=(11, 6), sharey=True); x2 = np.linspace(-H, 3*H, 400)
(q, A, B, km) = cross[(1, 2)]
for col, kk in enumerate((q[0], km, q[-1])):
    for row, (D, nm) in enumerate(((A, "lower"), (B, "upper"))):
        r = D[kk]; f = r.mode.fields(x2); a_ = axs[row, col]
        for i_, lab in ((0, "|u1|"), (1, "|u2|"), (2, "|u3|")):
            a_.plot(abs(f[i_]), x2/H, label=lab)
        a_.axhline(0, c="k", lw=0.5); a_.invert_yaxis()
        a_.set_title(f"{DS} k~={kk:.3f} {nm}: c/cL={r.c.real/CL:.4f} SH={r.sh:.2f}", fontsize=7)
axs[0, 0].legend(fontsize=7); axs[0, 0].set_ylabel("x2 / h"); axs[1, 0].set_ylabel("x2 / h")
fig.tight_layout(); fig.savefig(os.path.join(HERE3, "fig_A_profiles.png"), dpi=150)
save3("gamma_crossings.txt", lines)
