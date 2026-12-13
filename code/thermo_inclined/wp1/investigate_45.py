"""WP1: the suspected branch switch at gamma = 45 deg, k~ = 1.0 (old scan_irregular / scan_gamma).
(a) adaptive multimode tracking in k~ from 0.5 to 1.25 at gamma = 45 deg (heat off, h = 1 um);
(b) tracking in gamma (0 -> 45 deg) at fixed k~ = 0.75 and 1.0, starting from Liu's fundamental
    Love mode, which is what the old gamma-continuation did;
(c) displacement profiles before, at and after the avoided crossing.
Writes out/investigate_45.txt, out/investigate_45_tracks.csv, fig_45_branches.png, fig_45_profiles.png."""
from common import *
from tracking import spectrum, link, track, UnresolvedLink
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
lines = []
P = lambda s: (lines.append(s), print(s, flush=True))
tL, tS = media(45); clim = c_limit(tS)
P(f"gamma = 45 deg, heat off, h = 1 um, limiting speed c_lim/cL = {clim/CL:.6f}")
kts = np.round(np.arange(0.50, 1.2501, 0.005), 6)
branches, steps, ks = track(kts, tL, tS, clim, min_step=1e-5, log=P)
P(f"(a) k~ 0.50 -> 1.25: {len(ks)} k~ points after adaptive refinement (start step 0.005); "
  f"{sum(not s['ok'] for s in steps)} steps unresolved at the minimum step; "
  f"min accepted MAC {min(s['minmac'] for s in steps):.4f}, max runner-up {max(s['runner'] for s in steps):.4f}")
# does the adiabatic order equal sorted order?
swaps = 0
for s in steps:
    swaps += sum(i != j for i, j in s["pairs"] if s["n0"] == s["n1"])
P(f"    links that change the sorted index (would mean a true crossing): {swaps}")
with open(os.path.join(OUT, "investigate_45_tracks.csv"), "w") as f:
    f.write("branch,k_tilde,c_over_cL,SH_integrated,SH_interface,layer_energy_fraction,smin\n")
    for b, br in enumerate(branches):
        for r in br:
            f.write(f"{b},{r.kt:.6f},{r.c.real/CL:.12f},{r.sh:.6f},{r.sh_iface:.6f},{r.layer:.6f},{r.info['smin']:.1e}\n")
for b, br in enumerate(branches):
    sel = [r for r in br if abs(r.kt - 0.75) < 1e-9 or abs(r.kt - 1.0) < 1e-9 or abs(r.kt - 0.5) < 1e-9 or abs(r.kt - 1.25) < 1e-9]
    P(f"  branch {b}: k~ {br[0].kt:.3f}-{br[-1].kt:.3f}; " + "; ".join(
        f"k~={r.kt:.2f}: c/cL={r.c.real/CL:.6f} SHint={r.sh:.3f} SHiface={r.sh_iface:.3f}" for r in sel))
# minimum separation between adiabatic neighbours = avoided-crossing gap
for b in range(len(branches) - 1):
    A = {round(r.kt, 6): r for r in branches[b]}; B = {round(r.kt, 6): r for r in branches[b + 1]}
    common = sorted(set(A) & set(B))
    if common:
        gaps = [(B[q].c.real - A[q].c.real) / CL for q in common]
        j = int(np.argmin(gaps))
        P(f"  branches {b},{b+1}: smallest separation {gaps[j]:.5f} cL at k~ = {common[j]:.4f} "
          f"(SH {A[common[j]].sh:.3f} / {B[common[j]].sh:.3f})")

# (b) gamma tracking at fixed k
P("(b) tracking in gamma from Liu's fundamental Love mode (gamma = 0) at fixed k~ (heat off)")
for kt in (0.75, 1.0):
    g = 0.0; dg = 2.5
    sp = spectrum(kt, *media(0), clim)
    cliu = roots_in_c(2*np.pi*kt, 0.5*CL, bulk_speed(T1.CoFe2O4)*0.99999, T1.PZT4, T1.CoFe2O4, elec="open0", mag="open0")[0]
    j = int(np.argmin([abs(r.c.real - cliu) for r in sp])); idx0 = j
    P(f"  k~={kt}: Liu mode 1 c/cL = {cliu/CL:.10f} = sorted root {j} of {len(sp)} at gamma 0 (SH {sp[j].sh:.3f})")
    path = [(0.0, sp[j])]
    while g < 45 - 1e-9:
        gn = min(g + dg, 45.0)
        spn = spectrum(kt, *media(gn), clim)
        pairs, ok, mn, ru, M = link(sp, spn)
        if not ok and dg > 0.01:
            dg /= 2; continue
        if not ok:      # never accept an ambiguous link at the minimum step (review item 2)
            raise UnresolvedLink(f"gamma tracking k~={kt}: unresolved link {g:.4f}->{gn:.4f} deg, min MAC {mn:.3f}, runner-up {ru:.3f}")
        jn = dict(pairs)[j]
        g, sp, j = gn, spn, jn; path.append((g, sp[j])); dg = min(2.5, dg * 2)
    P("    path: " + "; ".join(f"{gg:.2f}deg c/cL={r.c.real/CL:.6f} (root {sorted_i}, SH {r.sh:.3f})"
                              for gg, r, sorted_i in [(gg, r, None) for gg, r in path][::max(1, len(path)//8)]))
    end = path[-1][1]
    sp45 = spectrum(kt, *media(45), clim)
    jj = int(np.argmin([abs(r.c - end.c) for r in sp45]))
    P(f"    ends at gamma 45: c/cL = {end.c.real/CL:.10f} = sorted root {jj} (same sorted index as at gamma 0: {jj == idx0}); "
      f"integrated SH {end.sh:.3f}, interface SH {end.sh_iface:.3f}")

# figures
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
cmap = plt.get_cmap("viridis")
for b, br in enumerate(branches):
    kk = [r.kt for r in br]; cc = [r.c.real/CL for r in br]; sh = [r.sh for r in br]
    ax[0].plot(kk, cc, "-", color="0.7", lw=0.8)
    sc = ax[0].scatter(kk, cc, c=sh, cmap=cmap, vmin=0, vmax=1, s=6)
    ax[1].plot(kk, sh, "-", lw=1.2, label=f"branch {b}")
ax[0].axvline(0.75, ls=":", c="k"); ax[0].axvline(1.0, ls=":", c="k")
ax[0].set_xlabel("k~ = kh/2π"); ax[0].set_ylabel("c / c_sh(PZT-4)"); ax[0].set_title("γ = 45°, heat off: adiabatic branches", fontsize=9)
plt.colorbar(sc, ax=ax[0], label="SH kinetic-energy fraction (depth-integrated)")
ax[1].set_xlabel("k~"); ax[1].set_ylabel("SH kinetic-energy fraction (depth-integrated)"); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_45_branches.png"), dpi=150)
# profiles
fig, axs = plt.subplots(2, 3, figsize=(11, 6), sharey=True)
x = np.linspace(-H, 3*H, 400)
for col, kt in enumerate((0.75, 0.875, 1.0)):
    sp = spectrum(kt, tL, tS, clim)
    for row, j in enumerate((1, 2)):
        if j >= len(sp): continue
        r = sp[j]; f = r.mode.fields(x)
        a = axs[row, col]
        for q, lab in ((0, "|u1|"), (1, "|u2|"), (2, "|u3|")):
            a.plot(abs(f[q]), x/H, label=lab)
        a.axhline(0, c="k", lw=0.5); a.invert_yaxis()
        a.set_title(f"k~={kt}, root {j}: c/cL={r.c.real/CL:.4f}, SH={r.sh:.2f}", fontsize=8)
        if col == 0: a.set_ylabel("x2 / h")
axs[0, 0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_45_profiles.png"), dpi=150)
save("investigate_45.txt", lines)
