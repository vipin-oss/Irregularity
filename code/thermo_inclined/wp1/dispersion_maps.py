"""WP1: full trapped-mode dispersion maps for gamma = 0, 15, 30, 45 deg (heat off, dT = 0, h = 1 um),
k~ = 0.05 ... 2.0, adaptive multimode tracking, coloured by the SH kinetic-energy fraction (depth-integrated).
Usage: python3 dispersion_maps.py GAMMA  -> out/map_gGAMMA.csv, out/map_gGAMMA.txt
       python3 dispersion_maps.py plot   -> fig_dispersion_maps.png"""
import sys
from common import *
if sys.argv[1] == "plot":
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5), sharex=True, sharey=True)
    for a, g in zip(axs.flat, (0, 15, 30, 45)):
        d = np.genfromtxt(os.path.join(OUT, f"map_g{g}.csv"), delimiter=",", names=True)
        for b in np.unique(d["branch"]):
            s = d["branch"] == b
            a.plot(d["k_tilde"][s], d["c_over_cL"][s], "-", c="0.75", lw=0.7, zorder=1)
        sc = a.scatter(d["k_tilde"], d["c_over_cL"], c=d["SH_integrated"], cmap="viridis", vmin=0, vmax=1, s=4, zorder=2)
        a.axhline(d["c_lim"][0], ls="--", c="k", lw=0.6)
        a.set_title(f"γ = {g}°", fontsize=10)
    for a in axs[1]: a.set_xlabel("k~ = kh/2π")
    for a in axs[:, 0]: a.set_ylabel("c / c_sh(PZT-4)")
    fig.colorbar(sc, ax=axs, label="SH kinetic-energy fraction, depth-integrated (1 = pure SH)", shrink=0.8)
    fig.suptitle("Trapped modes, PZT-4 on CoFe2O4, heat off, ΔT = 0 (dashed: substrate limiting speed)", fontsize=10)
    fig.savefig(os.path.join(HERE, "fig_dispersion_maps.png"), dpi=150)
    sys.exit()
from tracking import track
g = float(sys.argv[1]); lines = []
P = lambda s: (lines.append(s), print(s, flush=True))
tL, tS = media(g); clim = c_limit(tS)
kts = np.round(np.arange(0.05, 2.0001, 0.025), 6)
br, steps, ks = track(kts, tL, tS, clim, min_step=1e-5, log=P)
P(f"gamma={g:g}: {len(ks)} k~ points (start step 0.025, adaptive), {len(br)} branches, "
  f"{sum(not s['ok'] for s in steps)} unresolved steps, min accepted MAC {min(s['minmac'] for s in steps):.4f}, "
  f"max runner-up {max(s['runner'] for s in steps):.4f}, max smin {max(r.info['smin'] for b in br for r in b):.1e}")
cross = sum(i != j for s in steps if s["n0"] == s["n1"] for i, j in s["pairs"])
P(f"  links that change sorted index (true crossings): {cross}")
with open(os.path.join(OUT, f"map_g{g:g}.csv"), "w") as f:
    f.write("branch,k_tilde,c_over_cL,SH_integrated,SH_interface,layer_energy_fraction,smin,c_lim\n")
    for b, B in enumerate(br):
        for r in B:
            f.write(f"{b},{r.kt:.6f},{r.c.real/CL:.12f},{r.sh:.6f},{r.sh_iface:.6f},{r.layer:.6f},{r.info['smin']:.1e},{clim/CL:.8f}\n")
for b, B in enumerate(br):
    P(f"  branch {b}: k~ {B[0].kt:.3f}-{B[-1].kt:.3f}, c/cL {B[0].c.real/CL:.4f}->{B[-1].c.real/CL:.4f}, "
      f"SH {B[0].sh:.2f}->{B[-1].sh:.2f} (min {min(r.sh for r in B):.2f}, max {max(r.sh for r in B):.2f})")
save(f"map_g{g:g}.txt", lines)
