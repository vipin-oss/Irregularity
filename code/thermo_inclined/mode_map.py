"""All guided modes (heat coupling off, dT = 0) for gamma = 0, 30, 45 deg: local minima of |secular|
on the real c axis, refined with Muller, coloured by the SH fraction at the interface.
Writes mode_map.txt and fig_mode_map.png."""
import sys, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "../benchmark_liu2008")
from love_pe_pm import bulk_speed
import liu2008_table1 as T1
from materials import PZT4, CoFe2O4, tensors
from solver import secular, find_root, sh_fraction
import solver
h = 1e-6; cL = bulk_speed(T1.PZT4); law = dict(law="fourier")
kts = np.linspace(0.05, 2.0, 40)
cgrid = np.linspace(0.70, 1.20, 600) * cL
fig, axs = plt.subplots(1, 3, figsize=(14, 4.2), sharey=True)
lines = []
for ax, g in zip(axs, [0, 30, 45]):
    tL, tS = tensors(PZT4, np.radians(g), False), tensors(CoFe2O4, np.radians(g), False)
    pts = []
    for kt in kts:
        kh = 2*np.pi*kt
        solver._ROWS = None
        vals = []
        for c in cgrid:
            try:
                F, pS = secular(c + 0j, kh, h, tL, tS, law)
                ok = np.all(pS.imag > 1e-8)          # all half-space waves decay: trapped mode region
                vals.append(abs(F) if ok else np.nan)
            except np.linalg.LinAlgError:
                vals.append(np.nan)
        v = np.log(np.array(vals))
        for i in range(1, len(v) - 1):
            if np.isfinite(v[i-1:i+2]).all() and v[i] < v[i-1] and v[i] < v[i+1] and v[i] < min(v[i-1], v[i+1]) - 1.0:
                c = find_root(cgrid[i], kh, h, tL, tS, law)
                if abs(c.imag) < 1e-6 * abs(c) and abs(c.real - cgrid[i]) < 2 * (cgrid[1] - cgrid[0]):
                    f = sh_fraction(c, kh, h, tL, tS, law)
                    pts.append((kt, c.real / cL, f))
                    lines.append(f"gamma={g:2d} k~={kt:.3f} c/c_sh={c.real/cL:.6f} SH fraction={f:.3f}")
    pts = np.array(pts)
    sc = ax.scatter(pts[:, 0], pts[:, 1], c=pts[:, 2], cmap="viridis", vmin=0, vmax=1, s=10)
    ax.set_title(f"γ = {g}°  (heat off, ΔT = 0)", fontsize=9); ax.set_xlabel("k~ = kh/2π")
    print(f"gamma={g}: {len(pts)} roots", flush=True)
axs[0].set_ylabel("c / c_sh(PZT-4)")
fig.colorbar(sc, ax=axs, label="SH fraction |u3|²/|u|² at interface")
fig.savefig("fig_mode_map.png", dpi=150, bbox_inches="tight")
open("mode_map.txt", "w").write("\n".join(lines) + "\n")
