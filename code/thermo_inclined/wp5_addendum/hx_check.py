"""effect of the coarse x1 mesh used for long dips (s > 25 h).  -> out/hx_check.txt"""
from static import *
s = 24.0; xx = np.linspace(-s/2-3, s/2+3, 1201)
a, b = Static(0.3, s, hx=0.5), Static(0.3, s, hx=1.5)
d = a.depth(xx); s0 = a.s0/C0; lines = []
for name, lay, y in (("layer mid-thickness", True, -1+0.5*(1+d)), ("layer at interface", True, d-1e-9), ("substrate at interface", False, d+1e-9)):
    e = max(np.abs(u-v).max() for u, v in zip(a.stress(xx, y, lay), b.stress(xx, y, lay)))/s0
    lines.append(f"s/h {s}: hx 1.5 vs 0.5, {name}: max stress difference /s0 {e:.1e}"); print(lines[-1])
open(os.path.join(ADIR, "out", "hx_check.txt"), "w").write("\n".join(lines)+"\n")
