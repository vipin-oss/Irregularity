"""Extended frequency-width map for x34 set A including long dips (s/lambda0 20-100)."""
from pcommon import *
rs = np.round(np.arange(0.88, 0.9601, 0.01), 3); ss = np.arange(20.0, 100.01, 2.0)
p = os.path.join(DATA, "map_x34_CLEVITE_long.npz")
T = np.full((len(rs), len(ss)), np.nan)
if os.path.exists(p): T = np.load(p)["T"]
for i, r in enumerate(rs):
    if not np.isnan(T[i]).any(): continue
    a = At("CLEVITE", "x34", r); T[i] = [a.T(x) for x in ss]
    np.savez(p, r=rs, s=ss, T=T); print(r, np.nanmax(T[i]), ss[np.nanargmax(T[i])], flush=True)
