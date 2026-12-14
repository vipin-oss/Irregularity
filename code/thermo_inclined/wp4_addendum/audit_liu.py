"""liu075 part of audit.py (run separately because of run-time limits). -> out/audit_liu075.txt"""
from common_add import *
from audit import Full
P = Log("audit_liu075.txt", "audit of the coupled local-mode model, liu075")
pb = Problem("liu075", SCAN); L = Full(pb, 0.3); M = len(L.modes); i, j = L.modes.index("b1"), L.modes.index("b2")
P(f"liu075 H0 0.3: modes {L.modes}; gauge {L.gauge:.1e}; max |C1| forward-backward {np.abs(L.C1[:, :M, M:]).max():.3f}")
for sl in (3, 12, 35):
    o = solve(pb, 0.3, sl); line = f"  s/l {sl}: 2D partner {o['T'][i, j]:.4f} radiated {o['rad'][i]:.4f}"
    for v in "ABC":
        t, R = L.run(sl, v); line += f" | {v}: amp err {np.abs(t[i]-o['t'][i]).max():.4f}, partner {abs(t[i, j])**2:.4f}"
    P(line)
