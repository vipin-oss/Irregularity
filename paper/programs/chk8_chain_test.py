"""Check indep_chain against indep.solve on a short dip (must agree to round-off) and time it."""
import sys, os, time, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code", "thermo_inclined", "wp4"))
import indep, indep_chain
from pcommon import *
a = At("CLEVITE", "x34", 0.9206); s0 = 14.0
s = a.solve(s0); i, j = a.pos(a.inc), a.pos(a.out); kt = s["k"].real/(2*np.pi)
M = indep.Model(hx=0.18, nl=4, ns=7, npml=5); pt = indep.Ports(M, a.Om)
t0 = time.time(); q1 = indep.solve(M, a.Om, 0.3, s0/a.kt, kt, pt=pt); t1 = time.time()
q2 = indep_chain.solve(M, a.Om, 0.3, s0/a.kt, kt, pt=pt); t2 = time.time()
print("global", q1["T"][i, j], q1["ndof"], round(t1-t0, 1), "s; chain", q2["T"][i, j], q2["nface"], round(t2-t1, 1), "s; max |dt|", np.abs(q1["t"]-q2["t"]).max())
