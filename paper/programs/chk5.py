"""SEM convergence at the long-width x34 set-A optimum (order, substrate depth, PML)."""
import json
from pcommon import *
o = json.load(open(os.path.join(DATA, "optima.json")))["x34_CLEVITE_long"]; out = {}
for tag, cfg in (("base", SCAN), ("p6", dict(SCAN, p=6)), ("p7", dict(SCAN, p=7)), ("Ls4.5", dict(SCAN, Ls=4.5, nS=6)), ("PML beta 6", dict(SCAN, beta=6.0)), ("elements 3/unit", dict(SCAN, epu=3.0))):
    a = At("CLEVITE", "x34", o["r"], cfg=cfg); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out)
    out[tag] = dict(partner=float(s["T"][i, j]), rad=float(s["rad"][i]), recip=float(s["recip"])); print(tag, out[tag], flush=True)
    json.dump(out, open(os.path.join(DATA, "sem_conv_long.json"), "w"), indent=1)
