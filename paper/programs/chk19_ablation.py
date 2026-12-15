"""Mode ablation at the reference frequency (set A, upper pair, H0/h = 0.3): SEM against coupled-mode models with
the pair, the pair plus M2, all trapped modes except M2, and all trapped modes.   python3 chk19_ablation.py -> data/ablation.json"""
import os, json, numpy as np
from pcommon import *
from reduced import Local
H0 = 0.3
a = At("CLEVITE", "x34", 1.0)
with layer(a.q):
    L = Local(a.pb, H0)
inc, par = f"b{a.inc}", f"b{a.out}"
sets = {"pair": [inc, par], "pair_plus_M2": ["b2", inc, par], "all_but_M2": [m for m in L.modes if m != "b2"], "all": list(L.modes)}
out = {"modes": L.modes, "widths": {}}
for sl in (13.0, 30.0):
    sem = a.solve(sl); i, j = a.pos(a.inc), a.pos(a.out); tsem = sem["t"][i, j]
    row = dict(sem_T=float(abs(tsem)**2))
    for name, keep in sets.items():
        rd = L.solve(sl, keep=keep); tl = rd["t"][keep.index(inc), keep.index(par)]
        row[name] = dict(T=float(abs(tl)**2), dt=float(abs(tl - tsem)))
    out["widths"][str(sl)] = row; print(sl, row, flush=True)
json.dump(out, open(os.path.join(DATA, "ablation.json"), "w"), indent=1)
