"""Coupling coefficients |C_nm(d)| from the incident M3, set A, at r=1 and r=0.9206; local wavenumber gaps."""
import json, os, numpy as np
from pcommon import *
from reduced import Local
out = {}
for r in (1.0, 0.9206):
    a = At("CLEVITE", "x34", r)
    with layer(a.q): L = Local(a.pb, 0.3)
    d = np.linspace(0, 0.3, 61); im = L.modes.index("b3"); row = {}
    for tgt in ("b4", "b2", "b1"):
        it = L.modes.index(tgt); c = np.abs(L.Cf(d)[:, it, im]); dk = np.abs(L.kf(d)[:, im] - L.kf(d)[:, it])
        row[tgt] = dict(Cmax=float(c.max()), d_at_Cmax=float(d[c.argmax()]), C_at_0=float(c[0]), dk_min=float(dk.min()), d_at_dkmin=float(d[dk.argmin()]), dk_at_0=float(dk[0]), dk_at_0p3=float(dk[-1]))
    out[f"r{r}"] = row; print(r, json.dumps(row), flush=True)
json.dump(out, open(os.path.join(DATA, "couplings_detuned.json"), "w"), indent=1)
