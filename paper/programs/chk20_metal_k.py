"""Trapped-mode wavenumbers of the flat guide at the reference frequency, set A, M1/M2 case: open surface versus metallised (P = 1e5).
python3 chk20_metal_k.py -> data/metal_wavenumbers.json"""
import os, json, numpy as np
import metal
from pcommon import *
out = {}
for kind, P in (("open", 0.0), ("metal", 1e5)):
    metal.set_surface(kind, P); a = At("CLEVITE", "x12", 1.0)
    k = np.sort(a.pb.md.k[a.pb.fp].real)[::-1]; out[kind] = [float(x) for x in k]; print(kind, [round(float(x), 4) for x in k], flush=True)
rel = [abs(m - o) / o for m, o in zip(out["metal"], out["open"])]; out["rel_change"] = rel; print("rel", [round(x, 4) for x in rel])
json.dump(out, open(os.path.join(DATA, "metal_wavenumbers.json"), "w"), indent=1)
