"""3x3 sensitivity grid around the refined set-A long-dip peak (refined_A settings) and the set-B M1->M2 value at s/lambda0 = 6.75.
python3 chk18_grid_setB.py"""
import os, json, time, numpy as np
from pcommon import *
cfg = dict(SCAN, p=6, Ls=4.5, beta=6.0)
ref = json.load(open(os.path.join(DATA, "reopt_long.json")))["refined_A"]
r0, s0 = ref["r"], ref["s_over_lambda0"]
out = {"centre": dict(r=r0, s=s0), "grid": []}
t0 = time.time()
for dr in (-0.001, 0.0, 0.001):
    a = At("CLEVITE", "x34", r0 + dr, cfg=cfg)
    for ds in (-1.0, 0.0, 1.0):
        v = float(a.T(s0 + ds)); out["grid"].append(dict(dr=dr, ds=ds, r=r0 + dr, s=s0 + ds, T=v))
        print(dr, ds, v, round(time.time() - t0), flush=True)
        json.dump(out, open(os.path.join(DATA, "grid3x3_long.json"), "w"), indent=1)
b = At("TC20", "x12", 1.0)
v = float(b.T(6.75))
json.dump(dict(case="x12", dataset="TC20", r=1.0, s_over_lambda0=6.75, partner=v), open(os.path.join(DATA, "setB_x12_s6p75.json"), "w"), indent=1)
print("setB x12 6.75", v, flush=True)
