"""helpers to read the scan files."""
import os
import numpy as np, pandas as pd
from core import OUT
PARTNER = {"x12": "b2", "x34": "b4", "liu075": "b2", "liu10": "b1", "iso05": "b0"}
INC = {"x12": "b1", "x34": "b3", "liu075": "b1", "liu10": "b2", "iso05": "b1"}

def load(case, H0):
    d = pd.read_csv(os.path.join(OUT, "scan", f"{case}_H{H0}.csv"), comment="#")
    d["outgoing"] = d["outgoing"].astype(str); return d

def table(case, H0, kind="T", incident=None):
    d = load(case, H0); inc = incident or INC[case]
    q = d[(d.incident == inc) & (d.kind == kind)].drop_duplicates(["s_over_lambda", "outgoing"])
    return q.pivot(index="s_over_lambda", columns="outgoing", values="power").sort_index()

def summary(case, H0):
    """T into each mode, total reflected, radiated, versus s/lambda."""
    T = table(case, H0); R = table(case, H0, "R").sum(axis=1); rad = table(case, H0, "rad")["-"]
    return T, R, rad
