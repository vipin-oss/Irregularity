"""Shared setup for WP3.  Reuses the WP1 solver (../wp1).  Data sets are always named explicitly:
  DATASETS["PZT4_CLEVITE"]  consistent PZT-4 (approved for WP3, docs/12)
  DATASETS["PZT4_HIST"]     historical mixed set (PZT-2 in-plane stiffness), for comparison only
Every output file of WP3 states the data set in its first line."""
import os, sys
HERE3 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE3, "..", "wp1"))
from common import *                      # noqa: F401,F403  (np, S2, CL, H, c_limit, tensors, PZT4, CoFe2O4, ...)
from materials import PZT4_CLEVITE
OUT3 = os.path.join(HERE3, "out"); os.makedirs(OUT3, exist_ok=True)
DATASETS = {"PZT4_CLEVITE": PZT4_CLEVITE, "PZT4_HIST": PZT4}
DEFAULT = "PZT4_CLEVITE"

def media3(gdeg, dataset=DEFAULT, thermal=False, L=None, S=None):
    L = DATASETS[dataset] if L is None else L; S = CoFe2O4 if S is None else S
    return tensors(L, np.radians(gdeg), thermal), tensors(S, np.radians(gdeg), thermal)

def header(dataset, extra=""):
    return (f"DATASET: layer = {dataset} ({DATASETS[dataset]['name']}), substrate = CoFe2O4 (materials.py)"
            + (f"; {extra}" if extra else ""))

def save3(name, lines):
    with open(os.path.join(OUT3, name), "w") as f:
        f.write("\n".join(lines) + "\n")
