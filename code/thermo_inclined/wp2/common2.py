"""Shared setup for WP2.  Reuses the WP1 solver (../wp1).  The original material dicts in
../materials.py are never modified; variants are made as copies (variant())."""
import os, sys, copy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "wp1"))
from common import *                     # noqa: F401,F403  (np, S2, CL, H, media, c_limit, PZT4, CoFe2O4, tensors, ...)
from materials import thermal_prestress
OUT2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")   # not HERE: common overwrites it; os.makedirs(OUT2, exist_ok=True)

def variant(base, **changes):
    m = copy.deepcopy(base); m.update(changes); return m

def media_v(gdeg, L=None, S=None, thermal=True):
    L = PZT4 if L is None else L; S = CoFe2O4 if S is None else S
    return tensors(L, np.radians(gdeg), thermal), tensors(S, np.radians(gdeg), thermal)

def save2(name, lines):
    with open(os.path.join(OUT2, name), "w") as f:
        f.write("\n".join(lines) + "\n")
