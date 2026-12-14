"""Shared setup for WP5.  Reads WP1-WP4 modules; writes only to wp5/out and wp5/figs."""
import os, sys
W5 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(W5, "..", "wp4"))
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from core import *                       # noqa: F401,F403
from reduced import Local
from common4 import PARTNER, INC
OUT5 = os.path.join(W5, "out"); FIG5 = os.path.join(W5, "figs")
CASES = {"x12": "x12", "x34": "x34", "liu075": "liu075"}

class Log:
    def __init__(self, name, extra=""):
        self.path = os.path.join(OUT5, name); self.lines = []
        self(header("PZT4_CLEVITE", "gamma 45 deg" + (f"; {extra}" if extra else "")))
    def __call__(self, x):
        self.lines.append(x); print(x, flush=True)
        open(self.path, "w").write("\n".join(self.lines) + "\n")
