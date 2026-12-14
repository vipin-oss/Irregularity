"""shared imports for the WP4 verification addendum.  Reads wp4/ modules; writes only to wp4_addendum/out."""
import os, sys
ADIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ADIR, "..", "wp4"))
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from core import *                       # noqa: F401,F403
from reduced import Local
from common4 import PARTNER, INC
OUTA = os.path.join(ADIR, "out"); os.makedirs(OUTA, exist_ok=True)

class Log:
    def __init__(self, name, extra=""):
        self.path = os.path.join(OUTA, name); self.lines = []
        self(header("PZT4_CLEVITE", "gamma 45 deg, heat off" + (f"; {extra}" if extra else "")))
    def __call__(self, x):
        self.lines.append(x); print(x, flush=True)
        open(self.path, "w").write("\n".join(self.lines) + "\n")
