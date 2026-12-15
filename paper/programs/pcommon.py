"""shared set-up for the paper programs (builds on code/thermo_inclined; nothing there is modified)."""
import os, sys
PDIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(PDIR, "..", ".."))
OLD = os.path.join(ROOT, "code", "thermo_inclined")
for d in ("wp5_closure", "wp4"):
    sys.path.insert(0, os.path.join(OLD, d))
DATA = os.path.join(ROOT, "paper", "data")
from common6 import *          # QM, QREF, qm, tang_cao, layer, Problem, solve, SCAN, FINE, F, CASES, SREF, CL
SETS = {"CLEVITE": QREF[0], "TC20": qm(tang_cao(20))}
class At:
    """(set, case, r = Om/Om_case).  Trapped modes are addressed by branch index b (0 = largest k)."""
    def __init__(self, name, case, r=1.0, cfg=SCAN):
        base = Problem(CASES[case]["freq"], SCAN) if (case, "base") not in _C else _C[(case, "base")]
        _C[(case, "base")] = base
        self.q = SETS[name]; self.Om = r * base.Om; self.kt = base.kt_ref
        with layer(self.q):
            self.pb = Problem(cfg=cfg, Om=self.Om, kt_ref=self.kt, b_inc=1)
        self.n = len(self.pb.fp)
        self.inc, self.out = CASES[case]["inc"], CASES[case]["out"]
    def pos(self, b):
        assert 0 <= b < self.n, f"branch b{b} is not propagating ({self.n} trapped modes)"
        return self.n - 1 - b
    def solve(self, sl, H0=0.3, **kw):
        with layer(self.q):
            return solve(self.pb, H0, sl, **kw)
    def T(self, sl, H0=0.3):
        if max(self.inc, self.out) >= self.n:
            return 0.0
        return self.solve(sl, H0)["T"][self.pos(self.inc), self.pos(self.out)]
_C = {}
