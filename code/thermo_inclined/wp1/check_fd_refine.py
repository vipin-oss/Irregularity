"""WP1: refinement test for section D of check_independent.py.  Section D uses 2nd-order finite
differences with step d = 1e-4 h.  If the remaining interface jumps (D2, B2, q2) and PDE residuals are
truncation error and not a modelling error, they must fall like d^2 until round-off takes over.
This script runs the same section-D code (read from check_independent.py, unchanged) with
d/h = 1e-2, 1e-3, 1e-4, 1e-5.  Writes out/check_fd_refine.txt."""
from common import *
from solver import heat_factors, T0
src = open(os.path.join(HERE, "check_independent.py")).read()
secD = src[src.index("# ---------------- D"):src.index('save("check_independent.txt"')]
out = []
for dd in (1e-2, 1e-3, 1e-4, 1e-5):
    lines = []
    P = lambda s: lines.append(s)
    exec(secD.replace("d = 1e-4*H", f"d = {dd}*H"), dict(globals(), P=P, lines=lines))
    out.append(f"d/h = {dd:.0e}")
    out += ["  " + l.strip() for l in lines[1:]]
    print("\n".join(out[-7:]), flush=True)
save("check_fd_refine.txt", out)
