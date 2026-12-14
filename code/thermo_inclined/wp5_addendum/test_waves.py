"""field solver checks.  -> out/test_waves.txt"""
import time
from waves import *
lines = []
def P(t): print(t, flush=True); lines.append(t)
cfg = dict(SCAN, margin=3.0)
ref = Problem("x12", cfg); Om, kt, b = ref.Om, ref.kt_ref, ref.b_inc
sl = 6.66; s0 = media("A", dT=100.0)[0]["s0"]
with modified(dQ_prestress(s0), 0):
    a = solve(Problem(cfg=cfg, Om=Om, kt_ref=kt, b_inc=b), 0.3, sl)
f = solve(FieldProblem(s0, uniform_field(s0), cfg=cfg, Om=Om, kt_ref=kt, b_inc=b), 0.3, sl)
P(f"uniform field through the field solver vs constant-operator solver: max |t - t_ref| = {np.abs(a['t']-f['t']).max():.1e}")
t0 = time.time(); S = Static(0.3, sl/kt); P(f"static {time.time()-t0:.1f} s")
for tag, c in (("margin 3, wave mesh p5", cfg), ("margin 5", dict(cfg, margin=5.0)), ("fine wave mesh p6, Ls 4.5", dict(FINE, margin=3.0, Ls=4.5, Lp=3.0))):
    t0 = time.time()
    r = Problem(cfg=c, Om=Om, kt_ref=kt, b_inc=b); o = solve(r, 0.3, sl)
    e = solve(FieldProblem(S.s0, S.stress, cfg=c, Om=Om, kt_ref=kt, b_inc=b), 0.3, sl)
    with modified(dQ_prestress(S.s0), 0):
        u = solve(Problem(cfg=c, Om=Om, kt_ref=kt, b_inc=b), 0.3, sl)
    i, j = o["modes"].index(INC["x12"]), o["modes"].index(PARTNER["x12"])
    P(f"{tag:28s}: partner off {o['T'][i,j]:.6f}; equilibrium minus off {e['T'][i,j]-o['T'][i,j]:+.6f}; equilibrium minus uniform-coupled {e['T'][i,j]-u['T'][i,j]:+.6f}; "
      f"recip {e['recip']:.1e} ({time.time()-t0:.0f} s)")
open(os.path.join(ADIR, "out", "test_waves.txt"), "w").write("\n".join(lines)+"\n")
