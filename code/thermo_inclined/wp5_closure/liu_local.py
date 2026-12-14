"""liu075 (same b1 -> b2 pair as x12, lower case frequency), Tang-Cao set: level C by a LOCAL search started at the
x12 optimum (the full grid search of dataset2.py was stopped by the run-time limit).  -> out/liu_local.txt"""
from common6 import *
from scipy.optimize import minimize
a12, a75 = Problem("x12", SCAN), Problem("liu075", SCAN)
d = pd.read_csv(os.path.join(CDIR, "out", "ds2_x12.csv")); b = d[(d.set == "TC20") & (d.level == "C")].iloc[0]
q = qm(tang_cao(20)); ratio = a75.Om/a12.Om
start = [float(b.r)/ratio, float(b.s_over_lambda0)*a75.kt_ref/a12.kt_ref]
def f(z):
    with layer(q):
        pb = Problem(cfg=SCAN, Om=z[0]*a75.Om, kt_ref=a75.kt_ref, b_inc=1); n = len(pb.fp)
        return -solve(pb, 0.3, z[1])["T"][n-2, n-3]
m = minimize(f, start, method="Nelder-Mead", options=dict(initial_simplex=[start, [start[0]+0.03, start[1]], [start[0], start[1]+0.6]], xatol=1e-3, fatol=1e-6, maxiter=80))
t = f"Tang-Cao, liu075 reference units: start r {start[0]:.4f}, s/l {start[1]:.3f} ({-f(start):.4f}); local optimum r {m.x[0]:.4f}, s/l {m.x[1]:.3f}: partner {-m.fun:.4f}"
print(t); open(os.path.join(CDIR, "out", "liu_local.txt"), "w").write(t+"\n")
