"""GPT point 3: limited frequency scan around the avoided crossings, H0 = 0.3, sharp parabola.  CASE -> out/freq_CASE.*
r = Omega / Omega0 in [0.90, 1.10].  Widths are physical (units of h), labelled by s/lambda0 (lambda0 of the
reference frequency).  (1) fixed widths, adaptive in r (bisect while midpoint departs > 0.02 from linear, down to
dr = 0.00125).  (2) at selected r: first conversion maximum and the following minimum over the width."""
import sys, csv
from common_add import *
from scipy.optimize import minimize_scalar

case = sys.argv[1]
P = Log(f"freq_{case}.txt", f"frequency scan {case}, H0 0.3, scan mesh")
ref = Problem(case, SCAN); Om0, kt0 = ref.Om, ref.kt_ref
cache = {}
def prob(r):
    r = round(r, 8)
    if r not in cache:
        cache[r] = Problem(cfg=SCAN, Om=r*Om0, kt_ref=kt0, b_inc=ref.b_inc)
    return cache[r]
def at(r, sl):
    pb = prob(r); o = solve(pb, 0.3, sl); m = o["modes"]; i, j = m.index(INC[case]), m.index(PARTNER[case])
    return np.array([o["T"][i, j], o["T"][i, i], o["rad"][i], o["R"][i].sum()]), o["recip"], len(m)

# reference widths from the WP4 scan: first maximum, first minimum after it, second maximum
from common4 import summary
y = summary(case, 0.3)[0][PARTNER[case]]; x = y.index.values; v = y.values
ext = []
want = "max"
for k in range(1, len(v)-1):
    if want == "max" and v[k] >= v[k-1] and v[k] > v[k+1]: ext.append(float(x[k])); want = "min"
    elif want == "min" and v[k] <= v[k-1] and v[k] < v[k+1]: ext.append(float(x[k])); want = "max"
    if len(ext) == 3: break
P(f"Omega0 = {Om0:.5f}; WP4 extrema of the partner power at s/lambda0 = {ext} (max, min, max)")
rows = []
for name, sl in zip(("peak1", "node1", "peak2"), ext):
    res = {}
    def ev(r):
        if r not in res:
            res[r] = at(r, sl); a, rec, n = res[r]; rows.append([case, name, sl, r, r*Om0, n, *a, rec])
        return res[r][0]
    grid = [round(0.90 + 0.02*k, 8) for k in range(11)]
    for g in grid: ev(g)
    stack = list(zip(grid[:-1], grid[1:]))
    while stack:
        a, b = stack.pop()
        if b - a <= 0.00125 + 1e-9: continue
        m = round(0.5*(a+b), 8); vm = ev(m)
        if np.abs(vm - 0.5*(ev(a)+ev(b))).max() > 0.02: stack += [(a, m), (m, b)]
    rs = np.array(sorted(res)); A = np.array([res[r][0] for r in rs])
    P(f"{name}, s/lambda0 = {sl}: {len(rs)} frequencies; partner power "
      + " / ".join(f"{res[g][0][0]:.4f}" for g in (0.9, 0.96, 1.0, 1.04, 1.1))
      + f" (r = 0.90/0.96/1.00/1.04/1.10); largest {A[:,0].max():.4f} at r = {rs[A[:,0].argmax()]:.5f}, "
        f"smallest {A[:,0].min():.1e} at r = {rs[A[:,0].argmin()]:.5f}; max radiated {A[:,2].max():.3f}, max reflected {A[:,3].max():.1e}; "
        f"trapped modes {sorted(set(res[r][2] for r in rs))}")
    c = A[:, 0]; near = np.abs(rs-1) <= 0.0101
    P(f"   change of partner power for +-1 % in frequency about r = 1: max {np.abs(c[near]-res[1.0][0][0]).max():.4f}")

P("first maximum and following minimum of the partner power over the width, at selected r")
for r in (0.90, 0.95, 1.0, 1.05, 1.10):
    f = lambda sl: at(r, sl)[0][0]
    grid = np.arange(2.0, 45.01, 1.0); g = []
    pk = nd = None
    for k, sl in enumerate(grid):
        g.append(f(sl))
        if pk is None and k >= 2 and g[-2] > g[-1] and g[-2] >= g[-3]: pk = grid[k-1]
        elif pk is not None and nd is None and g[-2] < g[-1] and g[-2] <= g[-3]: nd = grid[k-1]; break
    if pk is None or nd is None: P(f"  r {r}: no max/min pair below s/lambda0 = 45"); continue
    a = minimize_scalar(lambda s: -f(s), bounds=(pk-1, pk+1), method="bounded", options=dict(xatol=0.01))
    b = minimize_scalar(f, bounds=(nd-1, nd+1), method="bounded", options=dict(xatol=0.005))
    P(f"  r {r:.2f} (Omega {r*Om0:.4f}): max {-a.fun:.4f} at s/lambda0 {a.x:.2f}; min {b.fun:.1e} at {b.x:.2f}")
    rows.append([case, "opt_max", a.x, r, r*Om0, "", -a.fun, "", "", "", ""]); rows.append([case, "opt_min", b.x, r, r*Om0, "", b.fun, "", "", "", ""])
with open(os.path.join(OUTA, f"freq_{case}.csv"), "w") as fh:
    w = csv.writer(fh); w.writerow("case set s_over_lambda0 r Omega n_modes partner same radiated reflected recip".split()); w.writerows(rows)
