"""Temperature dependence of the elastic / piezoelectric / dielectric constants: 2-D solver, heat off otherwise, fixed
physical frequency and geometry.  Usage: python3 tempdep.py x12|x34|liu075|strongest  -> out/tempdep_CASE.txt/.csv
(1) scenario "PZT4 T&C": layer constants multiplied by the ratios value(120 C)/value(20 C) of PZT-4 from
    Tang & Cao, Appl. Phys. Lett. 106, 052902 (2015), doi 10.1063/1.4907412, Table I, applied to PZT4_CLEVITE
    (a transfer between samples; only the ratios are used).  Substrate unchanged.
(2) parameterised sensitivities: central differences for +-1 % of one group of constants (no temperature law assumed)."""
import csv
from scipy.optimize import minimize_scalar
from waves import *
from common3 import DATASETS, CoFe2O4
from materials import tensors
LAY, SUB = DATASETS["PZT4_CLEVITE"], CoFe2O4
TC = dict(c11=14.445/13.910, c12=7.674/7.544, c13=7.892/7.761, c33=13.193/12.644, c44=2.996/2.784,
          e15=12.528/11.328, e31=5.925/5.496, e33=17.181/15.082, eps11=982/748, eps33=1101/871)
def scaled(m, factors):
    m2 = dict(m)
    for k, f in factors.items(): m2[k] = m[k]*f
    if "c11" in factors or "c12" in factors:          # c66 = (c11 - c12)/2 ratio
        m2["c66"] = m["c66"]*(m2["c11"]-m2["c12"])/(m["c11"]-m["c12"])
    return m2
Q = lambda m: F.qmat(tensors(m, np.radians(45), False), CL)[0]
assert np.allclose(Q(LAY), QM0[0]) and np.allclose(Q(SUB), QM1[0])
def dQ(lay=None, sub=None): return (Q(scaled(LAY, lay or {})) - Q(LAY), Q(scaled(SUB, sub or {})) - Q(SUB))
allC = ("c11", "c12", "c13", "c33", "c44", "c66")
def grp(names, f): 
    d = {k: f for k in names}
    return d
GROUPS = {"layer all C": ("lay", allC), "layer c44": ("lay", ("c44",)), "layer e": ("lay", ("e15", "e31", "e33")),
          "layer eps": ("lay", ("eps11", "eps33")), "substrate all C": ("sub", allC), "substrate h": ("sub", ("h15", "h31", "h33")),
          "substrate mu": ("sub", ("mu11", "mu33"))}
def gfac(names, f):                                   # uniform factor; avoid the c66 rule double-scaling
    d = {k: f for k in names if k != "c66"}
    if "c66" in names: d["c66"] = f
    return d
def scaled_group(m, names, f):
    m2 = dict(m)
    for k in names: m2[k] = m[k]*f
    return m2
def dQg(which, names, f):
    if which == "lay": return (Q(scaled_group(LAY, names, f)) - Q(LAY), 0)
    return (0, Q(scaled_group(SUB, names, f)) - Q(SUB))

lines, rows = [], []
def P(t):
    print(t, flush=True); lines.append(t); open(os.path.join(ADIR, "out", f"tempdep_{sys.argv[1]}.txt"), "w").write("\n".join(lines)+"\n")
CASES = [("x12", 6.6631), ("x34", 6.7629), ("liu075", 12.0532), ("strongest", 9.9127)]
for case, s0 in [c for c in CASES if c[0] == sys.argv[1]]:
    if case == "strongest":
        ref = Problem("x12", SCAN); Om, kt, b = 0.9096*ref.Om, ref.kt_ref, 1
    else:
        ref = Problem(case, SCAN); Om, kt, b = ref.Om, ref.kt_ref, ref.b_inc
    off = Problem(cfg=SCAN, Om=Om, kt_ref=kt, b_inc=b); n = len(off.fp)
    if case == "strongest": i, j = 1, 0
    else:
        lab = [off.lab[q] for q in off.fp]; i, j = lab.index(INC[case]), lab.index(PARTNER[case])
    def make(d):
        with modified(*d): return Problem(cfg=SCAN, Om=Om, kt_ref=kt, b_inc=b)
    def T(pb, d, sl):
        with modified(*d):
            o = solve(pb, 0.3, sl)
        return o["T"][i, j]
    def best(pb, d, half):
        xs = np.linspace(max(1.0, s0-half), s0+half, 17); v = [T(pb, d, x) for x in xs]; q = int(np.argmax(v))
        q = min(max(q, 1), len(xs)-2)
        r = minimize_scalar(lambda x: -T(pb, d, x), bounds=(xs[q-1], xs[q+1]), method="bounded", options=dict(xatol=1e-3))
        return r.x, -r.fun, q in (1, len(xs)-2) and int(np.argmax(v)) in (0, len(xs)-1)
    zero = (0, 0); v0 = T(off, zero, s0)
    P(f"{case}: heat off, s/l {s0}, partner power {v0:.6f} ({n} trapped modes)")
    d = dQ(lay=TC); pb = make(d)
    if len(pb.fp) != n:
        P(f"  PZT4 T&C scenario: number of trapped modes changes {n} -> {len(pb.fp)}; matched from the lowest branch")
    off_i, off_j = n-1-i, n-1-j
    i, j, ii, jj = len(pb.fp)-1-off_i, len(pb.fp)-1-off_j, i, j
    v = T(pb, d, s0); x, m, edge = best(pb, d, 5.0)
    P(f"  PZT4 T&C (20->120 C): partner at fixed width {v0:.4f} -> {v:.4f} (change {v-v0:+.4f}); max near the old optimum {m:.4f} at s/l {x:.3f} "
      f"(shift {(x-s0)/s0:+.2e}){'  [max at window edge]' if edge else ''}")
    rows.append([case, "PZT4_TC", s0, v0, v-v0, m-v0, (x-s0)/s0]); i, j = ii, jj
    for name, (which, names) in GROUPS.items():
        res = []
        for f in (1.01, 0.99):
            d = dQg(which, names, f); pb = make(d); assert len(pb.fp) == n
            r = minimize_scalar(lambda x: -T(pb, d, x), bounds=(s0-0.8, s0+0.8), method="bounded", options=dict(xatol=1e-4))
            res.append((T(pb, d, s0), r.x, -r.fun))
        dfix = (res[0][0]-res[1][0])/2; dpos = (res[0][1]-res[1][1])/2/s0; dmax = (res[0][2]-res[1][2])/2
        P(f"  per +1 % {name:16s}: fixed width {dfix:+.2e}; maximum {dmax:+.2e}; position ds/s {dpos:+.2e}")
        rows.append([case, name, s0, v0, dfix, dmax, dpos])
with open(os.path.join(ADIR, "out", f"tempdep_{sys.argv[1]}.csv"), "w") as fh:
    w = csv.writer(fh); w.writerow("case perturbation s_over_lambda0 P_off dP_fixed dP_max ds_over_s".split()); w.writerows(rows)
