"""Heat-off robustness: PZT4_CLEVITE (reference) vs Tang-Cao 20 C PZT-4 (substrate CoFe2O4 unchanged).
Usage: [SKIP_C=CLEVITE] python3 dataset2.py x12|x34|liu075  (SKIP_C omits level C of a set already computed)  -> out/ds2_CASE.txt/.csv
Modes are identified by the branch index counted from the largest wavenumber (b0); branches of this problem do not
cross, so the index is the adiabatic identity.  Polarisation fractions and a MAC continuation are reported.
  A  same frequency and width as the reference
  B  same frequency, width re-optimised over s/lambda0 in [2, 40]
  D  frequency of the set's own minimum gap, width re-optimised
  C  frequency (0.8-1.5 of the case frequency) and width re-optimised (grid, then local Nelder-Mead)
(lambda0 = the reference wavelength of the case, so widths are the same physical lengths for both sets.)"""
from common6 import *
from scipy.optimize import minimize, minimize_scalar
case = sys.argv[1]; c = CASES[case]; inc, out = c["inc"], c["out"]
ref = Problem(c["freq"], SCAN); Om0, kt = ref.Om, ref.kt_ref
SETS = {"CLEVITE": QREF[0], "TC20": qm(tang_cao(20))}
lines, rows = [], []
def P(t):
    print(t, flush=True); lines.append(t); open(os.path.join(CDIR, "out", f"ds2_{case}.txt"), "w").write("\n".join(lines)+"\n")
def rec(*a): rows.append([case, *a])

class At:
    """problem for material set q at frequency r*Om0."""
    def __init__(self, name, r=1.0, cfg=SCAN):
        self.q = SETS[name]; self.Om = r*Om0
        with layer(self.q): self.pb = Problem(cfg=cfg, Om=self.Om, kt_ref=kt, b_inc=1)
        self.n = len(self.pb.fp); self.ok = self.n > max(inc, out)
        self.i, self.j = self.n-1-inc, self.n-1-out
    def solve(self, sl):
        with layer(self.q): return solve(self.pb, 0.3, sl)
    def T(self, sl): return self.solve(sl)["T"][self.i, self.j]

def pol(a, pos):
    pb = a.pb; W = pb.md.W[:, pb.fp[pos]]; x = pb.mesh.x[:-1]
    wq = np.zeros(pb.mesh.nn)
    for e in range(pb.mesh.ne):
        J = (pb.mesh.edges[e+1]-pb.mesh.edges[e])/2; wq[e*pb.mesh.p:e*pb.mesh.p+pb.mesh.p+1] += F.gll(pb.mesh.p)[1]*J
    E = np.array([np.sum(wq[:-1]*(x <= pb.cfg["Ls"])*np.abs(W[f::NF])**2) for f in range(3)])
    return E/E.sum()

def describe(a, tag):
    k = a.pb.md.k[a.pb.fp].real
    P(f" {tag}: {a.n} trapped modes, k h = " + ", ".join(f"b{a.n-1-q} {k[q]:.4f}" for q in range(a.n)))
    for nm, q in (("incident", a.i), ("partner", a.j)):
        u = pol(a, q); P(f"    {nm}: |u1|^2 {u[0]:.3f}, |u2|^2 {u[1]:.3f}, |u3|^2 {u[2]:.3f}")

A = {n: At(n) for n in SETS}
for n, a in A.items(): describe(a, n)
# numerical MAC continuation between the two operators (a tracking device, not a material model)
q0, q1 = SETS["CLEVITE"], SETS["TC20"]; prev = None; ok = True
for lam in np.linspace(0, 1, 11):
    SETS["h"] = ((1-lam)*q0[0] + lam*q1[0], (1-lam)*q0[1] + lam*q1[1]); h = At("h")
    V = h.pb.md.W[:, h.pb.fp]; V = V/np.linalg.norm(V, axis=0)
    if prev is not None:
        mac = np.abs(prev.conj().T @ V)
        for q in (inc, out):                      # position from the end = branch index
            a_, b_ = prev.shape[1]-1-q, int(np.argmax(mac[prev.shape[1]-1-q]))
            ok &= (V.shape[1]-1-b_) == q and mac[a_, b_] > 0.9
    prev = V
del SETS["h"]
P(f" MAC continuation keeps the branch index of incident and partner: {ok}")
RMIN = {}
# avoided crossing: smallest wavenumber gap of the pair against frequency
for n in SETS:
    rs = np.linspace(0.6, 1.5, 46); gap = []
    for r in rs:
        a = At(n, r); gap.append(abs(a.pb.md.k[a.pb.fp[a.i]].real - a.pb.md.k[a.pb.fp[a.j]].real) if a.ok else np.nan)
    gap = np.array(gap); q = int(np.nanargmin(gap))
    interior = 0 < q < len(rs)-1 and np.isfinite(gap[q-1]) and np.isfinite(gap[q+1])
    if interior:
        def g(r):
            a = At(n, r); return abs(a.pb.md.k[a.pb.fp[a.i]].real - a.pb.md.k[a.pb.fp[a.j]].real)
        m = minimize_scalar(g, bounds=(rs[q-1], rs[q+1]), method="bounded", options=dict(xatol=1e-4)); rmin, gmin = m.x, m.fun
    else:
        rmin, gmin = rs[q], gap[q]
    P(f" {n}: smallest pair gap {gmin:.4f} (k h) at r = {rmin:.4f}{'' if interior else '  [at the end of the trapped range / window: not an interior minimum]'}")
    rec(n, "gap", rmin, "", gmin); RMIN[n] = rmin
# A: same frequency and width
s0 = SREF[case]
for n, a in A.items():
    o = a.solve(s0); i, j = a.i, a.j
    P(f" A {n:8s}: s/l {s0}: partner {o['T'][i,j]:.4f}, same {o['T'][i,i]:.4f}, radiated {o['rad'][i]:.4f}")
    rec(n, "A", 1.0, s0, o["T"][i, j])

def width_opt(a, lo=2.0, hi=40.0, step=0.5):
    xs = np.arange(lo, hi+1e-9, step); v = np.array([a.T(x) for x in xs]); q = int(np.argmax(v))
    m = minimize_scalar(lambda x: -a.T(x), bounds=(max(lo, xs[q]-step), min(hi, xs[q]+step)), method="bounded", options=dict(xatol=1e-3))
    first = next((t for t in range(1, len(v)-1) if v[t] >= v[t-1] and v[t] > v[t+1] and v[t] > 0.05), None)
    return m.x, -m.fun, (xs[first], v[first]) if first is not None else None, xs, v

for n, a in A.items():
    x, v, first, xs, vv = width_opt(a)
    mins = [vv[t] for t in range(1, len(vv)-1) if vv[t] <= vv[t-1] and vv[t] < vv[t+1]]
    P(f" B {n:8s}: best width s/l {x:.3f}: partner {v:.4f}; first maximum near s/l {first[0]:.1f} ({first[1]:.3f}); "
      f"{len(mins)} interference minima in [2, 40], lowest {min(mins) if mins else float('nan'):.3f}")
    rec(n, "B", 1.0, x, v)
    np.savetxt(os.path.join(CDIR, "out", f"ds2_{case}_{n}_width.csv"), np.c_[xs, vv], delimiter=",", header="s_over_lambda0,partner", comments="")
# D: each set at its own avoided-crossing (minimum-gap) frequency, width re-optimised
for n in SETS:
    a = At(n, RMIN[n]); x, v, first, xs, vv = width_opt(a)
    P(f" D {n:8s}: at its own minimum-gap frequency r {RMIN[n]:.4f}: best width s/l {x:.3f}: partner {v:.4f}; first maximum near s/l {first[0]:.1f} ({first[1]:.3f})")
    rec(n, "D", RMIN[n], x, v)
# C: frequency and width
for n in [m for m in SETS if m not in os.environ.get("SKIP_C", "").split(",")]:
    best = (-1, None, None)
    for r in np.linspace(0.8, 1.5, 15):
        a = At(n, r)
        if not a.ok: continue
        xs = np.arange(2.0, 40.01, 1.0); v = [a.T(x) for x in xs]; q = int(np.argmax(v))
        if v[q] > best[0]: best = (v[q], r, xs[q])
    f = lambda z: -At(n, z[0]).T(z[1])
    m = minimize(f, best[1:], method="Nelder-Mead", options=dict(initial_simplex=[best[1:], (best[1]+0.02, best[2]), (best[1], best[2]+0.6)], xatol=2e-3, fatol=1e-5, maxiter=60))
    r, x = m.x; a = At(n, r); o = a.solve(x)
    edge = "  [on the frequency-window edge]" if (r < 0.805 or r > 1.495) else ""
    P(f" C {n:8s}: local optimum r {r:.4f}, s/l {x:.3f}: partner {o['T'][a.i,a.j]:.4f}, same {o['T'][a.i,a.i]:.4f}, radiated {o['rad'][a.i]:.4f}{edge}")
    rec(n, "C", r, x, o["T"][a.i, a.j])
with open(os.path.join(CDIR, "out", f"ds2_{case}.csv"), "w") as fh:
    w = csv.writer(fh); w.writerow("case set level r s_over_lambda0 value".split()); w.writerows(rows)
