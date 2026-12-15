"""data for the figures.  Usage: python3 figdata.py disp|maps CASE SET|power|field   -> paper/data/*.npz"""
import sys, time, json
from pcommon import *
def flat_modes(q, Om, cfg=SCAN, d=0.0):
    mesh = RS.mesh_of(cfg)
    with layer(q):
        md = F.Modes(F.safe_matrices(mesh, QM), Om)
    return mesh, md, RS.trapped(md)
def polar(mesh, md, idx):
    x = mesh.x[:-1]; wq = np.zeros(mesh.nn)
    for e in range(mesh.ne):
        J = (mesh.edges[e+1] - mesh.edges[e]) / 2; wq[e*mesh.p:e*mesh.p+mesh.p+1] += F.gll(mesh.p)[1] * J
    W = md.W[:, idx]
    E = np.array([np.sum(wq[:-1] * (x <= SCAN["Ls"]) * np.abs(W[f::NF])**2) for f in range(3)])
    return E / E.sum()
job = sys.argv[1]
if job == "disp":
    Om0 = {c: Problem(CASES[c]["freq"], SCAN).Om for c in CASES}
    Om = np.linspace(2.5, 11.0, 341)
    out = dict(Om=Om, Om_x12=Om0["x12"], Om_x34=Om0["x34"], Om_liu=Om0["liu075"])
    for name, q in SETS.items():
        K = np.full((len(Om), 9), np.nan); P = np.full((len(Om), 9, 3), np.nan)
        for t, w in enumerate(Om):
            mesh, md, fp = flat_modes(q, w)
            n = len(fp)
            for pos, i in enumerate(fp):
                b = n - 1 - pos; K[t, b] = md.k[i].real; P[t, b] = polar(mesh, md, i)
        out[f"K_{name}"] = K; out[f"P_{name}"] = P
        print(name, "done", flush=True)
    np.savez(os.path.join(DATA, "disp.npz"), **out)
elif job == "maps":
    case, name = sys.argv[2], sys.argv[3]
    rs = np.linspace(0.85, 1.35, 31); ss = np.arange(2.0, 40.01, 1.0)
    fn = os.path.join(DATA, f"map_{case}_{name}.npz")
    T = np.full((len(rs), len(ss), 4), np.nan)     # partner, same, radiated, reflected
    done = 0
    if os.path.exists(fn):
        z = np.load(fn); T = z["T"].copy(); done = int(z["done"])
    for t in range(done, len(rs)):
        t0 = time.time(); a = At(name, case, rs[t])
        if max(a.inc, a.out) < a.n:
            i, j = a.pos(a.inc), a.pos(a.out)
            for u, s in enumerate(ss):
                o = a.solve(s); T[t, u] = o["T"][i, j], o["T"][i, i], o["rad"][i], o["R"][i].sum()
        np.savez(fn, r=rs, s=ss, T=T, done=t + 1)
        print(case, name, t, f"r {rs[t]:.4f} {time.time()-t0:.0f}s", flush=True)
