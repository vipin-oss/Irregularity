"""benchmark, convergence, edge-rounding, material width curves, field maps.  Usage: python3 figdata2.py JOB"""
import sys, json
from pcommon import *
sys.path.insert(0, os.path.join(ROOT, "code", "benchmark_liu2008"))
opt = json.load(open(os.path.join(DATA, "optima.json")))
job = sys.argv[1]
if job == "bench":
    import love_pe_pm as L
    from liu2008_table1 import PZT4 as LP, CoFe2O4 as LS
    mesh = RS.mesh_of(FINE); q = [F.qmat(tensors(LAY, 0.0, False), CL), F.qmat(tensors(CoFe2O4, 0.0, False), CL)]
    cL, cS = L.bulk_speed(LP), L.bulk_speed(LS); assert np.isclose(cL, CL, rtol=1e-6)
    rows = []
    for Om in np.linspace(1.5, 11.0, 39):
        md = F.Modes(F.safe_matrices(mesh, q), Om)
        x = mesh.x[:-1]
        for i in RS.trapped(md):
            W = md.W[:, i]; frac = np.sum(np.abs(W[2::NF])**2) / sum(np.sum(np.abs(W[f::NF])**2) for f in range(3))
            if frac < 0.99: continue                      # keep the anti-plane (SH) branches
            kh = md.k[i].real; c = Om / kh                # in units of cL
            roots = L.roots_in_c(kh, cL * (1 + 1e-7), cS * (1 - 1e-9), LP, LS, n=4000, elec="open0", mag="open0")
            cex = min(roots, key=lambda r: abs(r / cL - c)) / cL
            rows.append((Om, kh, c, cex))
    np.savetxt(os.path.join(DATA, "bench.csv"), rows, delimiter=",", header="Omega,kh,c_over_cL_present,c_over_cL_closed", comments="")
    r = np.array(rows); print(len(r), "points; max rel diff", np.max(np.abs(r[:, 2] / r[:, 3] - 1)))
elif job == "conv":
    out = {}
    for tag in ("x12_CLEVITE", "x34_TC20"):
        o = opt[tag]; rows = []
        for p in (3, 4, 5, 6, 7):
            a = At(o["set"], o["case"], o["r"], cfg=dict(SCAN, p=p)); s = a.solve(o["s"]); i, j = a.pos(a.inc), a.pos(a.out)
            rows.append(dict(p=p, partner=float(s["T"][i, j]), recip=float(s["recip"]), energy=float(s["rad"][i]),
                             refl=float(s["R"][i].sum())))
            print(tag, rows[-1], flush=True)
        out[tag] = rows
    json.dump(out, open(os.path.join(DATA, "conv.json"), "w"), indent=1)
elif job == "edge":
    out = {}
    ss = np.arange(2.0, 60.01, 1.0)
    for case in ("x12", "x34"):
        a = At("CLEVITE", case)
        for f in (0.0, 0.15, 0.3, 0.5):
            v = []
            for sl in ss:
                prof = parabola if f == 0 else smoothed(f * sl / a.kt / 2)
                s = sl / a.kt; half = s / 2 if f == 0 else prof.support(0.3, s)
                e = half_edges(s, a.pb.cfg, half_support=half)
                if f:
                    e = np.unique(np.r_[e, -(s / 2 - f * s / 2)]); e = e[np.r_[True, np.diff(e) > 1e-6]]
                o = a.solve(sl, profile=prof, edges=e); v.append(o["T"][a.pos(a.inc), a.pos(a.out)])
            out[f"{case}_{f}"] = np.array(v); np.savez(os.path.join(DATA, "edge.npz"), s=ss, **out)
            print(case, f, "done", flush=True)
elif job == "materials":
    ss = np.arange(2.0, 40.01, 0.5); out = dict(s=ss)
    gaps = {"x12": {"CLEVITE": 1.0016, "TC20": 1.2084}, "x34": {"CLEVITE": 1.0028, "TC20": 1.2363}}
    for case in ("x12", "x34"):
        for name in SETS:
            for tag, r in (("same", 1.0), ("own", gaps[case][name]), ("opt", opt[f"{case}_{name}" if f"{case}_{name}" in opt else f"{case}_{name}_w40"]["r"])):
                a = At(name, case, r); out[f"{case}_{name}_{tag}"] = np.array([a.T(x) for x in ss])
                np.savez(os.path.join(DATA, "materials.npz"), **out); print(case, name, tag, flush=True)
elif job == "field":
    out = {}
    def node_near(a, lo, hi):
        from scipy.optimize import minimize_scalar
        m = minimize_scalar(a.T, bounds=(lo, hi), method="bounded"); return float(m.x)
    o1, o2 = opt["x12_CLEVITE"], opt["x34_TC20"]
    a = At("CLEVITE", "x12"); cases = [("x12_max", "CLEVITE", "x12", o1["r"], o1["s"]), ("x12_cross", "CLEVITE", "x12", 1.0, 6.6631),
                                       ("x12_node", "CLEVITE", "x12", 1.0, node_near(a, 11.0, 16.0)), ("x34_max", "TC20", "x34", o2["r"], o2["s"])]
    for tag, name, case, r, sl in cases:
        a = At(name, case, r); s = sl / a.kt; md = a.pb.md; H0 = 0.3
        mesh = a.pb.mesh
        with layer(a.q):
            dip = F.Dip2D(mesh, QM, H0, s, 1.0, 2.0)
            res, info = F.scatter(dip, md, a.Om, inc_left=(a.pb.fp[a.pos(a.inc)],))
        w = res[0]["w"]; full = np.zeros(dip.NX * dip.NY * NF, complex); full[dip.free] = w
        U = full.reshape(dip.NX, dip.NY, NF)
        keep = mesh.x <= 2.0
        out[tag + "_X1"] = np.repeat(dip.X1[:, None], keep.sum(), 1); out[tag + "_X2"] = dip.X2[:, keep]
        out[tag + "_U"] = U[:, keep, :3]; out[tag + "_meta"] = np.array([r, sl, s, a.T(sl)])
        np.savez_compressed(os.path.join(DATA, "field.npz"), **out); print(tag, r, sl, a.T(sl), flush=True)
