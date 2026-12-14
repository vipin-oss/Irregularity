"""WP4-E: dip-edge (slope jump) study.  -> out/edge.txt, out/edge.csv
(1) geometric mesh refinement towards x1 = +-s/2 (direct solve with interior field, WP3 element assembly):
    pointwise, away-from-edge and integrated interface residuals, and the change of the S-matrix.
(2) sensitivity study, separately labelled: C1-smoothed profile (core.smoothed)."""
import numpy as np, csv
from core import *

def edges_full(s, cfg, half, levels, ratio=0.35, extra=()):
    e = half_edges(s, cfg, half_support=half, grade=(levels, ratio) if levels else None)
    e = np.unique(np.concatenate([e, [x for x in extra]]))
    e = e[np.r_[True, np.diff(e) > 1e-6]]        # a coincident extra edge would give a zero-width element
    return np.concatenate([e, -e[::-1][1:]])

def residual(dip, w, s):
    """interface jump of the generalized normal flux, relative to max |J| on the interface:
    max within 0.25 h of the edges, max elsewhere, L2 norm over the whole interface."""
    mesh = dip.mesh; p = mesh.p; D = mesh.D; n1 = p + 1; NY = dip.NY; nL = mesh.nL
    full = np.zeros(dip.NX * NY * NF, complex); full[dip.free] = w
    Dxi = np.kron(D, np.eye(n1)); Deta = np.kron(np.eye(n1), D)
    jmax, near, far, l2n, l2d, smax = 0, 0, 0, 0.0, 0.0, 0.0
    for ex in range(len(dip.xe) - 1):
        J1 = (dip.xe[ex + 1] - dip.xe[ex]) / 2; x1 = dip.X1[ex * p:ex * p + n1]
        side = []
        for ey in (nL - 1, nL):
            X2 = dip.X2[ex * p:ex * p + n1, ey * p:ey * p + n1].ravel(); xxi, xeta = Dxi @ X2, Deta @ X2
            G1 = Dxi / J1 - (xxi / (J1 * xeta))[:, None] * Deta; G2 = Deta / xeta[:, None]
            node = (ex * p + np.repeat(np.arange(n1), n1)) * NY + ey * p + np.tile(np.arange(n1), n1)
            U = full[node[:, None] * NF + np.arange(NF)]; Q = dip.QM[mesh.mat[ey]][0]
            J = np.einsum("apq,nq->nap", Q[:, 0], G1 @ U) + np.einsum("apq,nq->nap", Q[:, 1], G2 @ U)
            side.append(J.reshape(n1, n1, 2, NF))
        Jt, Jb = side[0][:, -1], side[1][:, 0]
        iy = dip.X2[ex * p:ex * p + n1, nL * p]
        slope = (D @ iy) / J1
        nv = np.stack([-slope, np.ones(n1)], 1) / np.sqrt(1 + slope**2)[:, None]
        jump = np.abs(np.einsum("nap,na->np", Jt - Jb, nv)).max(axis=1)
        jm = max(np.abs(Jt).max(), np.abs(Jb).max()); jmax = max(jmax, jm)
        nk = np.abs(np.abs(x1) - s / 2) <= 0.25
        if nk.any(): near = max(near, jump[nk].max())
        if (~nk).any(): far = max(far, jump[~nk].max())
        ds = mesh.w * J1 * np.sqrt(1 + slope**2)
        l2n += np.sum(ds * jump**2); l2d += np.sum(ds * np.abs(np.einsum("nap,na->np", Jt, nv)).max(axis=1)**2)
    return near / jmax, far / jmax, np.sqrt(l2n / l2d)

class Dip(F.Dip2D):
    prof = staticmethod(parabola)
    def depth(self, x1): return self.prof(x1, self.H0, self.s)

def direct(pb, H0, sl, profile=parabola, levels=0):
    s = sl / pb.kt_ref
    half = profile.support(H0, s) if hasattr(profile, "support") else s / 2
    extra = () if half == s / 2 else (-(s / 2 - (half - s / 2)),)
    xe = edges_full(s, pb.cfg, half, levels, extra=extra)
    cls = type("D", (Dip,), {"prof": staticmethod(profile)})
    dip = cls(pb.mesh, QM, H0, s, 0, 0, xe=xe)
    inc = [i for i in pb.fp if pb.lab[i] == f"b{pb.b_inc}"][0]
    out, info = F.scatter(dip, pb.md, pb.Om, inc_left=[inc])
    P = np.abs(pb.md.P)
    T = np.array([abs(out[0]["trans"][n])**2 * P[n] / P[inc] for n in pb.fp])
    ta = out[0]["trans"][inc] * np.exp(-2j * pb.md.k[inc] * (-xe[0]))
    return T, ta, residual(dip, out[0]["w"], s), [pb.lab[i] for i in pb.fp], len(xe) - 1

def main():
    lines = []; rows = []
    def P(x): lines.append(x); print(x, flush=True); open(os.path.join(OUT, "edge.txt"), "w").write("\n".join(lines) + "\n")
    P(header("PZT4_CLEVITE", "gamma 45 deg, heat off; WP4-E dip-edge study"))
    P("(1) original parabola, edge-graded meshes (ratio 0.35); residuals relative to max|J| on the interface")
    for case, sl in (("x12", 8), ("x34", 8)):
        for p in (5, 7):
            cfg = dict(SCAN); cfg.update(p=p); pb = Problem(case, cfg); ref = None
            for lev in (0, 1, 2, 3, 4):
                T, ta, (near, far, l2), m, ne = direct(pb, 0.3, sl, levels=lev)
                ref = T if ref is None else ref
                P(f"  {case} H0 0.3 s/l {sl} p {p} levels {lev} ({ne} x1-el): near-edge max {near:.2e}, away max {far:.2e}, "
                  f"L2 {l2:.2e}; T " + ", ".join(f"{a} {v:.6f}" for a, v in zip(m, T)) + f"; max dT vs level 0 {np.abs(T-ref).max():.1e}")
                rows.append([case, 0.3, sl, "parabola", p, lev, near, far, l2] + list(T))
    P("(2) SENSITIVITY STUDY (different geometry): C1 blend of half-width delta = f s/2 at each dip edge.  T from "
      "core.solve; residuals from a direct solve for s/lambda <= 20.  The blend extends the dip support beyond |x1| = s/2.")
    for case, par in (("x12", "b2"), ("x34", "b4")):
        pb = Problem(case, SCAN)
        for sl in (6.75, 14, 20, 45, 57.75, 95):
            for f in (0.0, 0.05, 0.15, 0.3, 0.5):
                prof = parabola if f == 0 else smoothed(f * sl / pb.kt_ref / 2)
                s = sl / pb.kt_ref; half = s / 2 if f == 0 else prof.support(0.3, s)
                e = half_edges(s, pb.cfg, half_support=half)
                if f:
                    e = np.unique(np.r_[e, -(s / 2 - f * s / 2)]); e = e[np.r_[True, np.diff(e) > 1e-6]]
                o = solve(pb, 0.3, sl, profile=prof, edges=e); m = o["modes"]; i = m.index(f"b{pb.b_inc}")
                res = ""
                if sl <= 20:
                    _, _, (near, far, l2), _, _ = direct(pb, 0.3, sl, profile=prof)
                    res = f", near-edge {near:.1e}, away {far:.1e}, L2 {l2:.1e}"
                else:
                    near = far = l2 = float("nan")
                P(f"  {case} H0 0.3 s/l {sl} f {f}: partner {par} {o['T'][i, m.index(par)]:.5f}, same {o['T'][i, i]:.5f}, "
                  f"radiated {o['rad'][i]:.5f}{res}")
                rows.append([case, 0.3, sl, f"smooth_f{f}", 5, 0, near, far, l2] + list(o["T"][i]))
    with open(os.path.join(OUT, "edge.csv"), "w") as fh:
        fh.write("# " + header("PZT4_CLEVITE") + "; T columns in ascending-k order of the trapped modes\n")
        w = csv.writer(fh); w.writerow("case H0 s_over_lambda profile p levels near away L2 T...".split()); w.writerows(rows)

if __name__ == "__main__":
    main()
