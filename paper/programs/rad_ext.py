"""Direct radiation accounting (PML absorption in the dip domain + non-guided flux through the end planes) at
the long-dip optimum and a near-cut-off case, compared with the power deficit 1 - sum(T) - sum(R).
Same method as code/thermo_inclined/wp4/radiation.py, generalised to an arbitrary frequency ratio, on the scan mesh (SCAN).
usage: python3 rad_ext.py x34 0.9206 58.6 [0.3]"""
import sys, json, os, numpy as np
from pcommon import *
import radiation as RAD0
RS = RAD0.RS
def run(case, r, sl, H0=0.3, cfg=None):
    a = At("CLEVITE", case, r)
    pb = a.pb; md = pb.md; mesh = pb.mesh; s = sl / pb.kt_ref; Om = pb.Om
    lab = f"b{a.inc}"; inc = [i for i in pb.fp if pb.lab[i] == lab][0]
    with layer(a.q):
        dip = F.Dip2D(mesh, QM, H0, s, pb.cfg["margin"], pb.cfg["epu"])
        out, info = F.scatter(dip, md, Om, inc_left=[inc]); w = out[0]["w"]
        pm = mesh.pml.copy(); m2 = RS.mesh_of(pb.cfg); zero = [(0 * Q, 0 * M) for Q, M in QM]
        m2.mat = np.where(pm, mesh.mat, 2)
        d3 = F.Dip2D(m2, QM + [zero[0]], H0, s, pb.cfg["margin"], pb.cfg["epu"]); A_pml = d3.assemble(Om)
    Pi = md.P[inc]; P_abs = -0.5 * Om * np.imag(np.vdot(w, A_pml @ w))
    f = md.fwd; Wf, Wb, Ff, Fb = md.W[:, f], md.W[:, ~f], md.F[:, f], md.F[:, ~f]
    fi = list(np.where(f)[0]); bi = list(np.where(~f)[0]); j = fi.index(inc)
    ab = np.array([out[0]["refl"][n] for n in bi]); af = np.array([out[0]["trans"][n] for n in fi])
    WL = Wf[:, j] + Wb @ ab; FL = Ff[:, j] + Fb @ ab; WR = Wf @ af; FR = Ff @ af
    flux = lambda W, Fv: 0.5 * Om * np.imag(np.vdot(W, Fv))
    in_left, out_right = flux(WL, FL), flux(WR, FR)
    guided_T = sum(abs(out[0]["trans"][n])**2 * md.P[n] for n in pb.fp)
    guided_R = sum(abs(out[0]["refl"][n])**2 * abs(md.P[n]) for n in pb.bp)
    nong_R = out_right - guided_T; nong_L = Pi - in_left - guided_R
    direct = (P_abs + nong_R + nong_L) / Pi; deficit = 1 - (guided_T + guided_R) / Pi
    bal = (in_left - out_right - P_abs) / Pi
    return dict(case=case, r=r, s_over_lambda0=sl, H0=H0, n_trapped=len(pb.fp), pml_absorption=float(P_abs/Pi),
                nonguided_right=float(nong_R/Pi), nonguided_left=float(nong_L/Pi), direct=float(direct), deficit=float(deficit),
                closure=float(direct-deficit), balance=float(bal), T_trapped_sum=float(guided_T/Pi), R_trapped_sum=float(guided_R/Pi),
                dofs=int(len(w)))
if __name__ == "__main__":
    case, r, sl = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    res = run(case, r, sl); print(json.dumps(res, indent=1))
    fn = os.path.join(DATA, "radiation_ext.json"); d = json.load(open(fn)) if os.path.exists(fn) else {}
    d[f"{case}_r{r}_s{sl}"] = res; json.dump(d, open(fn, "w"), indent=1)
