"""WP4-D: radiated power evaluated from fluxes, independently of "1 - guided".  -> out/radiation.txt
P_rad(direct) = power absorbed by the PML elements inside the dip domain + non-guided flux through the two end planes."""
import numpy as np
from core import *
from common4 import *

def run(case, H0, sl):
    pb = Problem(case, FINE); md = pb.md; mesh = pb.mesh; s = sl / pb.kt_ref
    inc = [i for i in pb.fp if pb.lab[i] == f"b{pb.b_inc}"][0]
    dip = F.Dip2D(mesh, QM, H0, s, pb.cfg["margin"], pb.cfg["epu"])
    out, info = F.scatter(dip, md, pb.Om, inc_left=[inc]); w = out[0]["w"]; Om = pb.Om
    Pi = md.P[inc]
    # PML-only matrix: assemble with the non-PML materials zeroed
    zero = [(0 * Q, 0 * M) for Q, M in QM]
    class P_(F.Dip2D): pass
    pm = mesh.pml.copy()
    m2 = RS.mesh_of(FINE); keep = np.nonzero(pm)[0]
    d2 = F.Dip2D(mesh, QM, H0, s, pb.cfg["margin"], pb.cfg["epu"])
    A_full = d2.assemble(Om)
    m2.mat = np.where(pm, mesh.mat, 2)
    d3 = F.Dip2D(m2, QM + [zero[0]], H0, s, pb.cfg["margin"], pb.cfg["epu"]); A_pml = d3.assemble(Om)
    # time-averaged power entering a region = (Om/2) Im(w^H A_region w) with the sign fixed below on the incident wave
    P_abs = -0.5 * Om * np.imag(np.vdot(w, A_pml @ w))
    f = md.fwd; Wf, Wb, Ff, Fb = md.W[:, f], md.W[:, ~f], md.F[:, f], md.F[:, ~f]
    fi = list(np.where(f)[0]); bi = list(np.where(~f)[0]); j = fi.index(inc)
    ab = np.array([out[0]["refl"][n] for n in bi]); af = np.array([out[0]["trans"][n] for n in fi])
    WL = Wf[:, j] + Wb @ ab; FL = Ff[:, j] + Fb @ ab; WR = Wf @ af; FR = Ff @ af
    flux = lambda W, Fv: 0.5 * Om * np.imag(np.vdot(W, Fv))
    in_left, out_right = flux(WL, FL), flux(WR, FR)
    guided_T = sum(abs(out[0]["trans"][n])**2 * md.P[n] for n in pb.fp)
    guided_R = sum(abs(out[0]["refl"][n])**2 * abs(md.P[n]) for n in pb.bp)
    nong = (out_right - guided_T) + (Pi - in_left - guided_R)
    direct = (P_abs + nong) / Pi; inferred = 1 - (guided_T + guided_R) / Pi
    bal = (in_left - out_right - P_abs) / Pi
    return (f"{case} H0 {H0} s/l {sl}: inferred radiated {inferred:.5f} | direct: PML absorption {P_abs/Pi:.5f} + "
            f"non-guided end flux {nong/Pi:+.5f} = {direct:.5f} | flux balance of the dip domain (in - out - absorbed) {bal:+.1e}")

if __name__ == "__main__":
    import sys
    lines = [header("PZT4_CLEVITE", "gamma 45 deg, heat off; FINE mesh")]
    for case, H0, sl in (("x12", 0.3, 5), ("x12", 0.3, 8), ("x34", 0.3, 5), ("x34", 0.3, 8), ("x34", 0.3, 20), ("x34", 0.1, 5), ("liu075", 0.3, 5), ("iso05", 0.3, 5)):
        lines.append(run(case, H0, sl)); print(lines[-1], flush=True)
        open(os.path.join(OUT, "radiation.txt"), "w").write("\n".join(lines) + "\n")
