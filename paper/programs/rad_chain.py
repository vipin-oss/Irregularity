"""Direct radiation accounting without a global factorisation: the full (non-mirrored) element-column chain is built by
successive Schur elimination, the face fields are recovered by back-substitution, and the power absorbed by the PML elements
is evaluated column by column.  Direct radiated power = PML absorption + non-guided flux through the two end planes.
Checked against rad_ext.py (global sparse solve) on a short dip.
usage: python3 rad_chain.py case r s_over_lambda0  -> appends to data/radiation_chain.json"""
import sys, os, json, copy, time, numpy as np, scipy.sparse.linalg as spla
from pcommon import *
import core
RS = core.RS

def run(case, r, sl, H0=0.3, verbose=False):
    a = At("CLEVITE", case, r); pb = a.pb; md = pb.md; Om = pb.Om; s = sl / pb.kt_ref; nb = pb.nb
    with layer(a.q):
        zero = [(0 * Q, 0 * M) for Q, M in QM]
        QM.append(zero[0])                                         # material index len(QM)-1: zero (used to isolate the PML)
        m2 = RS.mesh_of(pb.cfg); m2.mat = np.where(m2.pml, pb.mesh.mat, len(QM) - 1)
        pb2 = copy.copy(pb); pb2.mesh = m2
        eh = core.half_edges(s, pb.cfg, half_support=s / 2)
        edges = np.concatenate([eh, -eh[::-1][1:]])
        depth = lambda x: core.parabola(x, H0, s)
        cols = list(zip(edges[:-1], edges[1:])); nc = len(cols)
        bnd = np.concatenate([pb.L, pb.R])
        def colmat(xa, xb):
            A = pb.column_matrix(xa, xb, depth)
            AI = A[pb.I]; Aii = AI[:, pb.I].tocsc(); Aib = AI[:, bnd].toarray()
            AB = A[bnd]; Abi = AB[:, pb.I]; Abb = AB[:, bnd].toarray()
            X = spla.splu(Aii, permc_spec="COLAMD").solve(Aib)
            return Abb - Abi @ X, X
        t0 = time.time()
        Zc = []; pref = []; Z = None
        for c, (xa, xb) in enumerate(cols):
            Zk, _ = colmat(xa, xb); Zc.append(Zk)
            Z = Zk if Z is None else F.cascade([Z, Zk]); pref.append(Z)
            if verbose and c % 20 == 0: print("pass1", c, "/", nc, round(time.time() - t0), "s", flush=True)
        Zt = Z.copy(); Zt[:nb, :nb] += pb.DL; Zt[nb:, nb:] -= pb.DR
        jinc = pb.fi.index([i for i in pb.fp if pb.lab[i] == f"b{a.inc}"][0]); inc = pb.fi[jinc]
        rhs = np.zeros(2 * nb, complex); rhs[:nb] = -(pb.Ff - pb.DL @ pb.Wf)[:, jinc]
        sol = np.linalg.solve(Zt, rhs); wL, wR = sol[:nb], sol[nb:]
        # fluxes at the two ends (incident mode inc from the left)
        aR = pb.Wfi @ wR; aL = pb.Wbi @ (wL - pb.Wf[:, jinc])
        Pi = md.P[inc]
        WL = wL; FL = pb.Ff[:, jinc] + pb.Fb @ aL; WR = wR; FR = pb.Ff @ aR
        flux = lambda W, Fv: 0.5 * Om * np.imag(np.vdot(W, Fv))
        in_left, out_right = flux(WL, FL), flux(WR, FR)
        guided_T = sum(abs(aR[pb.fi.index(n)])**2 * md.P[n] for n in pb.fp)
        guided_R = sum(abs(aL[pb.bi.index(n)])**2 * abs(md.P[n]) for n in pb.bp)
        nong_R = out_right - guided_T; nong_L = Pi - in_left - guided_R
        # back-substitution of the face fields and PML absorption
        faces = [None] * (nc + 1); faces[0] = wL; faces[nc] = wR
        for c in range(nc - 1, 0, -1):
            Z1 = pref[c - 1]; Z2 = Zc[c]; n = nb
            uL, uR = faces[0], faces[c + 1]
            faces[c] = -np.linalg.solve(Z1[n:, n:] + Z2[:n, :n], Z1[n:, :n] @ uL + Z2[:n, n:] @ uR)
            # for the next (shorter) prefix the right end is faces[c]; the left end stays wL
        P_abs = 0.0
        for c, (xa, xb) in enumerate(cols):
            A = pb2.column_matrix(xa, xb, depth)
            AI = A[pb.I]; Aii = AI[:, pb.I].tocsc(); Aib = AI[:, bnd].toarray()
            # the interior must be recovered with the FULL operator, not the PML-only one
            Afull = pb.column_matrix(xa, xb, depth); AIf = Afull[pb.I]
            X = spla.splu(AIf[:, pb.I].tocsc(), permc_spec="COLAMD").solve(AIf[:, bnd].toarray())
            wb = np.concatenate([faces[c], faces[c + 1]]); wi = -X @ wb
            w = np.zeros(pb.N, complex); w[pb.L] = faces[c]; w[pb.R] = faces[c + 1]; w[pb.I] = wi
            P_abs += -0.5 * Om * np.imag(np.vdot(w, A @ w))
            if verbose and c % 20 == 0: print("pass2", c, "/", nc, round(time.time() - t0), "s", flush=True)
        QM.pop()
    bal = (in_left - out_right - P_abs) / Pi; direct = (P_abs + nong_R + nong_L) / Pi; deficit = 1 - (guided_T + guided_R) / Pi
    return dict(case=case, r=r, s_over_lambda0=sl, H0=H0, n_trapped=len(pb.fp), columns=nc, face_dofs=int(nb),
                pml_absorption=float(P_abs / Pi), nonguided_right=float(nong_R / Pi), nonguided_left=float(nong_L / Pi),
                direct=float(direct), deficit=float(deficit), closure=float(direct - deficit), balance=float(bal),
                T_trapped_sum=float(guided_T / Pi), R_trapped_sum=float(guided_R / Pi), seconds=round(time.time() - t0))

if __name__ == "__main__":
    case, r, sl = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    res = run(case, r, sl, verbose=True); print(json.dumps(res, indent=1))
    fn = os.path.join(DATA, "radiation_chain.json"); d = json.load(open(fn)) if os.path.exists(fn) else {}
    d[f"{case}_r{r}_s{sl}"] = res; json.dump(d, open(fn, "w"), indent=1)
