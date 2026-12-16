"""Step 2: three-way comparison for N = 2 (direct / nodal Schur / modal full-trace / trapped-mode cascade).
Run: python3 array_compare.py  ->  out/array/compare3.txt, out/array/compare3.json
Gaps in units of lambda0 = h / kt_ref (wavelength of the incident mode at the reference frequency Omega0 of the pair,
paper-1 convention).  Absolute errors only."""
import os, sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A
A.SL_HALF = 5.0
GAPS = (0.1, 1.0, 10.0)
CASES = ("low", "up", "low_half")
out = []; L = []
def P(s): L.append(s); print(s, flush=True)
P("Step 2: N = 2 dips, set A, H0/h = 0.3, gamma 45 deg, heat off, wp4 SCAN mesh (p 5).  Planes: outer dip edges.")
P("t = flux-normalised complex transmission of the incident mode into each trapped mode (pb.fp order: increasing Re k);")
P("R = reflected power summed over trapped modes; rad = 1 - sum T - sum R (inferred radiation into the substrate).")
P("Differences are absolute, against (i) direct: max over outgoing trapped modes of |dt|, |dr|, and |d rad|.")
for name in CASES:
    pb, sl, inc, par = A.case(name); s = sl / pb.kt_ref; lam0 = 1 / pb.kt_ref
    Zd = A.dip_Z(pb, s); Sd = A.dip_S(pb, Zd)
    t1, r1 = A.flux(pb, Sd); one = A.summary(t1, r1)
    lab = [pb.lab[i] for i in pb.fp]
    P(f"\ncase {name}: Omega {pb.Om:.6f}, s/lambda0 {sl}, s/h {s:.4f}, lambda0/h {lam0:.4f}, trapped {lab}, incident {lab[inc]}, partner {lab[par]}")
    P(f"  one dip: T {np.round(one['T'][inc], 6).tolist()}, R {one['R'][inc].sum():.2e}, rad {one['rad'][inc]:.6f}")
    for gl in GAPS:
        g = gl * lam0; res = {}
        S = {}
        t0 = time.time(); S["direct"], info = A.solve_direct(pb, s, g); tdir = time.time() - t0
        S["schur"] = A.solve_schur(pb, Zd, s, g)
        S["modal"] = A.cascade_modal(pb, Sd, g)
        S["trapped"] = A.cascade_modal(pb, Sd, g, trapped=True)
        for k, v in S.items():
            t, r = A.flux(pb, v); res[k] = A.summary(t, r)
        P(f"  g/lambda0 {gl:5.2f} (g/h {g:.4f}, L = s + g = {s + g:.4f} h); direct: {info['ndof']} dof, {tdir:.0f} s, LU relative residual {info['rel_residual']:.1e}, smallest element {info['min_width']:.3f} h")
        for k in ("direct", "schur", "modal", "trapped"):
            q = res[k]; tt = q["t"][inc]
            P(f"    {k:8s} t = " + ", ".join(f"{z.real:+.6f}{z.imag:+.6f}i" for z in tt) +
              f" | T = " + " ".join(f"{x:.6f}" for x in q["T"][inc]) + f" | R {q['R'][inc].sum():.2e} | rad {q['rad'][inc]:.6f}")
        for k in ("schur", "modal", "trapped"):
            d = res[k]; b = res["direct"]
            P(f"    {k:8s} - direct: |dt| {np.abs(d['t'][inc] - b['t'][inc]).max():.2e}, |dr| {np.abs(d['r'][inc] - b['r'][inc]).max():.2e}, "
              f"|dT| {np.abs(d['T'][inc] - b['T'][inc]).max():.2e}, |d rad| {abs(d['rad'][inc] - b['rad'][inc]):.2e}")
        out.append(dict(case=name, Omega=pb.Om, s_over_lambda0=sl, g_over_lambda0=gl, g=g, lambda0=lam0, modes=lab, inc=inc, partner=par,
                        ndof=info["ndof"], t_direct_s=tdir, lu_rel_residual=float(info["rel_residual"]),
                        **{f"{k}_{q}": [[z.real, z.imag] for z in res[k][q][inc]] for k in res for q in ("t", "r")},
                        **{f"{k}_rad": float(res[k]["rad"][inc]) for k in res}))
json.dump(out, open(os.path.join(A.OUT, "compare3.json"), "w"), indent=1)
open(os.path.join(A.OUT, "compare3.txt"), "w").write("\n".join(L) + "\n")
