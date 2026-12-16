"""Checks of the free-plate SH option before the Kubrusly benchmark (paper 2 validation step).
(a) flat-plate SH dispersion against omega^2 = c_T^2 (k^2 + (n pi / h)^2), and the clamped-bottom variant against the
    existing code path (fe2d.safe_matrices on an isotropic strip, all five fields, couplings zero);
(b) power balance and reciprocity of the plate scattering results; fe2d.scatter and scatter2 agree;
(c) polynomial order, element size and corner refinement; continuity of the vertical step with the limit l -> 0.
Output: out/check_free_plate.txt"""
import os, sys, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shplate as S
F = S.F
OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)
lines = []
def P(s=""): lines.append(s); print(s, flush=True)
H_MM, CT = 8.0, 3111.0
def Om_of(f_hz): return 2 * np.pi * f_hz * H_MM * 1e-3 / CT
P("Free-plate SH checks.  Aluminium plate h = 8 mm, c_T = 3111 m/s, rho = 2698 kg/m^3 (Kubrusly 2019, p. 6).")
P("Lengths in units of h; Omega = omega h / c_T (367 kHz -> %.6f)." % Om_of(367e3))
P()
# (a) dispersion -----------------------------------------------------------------------------------------------
P("(a) Flat free plate: SAFE wavenumbers on the port mesh vs closed form k_n = sqrt(Omega^2 - (n pi)^2)")
for p, ny in ((6, 2), (8, 3), (10, 3)):
    pl = S.Plate(0.0, 0.0, 2.0, p=p, ny=ny, corner=(0, 0.3))
    worst = 0; rows = []
    for Om in (1.0, 3.5, Om_of(311e3), Om_of(367e3), 8.0, 12.0):
        md = F.Modes(pl.port_matrices(), Om)
        for i in np.where(md.prop & md.fwd)[0]:
            n = S.sh_label(md, i); ke = np.sqrt(Om**2 - (n * np.pi)**2); err = abs(md.k[i].real - ke) / ke
            worst = max(worst, err); rows.append((Om, n, md.k[i].real, ke, err))
    P(f"  p = {p}, rows = {ny}: max relative error {worst:.2e} over {len(rows)} propagating modes (Omega up to 12, n up to {max(r[1] for r in rows)})")
    if p == 8:
        for Om, n, k, ke, err in rows:
            if abs(Om - Om_of(367e3)) < 1e-9 or abs(Om - Om_of(311e3)) < 1e-9:
                P(f"    Omega = {Om:.5f}  SH{n}: k = {k:.12f}  exact {ke:.12f}  rel. err {err:.1e}")
P()
P("(a2) Clamped bottom, same port mesh: scalar module vs the existing code path fe2d.safe_matrices (5 fields,")
P("     isotropic strip, e = h = 0, eps and mu small but nonzero so that phi and psi stay decoupled and regular)")
rho, cT, cL = 2698.0, 3111.0, 6320.0; mu = rho * cT**2; lam = rho * cL**2 - 2 * mu
dl = np.eye(3); C = np.einsum("ij,kl->ijkl", dl, dl) * lam + mu * (np.einsum("ik,jl->ijkl", dl, dl) + np.einsum("il,jk->ijkl", dl, dl))
tAl = dict(C=C, e=np.zeros((3, 3, 3)), h=np.zeros((3, 3, 3)), eps=8.85e-12 * np.eye(3), mu=4e-7 * np.pi * np.eye(3), rho=rho)
cref = 6000.0; QM = [F.qmat(tAl, cref), F.qmat(tAl, cref)]
for p, nL in ((8, 3),):
    mesh = F.Mesh1D(p, nL, 0, 0, 0.0, 1.0, 0.0, closed=True)
    pl = S.Plate(0.0, 0.0, 2.0, p=p, ny=nL, corner=(0, 0.3), bottom="clamped")
    worst = 0
    for Om in (Om_of(311e3), Om_of(367e3), 9.0):
        Om_fe = Om * cT / cref
        mdf = F.Modes(F.safe_matrices(mesh, QM), Om_fe); mds = F.Modes(pl.port_matrices(), Om)
        u3 = [i for i in np.where(mdf.prop & mdf.fwd)[0] if np.sum(abs(mdf.W[:, i].reshape(-1, 5)[:, 2])**2) > 0.999]
        kf = sorted(mdf.k[u3].real); ks = sorted(mds.k[np.where(mds.prop & mds.fwd)[0]].real)
        ke = sorted(np.sqrt(Om**2 - ((n + 0.5) * np.pi)**2) for n in range(10) if (n + 0.5) * np.pi < Om)
        d = max(abs(a - b) / b for a, b in zip(kf, ks)); worst = max(worst, d)
        P(f"  Omega = {Om:.5f}: fe2d SH-family k = {np.round(kf, 10)}; scalar module k = {np.round(ks, 10)}; exact (n+1/2)pi: {np.round(ke, 10)}")
    P(f"  max relative difference fe2d vs scalar module: {worst:.1e}")
P()
# (b) power balance, reciprocity -------------------------------------------------------------------------------
P("(b) Power balance (sum of flux-normalised |r|^2 + |t|^2 - 1) and reciprocity (max over mode pairs of")
P("    ||S_mn| - |S_nm||, left and right incidence), 25% and 75% depth, three frequencies")
def recip_trap(o):
    L = {r["inc"]: r for r in o["res"] if r["side"] == "L"}; R = {r["inc"]: r for r in o["res"] if r["side"] == "R"}
    e = 0
    for m in L:
        for n in L:
            e = max(e, abs(abs(L[m]["t"][n]) - abs(R[n]["t"][m])), abs(abs(L[m]["r"][n]) - abs(L[n]["r"][m])))
    return e
def recip_edge(o):
    L = {r["inc"]: r for r in o["res"] if r["side"] == "L"}; R = {r["inc"]: r for r in o["res"] if r["side"] == "R"}
    e = 0
    for m in L:
        for n in R:
            e = max(e, abs(abs(L[m]["t"][n]) - abs(R[n]["t"][m])))
        for n in L: e = max(e, abs(abs(L[m]["r"][n]) - abs(L[n]["r"][m])))
    for m in R:
        for n in R: e = max(e, abs(abs(R[m]["r"][n]) - abs(R[n]["r"][m])))
    return e
def bal(o): return max(abs(sum(abs(v)**2 for v in r["r"].values()) + sum(abs(v)**2 for v in r["t"].values()) - 1) for r in o["res"])
wb = wr = 0
for d in (0.25, 0.75):
    for ell in (0.0, 0.175, 1.0, 4.25):
        for f in (270e3, 367e3, 450e3):
            Om = Om_of(f)
            o = S.solve(S.Plate(d, ell, 150 / 8, p=8), Om, inc=("L", "R")); b1, r1 = bal(o), recip_trap(o)
            e = S.solve_edge(S.Plate(d, ell, 0, p=8, kind="edge"), Om); b2, r2 = bal(e), recip_edge(e)
            wb = max(wb, b1, b2); wr = max(wr, r1, r2)
            P(f"  depth {d:4.2f} l/h {ell:5.3f} f {f/1e3:5.0f} kHz | trapezoid: balance {b1:.1e} reciprocity {r1:.1e} | single edge: balance {b2:.1e} reciprocity {r2:.1e}")
P(f"  worst: balance {wb:.1e}, reciprocity {wr:.1e}")
pl = S.Plate(0.75, 0.5, 150 / 8, p=8); Om = Om_of(367e3)
md = F.Modes(pl.port_matrices(), Om); fp = list(np.where(md.prop & md.fwd)[0])
o1, _ = F.scatter(S._Dip(pl), md, Om, inc_left=fp); A = pl.assemble(Om)
o2 = S.scatter2(A, pl.left_k, pl.right_k, md, md, inc_left=fp)
dmax = max(abs(o1[c]["trans"][j] - o2[c]["trans"][j]) for c in range(len(fp)) for j in o1[c]["trans"])
P(f"  fe2d.scatter (existing) vs scatter2 (two port sections) on the same trapezoid: max amplitude difference {dmax:.1e}")
P()
# (c) mesh -------------------------------------------------------------------------------------------------------
P("(c) Single thinning edge at 367 kHz, SH1 incident from the thick side.  Quantities: R11 = |r_11|, R10 = surface")
P("    ratio |u_3 of reflected SH0| / |u_3 of incident SH1| at x2 = 0, T1 = flux-normalised |t| into the first thin mode.")
P("    Reference: p = 12, hx = 0.25, corner levels 5.  Differences are absolute.")
Om = Om_of(367e3)
def q(pl):
    e = S.solve_edge(pl, Om); r = [x for x in e["res"] if x["side"] == "L" and x["inc"] == 1][0]
    t0 = abs(r["t"][0]); return np.array([abs(r["r"][1]), abs(r["Rs"][0]), t0]), e["ndof"]
cases = [(0.25, 0.0), (0.25, 0.175), (0.75, 0.0), (0.75, 0.525), (0.75, 2.5)]
for d, ell in cases:
    ref, nref = q(S.Plate(d, ell, 0, p=12, hx=0.25, corner=(5, 0.3), kind="edge"))
    P(f"  depth {d}, l/h = {ell} (l/lambda = {ell * 0.8:.3f}): reference R11 {ref[0]:.6f}  R10 {ref[1]:.6f}  T10 {ref[2]:.6f}  ({nref} dof)")
    for lab, kw in [("p=6 ", dict(p=6)), ("p=8 ", dict(p=8)), ("p=10", dict(p=10)),
                    ("hx=0.6", dict(p=8, hx=0.6)), ("hx=0.25", dict(p=8, hx=0.25)),
                    ("corner 0", dict(p=8, corner=(0, 0.3))), ("corner 1", dict(p=8, corner=(1, 0.3))),
                    ("corner 2", dict(p=8, corner=(2, 0.3))), ("corner 3", dict(p=8, corner=(3, 0.3))), ("corner 5", dict(p=8, corner=(5, 0.3)))]:
        kw2 = dict(hx=0.4, corner=(3, 0.3)); kw2.update(kw)
        v, n = q(S.Plate(d, ell, 0, kind="edge", **kw2))
        P(f"    {lab:9s} ({n:6d} dof): dR11 {v[0]-ref[0]:+.1e}  dR10 {v[1]-ref[1]:+.1e}  dT10 {v[2]-ref[2]:+.1e}")
P()
P("    Step (l = 0, two-stratum mesh) vs the column mesh with a very steep taper (l -> 0), p = 8, corner levels 3:")
for d in (0.25, 0.75):
    v0, _ = q(S.Plate(d, 0.0, 0, p=8, kind="edge"))
    for ell in (0.05, 0.01, 0.002):
        v, _ = q(S.Plate(d, ell, 0, p=8, kind="edge"))
        P(f"    depth {d}: l/h = {ell:6.3f}: R11 {v[0]:.5f} R10 {v[1]:.5f} T10 {v[2]:.5f}   step: R11 {v0[0]:.5f} R10 {v0[1]:.5f} T10 {v0[2]:.5f}")
open(os.path.join(OUT, "check_free_plate.txt"), "w").write("\n".join(lines) + "\n")
