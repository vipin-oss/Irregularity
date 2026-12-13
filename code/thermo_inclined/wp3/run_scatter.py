"""WP3 part B: multimode scattering of trapped modes by the parabolic interface dip (heat off, gamma = 45 deg).
Usage: python3 run_scatter.py CASE        CASE in FREQ (below) -> out/scatter_CASE.txt, out/scatter_CASE.csv
       python3 run_scatter.py convergence -> out/scatter_convergence.txt
Data set PZT4_CLEVITE (layer) / CoFe2O4 (substrate); dT = 0; lengths in units of h.
Each frequency is fixed by one point (k~, c/cL) of the PZT4_CLEVITE gamma-45 dispersion branches (wp2/out).
Branch labels b0, b1, ... are the adiabatic (sorted) branch indices of the flat guide at the same k~.
Power fractions use the time-averaged x1 power of each trapped mode; 'radiated' = 1 - sum over trapped modes
(energy carried into the substrate continuum, absorbed in the PML).  WKB = single-mode adiabatic phase
s * int_0^1 (k_loc(t) - k0) dt with k_loc the local flat-guide wavenumber of the same adiabatic branch
(followed by MAC) at layer thickness 1 + H0 (1 - t^2)."""
import sys, time, csv
from common3 import *
import fe2d as F
DS = "PZT4_CLEVITE"
FREQ = {"iso05": (1, 0.500, 0.969940), "liu075": (1, 0.750, 0.953464), "x12": (1, 0.9275, 0.935043),
        "liu10": (2, 1.000, 0.969214), "x34": (3, 1.1325, 1.067052)}
SOVERL = {"iso05": (5, 20), "liu075": (5, 20, 100), "x12": (5, 20, 100), "liu10": (5, 20), "x34": (5, 20)}
H0S = (0.1, 0.3)
BASE = dict(p=6, nL=2, nS=6, nP=4, Ls=3.0, Lp=2.0, beta=3.0, epu=2.0, margin=1.0)
tL, tS = media3(45, DS); QM = [F.qmat(tL, CL), F.qmat(tS, CL)]

def load_branches():
    rows = list(csv.DictReader(open(os.path.join(HERE3, "..", "wp2", "out", "pzt4c_map_g45.csv"))))
    br = {}
    for r in rows:
        br.setdefault(int(r["branch"]), []).append((float(r["k_tilde"]), float(r["c_over_cL"])))
    return {b: np.array(v) for b, v in br.items()}
BR = load_branches()
def label(kt, c):
    n = 0
    for b, a in BR.items():
        if kt >= a[0, 0] - 1e-9 and np.interp(kt, a[:, 0], a[:, 1]) < c * (1 - 1e-4): n += 1
    return n

def mesh_of(cfg, closed=False, dint=0.0):
    return F.Mesh1D(cfg["p"], cfg["nL"], cfg["nS"], cfg["nP"], cfg["Ls"], cfg["Lp"], cfg["beta"], closed=closed, dint=dint)

def trapped(md):
    f = [i for i in np.where(md.prop & md.fwd)[0]]
    return sorted(f, key=lambda i: md.k[i].real)

def macw(a, b):
    ua, ub = a.reshape(-1, F.NF)[:, :3].ravel(), b.reshape(-1, F.NF)[:, :3].ravel()
    return abs(np.vdot(ua, ub))**2 / (np.vdot(ua, ua).real * np.vdot(ub, ub).real)

def wkb_phase(cfg, Om, H0, md0, m, n=12):
    """single-mode adiabatic phase per unit s, and the local k along the branch of mode m."""
    t, w = np.polynomial.legendre.leggauss(n); t = (t + 1) / 2; w = w / 2
    order = np.argsort(1 - t**2)
    k0 = md0.k[m].real; Wprev = md0.W[:, m]; kl = np.zeros(n); dprev = 0.0; minmac = 1.0
    for i in order:
        d = H0 * (1 - t[i]**2)
        # follow in small increments of d so that the MAC link stays unambiguous
        for dd in np.linspace(dprev, d, max(2, int(np.ceil((d - dprev) / 0.01)) + 1))[1:]:
            mdl = F.Modes(F.safe_matrices(mesh_of(cfg, dint=dd), QM), Om)
            cand = trapped(mdl)
            macs = [macw(Wprev, mdl.W[:, j]) for j in cand]
            j = cand[int(np.argmax(macs))]; srt = sorted(macs)
            minmac = min(minmac, max(macs)); Wprev = mdl.W[:, j]; kcur = mdl.k[j].real
            if len(srt) > 1 and srt[-2] > 0.5 * srt[-1]:
                raise RuntimeError(f"WKB tracking ambiguous at d={dd:.4f}")
        kl[i] = kcur; dprev = d
    return np.sum(w * (kl - k0)), kl, t, minmac

def power_table(md, o, m, fp, bp):
    Pm = abs(md.P[m])
    T = {n: abs(o["trans"][n])**2 * abs(md.P[n]) / Pm for n in fp}
    R = {n: abs(o["refl"][n])**2 * abs(md.P[n]) / Pm for n in bp}
    return T, R

def run_case(name):
    b_inc, kt_inc, c_inc = FREQ[name]; Om = 2 * np.pi * kt_inc * c_inc
    lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
    P(header(DS, "gamma 45 deg, heat off, dT = 0; lengths in units of h"))
    P(f"case {name}: frequency fixed by branch b{b_inc} at k~ = {kt_inc} (c/cL = {c_inc}); Omega = omega h / cL = {Om:.8f}")
    P(f"mesh: {BASE}")
    cfg = BASE; mesh = mesh_of(cfg); md = F.Modes(F.safe_matrices(mesh, QM), Om)
    fp = trapped(md); pr = md.pair(); bp = [pr[i] for i in fp]
    lab = {i: f"b{label(md.k[i].real/(2*np.pi), Om/md.k[i].real)}" for i in fp}
    for i in fp: lab[pr[i]] = lab[i]
    P("trapped modes of the flat guide at this frequency: " + "; ".join(
        f"{lab[i]}: k~ {md.k[i].real/(2*np.pi):.6f}, c/cL {Om/md.k[i].real:.6f}" for i in fp))
    inc = [i for i in fp if lab[i] == f"b{b_inc}"][0]
    P(f"incident mode for the WKB comparison: {lab[inc]} (k~ {md.k[inc].real/(2*np.pi):.6f}); all trapped modes are also sent in")
    rows = []
    # discretization floor: flat guide (H0 = 0), same mesh density
    o0, _ = F.scatter(F.Dip2D(mesh, QM, 0.0, 5 / kt_inc, cfg["margin"], cfg["epu"]), md, Om, inc_left=fp)
    floor = max(max(abs(a) * np.sqrt(abs(md.P[n] / md.P[o["inc"]])) for n, a in list(o["refl"].items()) + list(o["trans"].items())
                    if md.prop[n] and n != o["inc"]) for o in o0)
    L0 = 5 / kt_inc + 2 * cfg["margin"]
    ph0 = max(abs(np.angle(o["trans"][o["inc"]] / np.exp(1j * md.k[o["inc"]] * L0))) for o in o0)
    P(f"flat-guide check (H0 = 0, length {L0:.3f}): largest spurious trapped amplitude {floor:.1e}, largest phase error {ph0:.1e} rad")
    for H0 in H0S:
        tw = time.time(); wk, kl, tt, mm = wkb_phase(cfg, Om, H0, md, inc)
        P(f"H0 = {H0}: local k~ of {lab[inc]} from edge to centre: {kl[np.argsort(1-tt**2)][0]/(2*np.pi):.5f} ... {kl.max()/(2*np.pi):.5f} "
          f"(min tracking MAC {mm:.3f}); WKB phase per unit s = {wk:.6f} ({time.time()-tw:.0f} s)")
        for sl in SOVERL[name]:
            s = sl / kt_inc; t0 = time.time()
            if sl <= 5:
                dip = F.Dip2D(mesh, QM, H0, s, cfg["margin"], cfg["epu"])
                out, info = F.scatter(dip, md, Om, inc_left=fp, inc_right=bp)
                res = F.residuals(dip, out[fp.index(inc)]["w"], mesh.nL)
                method = f"direct ({info['ndof']} dof)"
            else:
                out, info = F.scatter_schur(mesh, QM, H0, s, cfg["margin"], cfg["epu"], md, Om, inc_left=fp, inc_right=bp)
                res = None; method = f"Schur cascade ({info['nchunks']} sub-domains)"
            L = s + 2 * cfg["margin"]
            c = {i: md.recip(i, pr[i]) for i in fp}
            rec = max(abs(out[a]["trans"][q] * c[q] - out[len(fp) + bq]["trans"][pr[m_]] * c[m_])
                      for a, m_ in enumerate(fp) for bq, q in enumerate(fp)) / max(abs(out[a]["trans"][q] * c[q]) for a in range(len(fp)) for q in fp)
            P(f"  H0 {H0}, s/lambda {sl} (s = {s:.4f}): {method}, {time.time()-t0:.0f} s; reciprocity error {rec:.1e}"
              + (f"; BC residuals: interface {res[0]:.1e} (dip-edge kinks {res[1]:.1e}), surface {res[2]:.1e}" if res else ""))
            for a, m_ in enumerate(fp):
                T, R = power_table(md, out[a], m_, fp, bp)
                rad = 1 - sum(T.values()) - sum(R.values())
                ph = np.angle(out[a]["trans"][m_] / np.exp(1j * md.k[m_] * L))
                P(f"    incident {lab[m_]}: T " + ", ".join(f"{lab[n]} {T[n]:.5f}" for n in fp) + " | R " +
                  ", ".join(f"{lab[n]} {R[n]:.2e}" for n in bp) + f" | radiated {rad:.5f} | phase(T_same / flat) {ph:+.5f} rad"
                  + (f" | WKB phase {np.angle(np.exp(1j*wk*s)):+.5f} rad (unwrapped {wk*s:.4f}), WKB |T|^2 = 1" if m_ == inc else ""))
                rows.append([name, H0, sl, lab[m_]] + [T[n] for n in fp] + [R[n] for n in bp] + [rad, ph, wk * s if m_ == inc else np.nan])
    with open(os.path.join(OUT3, f"scatter_{name}.csv"), "w") as f:
        f.write("# " + header(DS) + "\n")
        f.write("case,H0,s_over_lambda,incident," + ",".join(f"T_{lab[n]}" for n in fp) + "," + ",".join(f"R_{lab[n]}" for n in bp)
                + ",radiated,phase_T_same_vs_flat,WKB_phase_unwrapped\n")
        for r in rows: f.write(",".join(str(x) for x in r) + "\n")
    save3(f"scatter_{name}.txt", lines)

def convergence():
    lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
    b_inc, kt_inc, c_inc = FREQ["x12"]; Om = 2 * np.pi * kt_inc * c_inc; H0 = 0.3; s = 5 / kt_inc
    P(header(DS, "gamma 45 deg, heat off"))
    P(f"convergence: case x12 (Omega {Om:.6f}), H0 = {H0}, s/lambda = 5; trapped-mode power fractions and transmitted phases")
    variants = [("base", {}), ("p 8", dict(p=8)), ("3 el/unit", dict(epu=3.0)), ("substrate Ls 4.5, nS 9", dict(Ls=4.5, nS=9)),
                ("PML Lp 3, nP 6", dict(Lp=3.0, nP=6)), ("PML beta 6", dict(beta=6.0)), ("PML beta 1.5", dict(beta=1.5)),
                ("margin 2", dict(margin=2.0)), ("layer nL 3", dict(nL=3))]
    ref = None
    for nm, ch in variants:
        cfg = dict(BASE); cfg.update(ch); mesh = mesh_of(cfg); md = F.Modes(F.safe_matrices(mesh, QM), Om); fp = trapped(md); pr = md.pair()
        t0 = time.time(); out, info = F.scatter(F.Dip2D(mesh, QM, H0, s, cfg["margin"], cfg["epu"]), md, Om, inc_left=fp)
        L = s + 2 * cfg["margin"]; vals = []
        for a, m_ in enumerate(fp):
            T, R = power_table(md, out[a], m_, fp, [pr[i] for i in fp])
            vals += list(T.values()) + list(R.values()) + [1 - sum(T.values()) - sum(R.values())]
            vals.append(np.angle(out[a]["trans"][m_] / np.exp(1j * md.k[m_] * L)))
        vals = np.array(vals)
        if ref is None: ref = vals
        P(f"  {nm:24s}: {info['ndof']:6d} dof, {time.time()-t0:4.0f} s, trapped k~ " + ", ".join(f"{md.k[i].real/(2*np.pi):.7f}" for i in fp)
          + f"; max |change| vs base: power fractions {np.abs(vals-ref)[np.arange(len(vals)) % (2*len(fp)+2) != 2*len(fp)+1].max():.1e}, phases "
          f"{np.abs(vals-ref)[np.arange(len(vals)) % (2*len(fp)+2) == 2*len(fp)+1].max():.1e} rad; radiated (b-order) "
          + ", ".join(f"{vals[(2*len(fp)+2)*a + 2*len(fp)]:.5f}" for a in range(len(fp))))
    # conservative limit: closed guide (no PML), exact energy balance over all propagating modes
    P("closed guide (PML replaced by substrate, clamped/grounded at x2 = Ls + Lp): energy balance over all propagating modes")
    for nm, kt_, c_ in (("x12", 0.9275, 0.935043), ("liu10", 1.0, 0.969214), ("x34", 1.1325, 1.067052)):
        Om2 = 2*np.pi*kt_*c_
        for H0_ in (0.1, 0.3):
            mesh = mesh_of(BASE, closed=True); md = F.Modes(F.safe_matrices(mesh, QM), Om2)
            fpp = list(np.where(md.prop & md.fwd)[0]); pr = md.pair()
            out, info = F.scatter(F.Dip2D(mesh, QM, H0_, 5 / kt_, BASE["margin"], BASE["epu"]), md, Om2, inc_left=fpp, inc_right=[pr[i] for i in fpp])
            err = 0
            for a, m_ in enumerate(fpp):
                tot = sum(abs(v)**2 * abs(md.P[n] / md.P[m_]) for n, v in list(out[a]["refl"].items()) + list(out[a]["trans"].items()) if md.prop[n])
                err = max(err, abs(tot - 1))
            c = {i: md.recip(i, pr[i]) for i in fpp}
            rec = max(abs(out[a]["trans"][q] * c[q] - out[len(fpp) + bq]["trans"][pr[m_]] * c[m_]) for a, m_ in enumerate(fpp) for bq, q in enumerate(fpp))
            P(f"  {nm}, H0 {H0_}, s/lambda 5: {len(fpp)} propagating modes (trapped + box modes); max |sum of outgoing power - 1| = {err:.1e}; "
              f"reciprocity error {rec:.1e}")
    save3("scatter_convergence.txt", lines)

if __name__ == "__main__":
    if sys.argv[1] == "convergence": convergence()
    else: run_case(sys.argv[1])
