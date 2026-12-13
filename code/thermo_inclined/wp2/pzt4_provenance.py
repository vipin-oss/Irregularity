"""WP2b: PZT-4 data provenance.  Is the code's PZT-4 in-plane stiffness actually PZT-2?
Usage:  python3 pzt4_provenance.py checks      -> out/pzt4_checks.txt
        python3 pzt4_provenance.py map GAMMA   -> out/pzt4c_map_gGAMMA.csv/.txt (consistent PZT-4 set, heat off)
        python3 pzt4_provenance.py fine        -> out/pzt4c_fine45.txt/.csv (gamma 45, k~ 0.5-1.25, step 0.005)
        python3 pzt4_provenance.py heat        -> out/pzt4_heat.txt (gamma 45, k~ 1: HIST vs PZT4C vs PZT4C + assumed thermal set)
Datasets (materials.py is NOT changed; the historical dict PZT4 stays the default everywhere):
  HIST   = materials.PZT4 as used in all WP1/WP2 results.
  PZT4C  = consistent PZT-4 set: c11, c12, c13, c33, c66 from inverting the Clevite (1965) s^E of PZT-4 as
           printed in NASA CR-4350 App. Table III; c44, e15, eps11, rho as Liu 2008 Table 1 (= Clevite to
           0.2 %, kept so that the gamma = 0 SH problem stays exactly Liu's); e31, e33, eps33^S as printed.
  PZT2   = PZT-2 from the eFunda copy of the manufacturer data (s^E, d, eps^T), used ONLY to identify
           where the historical in-plane constants come from."""
import sys
from common2 import *
EP0 = 8.854187817e-12
lines = []; P = lambda s: (lines.append(s), print(s, flush=True))

def c_of_s(s11, s12, s13, s33, s44, s66):
    S = np.zeros((6, 6)); S[0,0]=S[1,1]=s11; S[0,1]=S[1,0]=s12; S[0,2]=S[2,0]=S[1,2]=S[2,1]=s13
    S[2,2]=s33; S[3,3]=S[4,4]=s44; S[5,5]=s66
    return np.linalg.inv(S * 1e-12)
def dmat(d31, d33, d15):
    d = np.zeros((3, 6)); d[2,0]=d[2,1]=d31*1e-12; d[2,2]=d33*1e-12; d[0,4]=d[1,3]=d15*1e-12; return d
def voigt(m):
    C = np.zeros((6,6)); C[0,0]=C[1,1]=m["c11"]; C[2,2]=m["c33"]; C[0,1]=C[1,0]=m["c12"]
    C[0,2]=C[2,0]=C[1,2]=C[2,1]=m["c13"]; C[3,3]=C[4,4]=m["c44"]; C[5,5]=m["c66"]
    e = np.zeros((3,6)); e[2,0]=e[2,1]=m["e31"]; e[2,2]=m["e33"]; e[0,4]=e[1,3]=m["e15"]
    return C, e, np.diag([m["eps11"], m["eps11"], m["eps33"]])

# published data (as read; see docs/12)
PUB = {"PZT-4 [N91]": dict(s=(12.3, -4.05, -5.31, 15.5, 39.0, 2*(12.3+4.05)), d=(-123, 289, 496), epsT=(None, 1300), epsS=(730, 635),
                           k33=0.70, kp=0.58),
       "PZT-4 [eF]":  dict(s=(12.3, -4.05, -5.31, 15.5, 39.0, 32.7), d=(-123, 289, 496), epsT=(1475, 1300)),
       "PZT-2 [eF]":  dict(s=(11.6, -3.33, -4.97, 14.8, 45.0, 29.9), d=(-60, 152, 440), epsT=(990, 450))}
C4 = c_of_s(*PUB["PZT-4 [N91]"]["s"])
PZT4C = variant(PZT4, c11=C4[0,0], c12=C4[0,1], c13=C4[0,2], c33=C4[2,2], c66=C4[5,5])

def checks():
    P("P1. Stiffness c^E (GPa) obtained by inverting published s^E, against the historical code set")
    P(f"  {'':14s} {'c11':>8s} {'c12':>8s} {'c13':>8s} {'c33':>8s} {'c44':>8s} {'c66':>8s}")
    hist = [PZT4[k]/1e9 for k in ("c11","c12","c13","c33","c44","c66")]
    P(f"  {'code (HIST)':14s} " + " ".join(f"{v:8.2f}" for v in hist))
    rows = {}
    for nm, D in PUB.items():
        C = c_of_s(*D["s"]); v = [C[0,0],C[0,1],C[0,2],C[2,2],C[3,3],C[5,5]]; v = [x/1e9 for x in v]; rows[nm] = v
        P(f"  {nm:14s} " + " ".join(f"{x:8.2f}" for x in v))
    for nm in ("PZT-4 [N91]", "PZT-2 [eF]"):
        dif = [100*(h-r)/r for h, r in zip(hist, rows[nm])]
        P(f"  code vs {nm:11s} (%) " + " ".join(f"{x:+8.2f}" for x in dif) + f"   max |diff| in-plane (c11,c12,c13,c33,c66) "
          f"{max(abs(dif[i]) for i in (0,1,2,3,5)):.2f} %")
    P("  -> the historical c11, c12, c13, c33, c66 equal PZT-2 to <= 0.3 %; c44 = 25.6 is PZT-4 (PZT-2 has 22.2).")
    P("     Yang (2006) App. 2 prints PZT-4 c^E = 13.9, 7.78, 7.40, 11.5, 2.56, 3.06 (1e10 N/m^2), i.e. the [N91] inversion.")
    P("")
    P("P2. Piezoelectric and dielectric constants implied by each published set (e = d c^E, eps^S = eps^T - d c^E d^T)")
    for nm, D in PUB.items():
        C = c_of_s(*D["s"]); d = dmat(*D["d"]); e = d @ C
        line = f"  {nm:12s}: e31 {e[2,0]:+6.2f} e33 {e[2,2]:6.2f} e15 {e[0,4]:6.2f} C/m^2"
        eT = D["epsT"]
        if eT[0]:
            eS = np.diag([eT[0], eT[0], eT[1]])*EP0 - d @ C @ d.T
            line += f"; eps^S/eps0 11 {eS[0,0]/EP0:6.1f} 33 {eS[2,2]/EP0:6.1f}"
        else:
            eS33 = eT[1]*EP0 - (d @ C @ d.T)[2,2]; line += f"; eps^S/eps0 33 {eS33/EP0:6.1f}"
        if "epsS" in D: line += f" (printed eps^S 11 {D['epsS'][0]}, 33 {D['epsS'][1]})"
        P(line)
    P(f"  code (HIST)  : e31 {PZT4['e31']:+6.2f} e33 {PZT4['e33']:6.2f} e15 {PZT4['e15']:6.2f}; eps/eps0 11 {PZT4['eps11']/EP0:6.1f} 33 {PZT4['eps33']/EP0:6.1f}")
    P("  -> code e and eps^S are PZT-4 (strain/e-form with eps^S); they are not PZT-2 (e33 9.05, eps33^S 270).")
    P("")
    P("P3. Implied strain-charge constants of the code's mixed set: d = e s^E with the code's own stiffness")
    for nm, m in (("HIST (PZT-2 c, PZT-4 e)", PZT4), ("PZT4C", PZT4C)):
        C, e, eS = voigt(m); s = np.linalg.inv(C); d = e @ s
        eT = eS + d @ C @ d.T
        k33 = d[2,2]/np.sqrt(s[2,2]*eT[2,2]); k31 = d[2,0]/np.sqrt(s[0,0]*eT[2,2])
        kp = abs(k31)*np.sqrt(2/(1 + s[0,1]/s[0,0])); k15 = d[0,4]/np.sqrt(s[4,4]*eT[0,0])
        P(f"  {nm:24s}: d31 {d[2,0]*1e12:+7.1f} d33 {d[2,2]*1e12:6.1f} d15 {d[0,4]*1e12:6.1f} pC/N; eps^T/eps0 11 {eT[0,0]/EP0:6.0f} 33 {eT[2,2]/EP0:6.0f}; "
          f"k33 {k33:.3f} k31 {k31:+.3f} kp {kp:.3f} k15 {k15:.3f}")
    P("  published PZT-4 [N91]: d31 -123, d33 289, d15 496 pC/N; eps33^T/eps0 1300; k33 0.70, kp 0.58 (printed sign -0.58)")
    P("  -> PZT4C reproduces the published PZT-4 d's (as it must, e and c come from the same table). HIST gives d's 4-5 % off")
    P("     PZT-4 (and far from PZT-2: d33 152); it is a mixed set (PZT-2 stiffness, PZT-4 coupling) that is no published material.")
    P("")
    P("P4. Stability: positive definiteness of c^E, eps^S and of the open-circuit stiffness c^D = c^E + e^T (eps^S)^-1 e")
    for nm, m in (("HIST", PZT4), ("PZT4C", PZT4C)):
        C, e, eS = voigt(m); CD = C + e.T @ np.linalg.inv(eS) @ e
        P(f"  {nm:6s}: min eig c^E {np.linalg.eigvalsh(C).min()/1e9:7.2f} GPa, eps^S {np.linalg.eigvalsh(eS).min()/EP0:6.1f} eps0, "
          f"c^D {np.linalg.eigvalsh(CD).min()/1e9:7.2f} GPa; c66 - (c11-c12)/2 = {(m['c66']-(m['c11']-m['c12'])/2)/1e9:+.3f} GPa")
    P("")
    P("P5. Electrical convention used by the solver: sigma = c^E S - e^T E, D = e S + eps^S E + p theta (strain / e-form).")
    P("  So c must be c^E (short-circuit) and eps must be eps^S (clamped).  Both datasets satisfy this: c from s^E, eps33 = 635 eps0 = eps^S.")
    P("")
    P("P6. Pyroelectric coefficient in the solver's form (D = ... + p theta, strain form, x3 = poling axis with e33 > 0):")
    eal = 2*PZT4["e31"]*PZT4["alpha1"] + PZT4["e33"]*PZT4["alpha3"]
    for ps in (-2.5e-4, -2.8e-4):
        P(f"  p^sigma {ps:.2e} (NASA CR-4350 App. Table VI, PZT-4; taken as constant stress, E = 0 - not stated in [N91]) -> p^S = p^sigma - e:alpha = {ps-eal:.3e} C/(m^2 K)")
    P("  Sign: [N91] prints the PZT-4 coefficient as negative; by the usual convention this is relative to the poling direction,")
    P("  which is the solver's +x3 (the axis that makes e33 > 0).  So p3 < 0 in the solver's convention.  The solver's entropy/heat equation uses the same p with the Maxwell-consistent sign")
    P("  (D = ... + p theta and rho*eta = ... + p.E, read from solver.py), so no separate sign flip is needed in the heat equation.")
    P("  [N91] does not state the electrical condition explicitly; a short-circuit (E = 0) measurement is assumed (usual method).")
    save2("pzt4_checks.txt", lines)

def tracked_map(g, kts, name, min_step=1e-5):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "wp1"))
    from tracking import track
    tL, tS = media_v(g, PZT4C, CoFe2O4, thermal=False); clim = c_limit(tS)
    br, steps, ks = track(kts, tL, tS, clim, min_step=min_step, log=P)
    P(f"PZT4C gamma={g:g}: {len(ks)} k~ points (adaptive), {len(br)} branches, unresolved steps: none (an unresolved step raises), "
      f"min accepted MAC {min(s['minmac'] for s in steps):.4f}, max runner-up {max(s['runner'] for s in steps):.4f}, "
      f"max smin {max(r.info['smin'] for b in br for r in b):.1e}")
    cross = sum(i != j for s in steps if s["n0"] == s["n1"] for i, j in s["pairs"])
    P(f"  links that change sorted index (true crossings): {cross}")
    with open(os.path.join(OUT2, name + ".csv"), "w") as f:
        f.write("branch,k_tilde,c_over_cL,SH_integrated,SH_interface,layer_energy_fraction,smin,c_lim\n")
        for b, B in enumerate(br):
            for r in B:
                f.write(f"{b},{r.kt:.6f},{r.c.real/CL:.12f},{r.sh:.6f},{r.sh_iface:.6f},{r.layer:.6f},{r.info['smin']:.1e},{clim/CL:.8f}\n")
    for b, B in enumerate(br):
        sel = [r for r in B if any(abs(r.kt - q) < 1e-9 for q in (0.5, 0.75, 1.0, 1.25, 2.0))]
        P(f"  branch {b}: k~ {B[0].kt:.3f}-{B[-1].kt:.3f}, c/cL {B[0].c.real/CL:.4f}->{B[-1].c.real/CL:.4f}; " +
          "; ".join(f"k~={r.kt:.2f}: {r.c.real/CL:.6f} (SH {r.sh:.3f})" for r in sel))
    for b in range(len(br) - 1):
        A = {round(r.kt, 6): r for r in br[b]}; B = {round(r.kt, 6): r for r in br[b + 1]}
        cm = sorted(set(A) & set(B))
        if cm:
            gaps = [(B[q].c.real - A[q].c.real)/CL for q in cm]; j = int(np.argmin(gaps))
            P(f"  branches {b},{b+1}: smallest separation {gaps[j]:.5f} cL at k~ = {cm[j]:.4f} (SH {A[cm[j]].sh:.3f} / {B[cm[j]].sh:.3f})")
    save2(name + ".txt", lines)

NSTEP = 8
def blend(a, b, t):
    return {k: (a[k] + t*(b[k]-a[k]) if isinstance(a[k], float) else a[k]) for k in a}
def follow(Lv, Sv, h, cb, mb, model, thermal=True, g=45.0):
    """continuation (PZT4, CoFe2O4) -> (Lv, Sv) in NSTEP steps, MAC >= 0.9 per step, step halved otherwise"""
    t, c, m, dt = 0.0, cb, mb, 1.0/NSTEP
    while t < 1 - 1e-12:
        tn = min(1.0, t + dt)
        tL, tS = media_v(g, blend(PZT4, Lv, tn), blend(CoFe2O4, Sv, tn), thermal)
        cn, inf = S2.solve_c(c + 0j, 2*np.pi/h, h, tL, tS, model)
        ok = S2.accept(inf); mn = S2.Mode(inf["system"]) if ok else None
        if ok and S2.mac(m, mn) >= 0.9:
            t, c, m = tn, cn, mn
        elif dt > 1/512:
            dt /= 2
        else:
            raise RuntimeError("continuation failed")
    return c, m

def heat():
    """45 deg, k~ = 1, both roots: HIST vs PZT4C vs PZT4C with the provisional thermal inputs, LS and Fourier."""
    ASSUMED_L = variant(PZT4C, p3=-2.36e-4, K1=1.8, K3=1.8)
    ASSUMED_S = variant(CoFe2O4, C=600.0)
    sets = [("HIST", PZT4, CoFe2O4), ("PZT4C (thermal as HIST)", PZT4C, CoFe2O4),
            ("PZT4C + p3 -2.36e-4, K 1.8, C_CFO 600", ASSUMED_L, ASSUMED_S)]
    P("H1. gamma 45, k~ = 1, dT = 0.  Each root followed from the HIST root by continuation in the data (MAC >= 0.9 per step).")
    P("    Im c / Re c is temporal damping (dimensionless).  omega*tau0 is given for LS (tau0 = 1 ps).")
    for h in (1e-6, 1e-8):
        for c0 in (0.9426930341, 0.9881502491):
            for law, mdl in (("Fourier", FOURIER), ("LS", dict(law="LS", tau0=1e-12))):
                tL, tS = media_v(45, PZT4, CoFe2O4, True)
                cb, ib = S2.solve_c(c0*CL + 0j, 2*np.pi/h, h, tL, tS, mdl); mb = S2.Mode(ib["system"])
                out = []
                for nm, L, S in sets:
                    c, m = (cb, mb) if nm == "HIST" else follow(L, S, h, cb, mb, mdl)
                    out.append(f"{nm}: c/cL {c.real/CL:.8f}, Im c/Re c {c.imag/c.real:+.3e}, SH {m.sh_fraction():.3f}, MAC to HIST {S2.mac(mb, m):.3f}")
                wt = (2*np.pi/h)*cb.real*1e-12
                P(f"  h {h:.0e}, root {c0:.4f}, {law}{f' (omega tau0 {wt:.2e})' if law == 'LS' else ''}:")
                for o in out: P("      " + o)
    save2("pzt4_heat.txt", lines)

if __name__ == "__main__":
    if sys.argv[1] == "checks":
        checks()
    elif sys.argv[1] == "map":
        g = float(sys.argv[2]); tracked_map(g, np.round(np.arange(0.05, 2.0001, 0.025), 6), f"pzt4c_map_g{g:g}")
    elif sys.argv[1] == "heat":
        heat()
    elif sys.argv[1] == "fine":
        tracked_map(45.0, np.round(np.arange(0.50, 1.2501, 0.005), 6), "pzt4c_fine45")
