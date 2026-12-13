"""WP2 part A: provenance and internal consistency of the material data in ../materials.py.
Nothing is changed here; differences are reported.  Writes out/check_materials.txt.

Sources actually read for this check (2026-12-13):
 [L08] J.-x. Liu et al., J. Sound Vib. 315 (2008) 146-156, Table 1
       (PDF supplied by the author; not stored in the repo).
 [N91] J.A. Fabunmi, Control of Helicopter Rotorblade Aerodynamics, NASA CR-4350 (1991), Appendix
       Tables III and VI, which reproduce manufacturer data for PZT-4 (compliances s^E, d, eps^T,
       eps^S, density, pyroelectric coefficient, thermal expansion, generic PZT K and C).
       This is the NTRS document 19910020766 suggested in the review.
 [TM21] G. Tocci Monaco et al., Nanomaterials 11 (2021) 87, doi 10.3390/nano11010087, Table 1 (PMC7824299),
       CoFe2O4 column (no primary source given in the table).
 [G07] N. Ganesan, A. Kumaravel, R. Sethuraman, J. Mech. Mater. Struct. 2(4) (2007), Table 1
       (alpha and K attributed to Ootao & Tanigawa 2005; elastic data to Aboudi 2001)."""
from common2 import *
lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
E0 = 8.854187817e-12

P("A1. Provenance of every constant used (value in ../materials.py | source checked | status)")
prov = [
 ("PZT-4 rho", PZT4["rho"], "7.5e3 [L08], 7.5e3 [N91 Tab III]", "verified"),
 ("PZT-4 c44", PZT4["c44"], "25.6e9 [L08]; 1/s44E = 1/39.0e-12 = 25.64e9 [N91]", "verified"),
 ("PZT-4 e15", PZT4["e15"], "12.7 [L08]; d15*c44 = 496e-12*25.64e9 = 12.72 [N91]", "verified"),
 ("PZT-4 eps11", PZT4["eps11"], "6.46e-9 [L08] = 729.6 eps0; eps11S = 730 eps0 [N91]", "verified"),
 ("PZT-4 eps33", PZT4["eps33"], "635 eps0 = eps33S [N91]", "verified"),
 ("PZT-4 c11,c12,c13,c33,c66", (PZT4["c11"],PZT4["c12"],PZT4["c13"],PZT4["c33"],PZT4["c66"]),
  "comment says TP-226; inverting the s^E of [N91] gives different values (see A2)", "NOT CONFIRMED"),
 ("PZT-4 e31,e33", (PZT4["e31"],PZT4["e33"]), "d.c^E from [N91]: -5.20, 15.08", "verified"),
 ("PZT-4 mu11=mu33", PZT4["mu11"], "5e-6 [L08] (Liu assumes BaTiO3 value)", "as in Liu (assumption of Liu)"),
 ("PZT-4 alpha1, alpha3", (PZT4["alpha1"],PZT4["alpha3"]), "[N91 Tab VI] 'subsequent heating' +3.8, +1.7 e-6/C (table text garbled in the copy read)", "probable, recheck"),
 ("PZT-4 K", PZT4["K1"], "[N91 Tab VI]: generic PZT ~1.8 W/(m C)", "MISMATCH: code 1.25"),
 ("PZT-4 C", PZT4["C"], "[N91 Tab VI]: generic PZT ~420 J/(kg C)", "verified (generic PZT)"),
 ("PZT-4 p3", PZT4["p3"], "[N91 Tab VI]: -0.025 to -0.028 e-6 C/(cm^2 C) = -2.5e-4 to -2.8e-4 C/(m^2 K), constant stress", "code uses 0 (known nonzero)"),
 ("CoFe2O4 rho", CoFe2O4["rho"], "5.3e3 [L08], [G07]", "verified"),
 ("CoFe2O4 c44, h15, eps11, mu11", (CoFe2O4["c44"],CoFe2O4["h15"],CoFe2O4["eps11"],CoFe2O4["mu11"]), "45.3e9, 550, 0.08e-9, 157e-6 [L08]", "verified"),
 ("CoFe2O4 c11,c12,c13,c33,c66", (CoFe2O4["c11"],CoFe2O4["c12"],CoFe2O4["c13"],CoFe2O4["c33"],CoFe2O4["c66"]), "286, 173, 170.5, 269.5, 56.5 GPa [TM21]; same set (axes relabelled) in [G07] via Aboudi 2001", "verified (secondary)"),
 ("CoFe2O4 h31, h33", (CoFe2O4["h31"],CoFe2O4["h33"]), "580.3, 699.7 [TM21]", "verified (secondary)"),
 ("CoFe2O4 eps33", CoFe2O4["eps33"], "0.093e-9 [TM21]", "verified (secondary)"),
 ("CoFe2O4 mu33", CoFe2O4["mu33"], "157e-6 [TM21] chi33 = 157e-6; chi11 there = -590e-6 (not used, negative)", "verified (secondary)"),
 ("CoFe2O4 alpha1, alpha3", (CoFe2O4["alpha1"],CoFe2O4["alpha3"]), "10e-6, 10e-6 [G07] (from Ootao & Tanigawa 2005); [TM21] alpha1 = 10e-6", "verified (secondary)"),
 ("CoFe2O4 K", CoFe2O4["K1"], "3.2 W/(m K) [G07] (from Ootao & Tanigawa 2005)", "verified (secondary)"),
 ("CoFe2O4 C", CoFe2O4["C"], "no source found", "ASSUMED"),
 ("CoFe2O4 m3", CoFe2O4["m3"], "[TM21] lambda33 = -36.2e-5 Wb/(m^2 K), no primary source", "code uses 0"),
]
for name, v, src, st in prov:
    P(f"  {name:28s} | {v} | {src} | {st}")

P("\nA2. PZT-4 stiffness from the compliances of [N91] Table III (s^E in 1e-12 m^2/N: s11 12.3, s12 -4.05, s13 -5.31, s33 15.5, s44 39.0)")
s = np.zeros((6,6)); s11,s12,s13,s33,s44 = 12.3,-4.05,-5.31,15.5,39.0
s[0,0]=s[1,1]=s11; s[0,1]=s[1,0]=s12; s[0,2]=s[2,0]=s[1,2]=s[2,1]=s13; s[2,2]=s33; s[3,3]=s[4,4]=s44; s[5,5]=2*(s11-s12)
c = np.linalg.inv(s*1e-12)
names = ["c11","c12","c13","c33","c44","c66"]; idx = [(0,0),(0,1),(0,2),(2,2),(3,3),(5,5)]
for n,(i,j) in zip(names, idx):
    P(f"  {n}: from [N91] {c[i,j]/1e9:7.2f} GPa   code {PZT4[n]/1e9:7.2f} GPa   diff {(PZT4[n]-c[i,j])/c[i,j]*100:+6.2f} %")
d = np.zeros((3,6)); d[2,0]=d[2,1]=-123e-12; d[2,2]=289e-12; d[0,4]=d[1,3]=496e-12
e = d @ c
P(f"  e = d c^E: e31 {e[2,0]:.3f}, e33 {e[2,2]:.3f}, e15 {e[0,4]:.3f} C/m^2 (code {PZT4['e31']}, {PZT4['e33']}, {PZT4['e15']})")
epsS = np.diag([1475,1475,1300])*E0 - d @ c @ d.T
P(f"  eps^S = eps^T - d c d^T: eps11 {epsS[0,0]/E0:.1f} eps0, eps33 {epsS[2,2]/E0:.1f} eps0 (table prints 730, 635; the table itself is consistent to 4-5 %)")

P("\nA3. Transverse isotropy (6mm / infinity-mm) requires c66 = (c11 - c12)/2")
for m in (PZT4, CoFe2O4):
    P(f"  {m['name']}: c66 {m['c66']/1e9:.3f}, (c11-c12)/2 {(m['c11']-m['c12'])/2e9:.3f} GPa, mismatch {(m['c66']-(m['c11']-m['c12'])/2)/m['c66']*100:+.2f} %")

P("\nA4. Positive definiteness (internal energy convex <=> C^E, eps^S, mu^S positive definite with no ME coupling;")
P("    thermal: rho C > 0, K positive definite).  Smallest eigenvalue / largest, global frame, gamma = 0 and 45 deg.")
from materials import tensors as T_
def kelvin(Cc):
    r2 = np.sqrt(2); V = [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]; w = [1,1,1,r2,r2,r2]
    return np.array([[Cc[V[I][0],V[I][1],V[J][0],V[J][1]]*w[I]*w[J] for J in range(6)] for I in range(6)])
for m in (PZT4, CoFe2O4):
    for g in (0, 45):
        t = T_(m, np.radians(g), True)
        ev = np.linalg.eigvalsh(kelvin(t["C"]))
        P(f"  {m['name']} gamma {g:2d}: C min/max {ev.min()/ev.max():.3e} (min {ev.min()/1e9:.2f} GPa); eps min {np.linalg.eigvalsh(t['eps']).min():.3e}; "
          f"mu min {np.linalg.eigvalsh(t['mu']).min():.3e}; K min {np.linalg.eigvalsh(t['K']).min():.3f}; rho C {m['rho']*m['C']:.3e}")
# same check for the alternative PZT-4 stiffness set
alt = variant(PZT4, c11=c[0,0], c12=c[0,1], c13=c[0,2], c33=c[2,2], c66=c[5,5])
ev = np.linalg.eigvalsh(kelvin(T_(alt, 0.0, True)["C"]))
P(f"  PZT-4 with [N91] stiffness: C min eigenvalue {ev.min()/1e9:.2f} GPa (positive definite: {ev.min() > 0})")

P("\nA5. Pyroelectric coefficient of PZT-4 in the strain form used by the code (D = e S + eps E + p theta):")
P("    p^S = p^sigma - e_3kl alpha_kl = p^sigma - (2 e31 alpha1 + e33 alpha3)")
ea = 2*PZT4["e31"]*PZT4["alpha1"] + PZT4["e33"]*PZT4["alpha3"]
for ps in (-2.5e-4, -2.8e-4):
    P(f"  p^sigma {ps:.2e} -> e:alpha {ea:+.3e} -> p^S {ps-ea:+.3e} C/(m^2 K)")
P("  Sign: [N91] gives a negative coefficient relative to the poling direction; whether the code's p3 enters with the same")
P("  sign convention has to be fixed before use. Used below only as a sensitivity (|p3| up to 4e-4).")
save2("check_materials.txt", lines)
