"""Full-tensor data for the inclined-poling thermo-MEE extension of Liu et al. (2008).

Rule: at gamma = 0 the anti-plane constants (c44, e15, eps11, mu11, h15, rho) are exactly
Liu 2008 Table 1, so the SH sub-problem is Liu's.  In-plane and thermal constants come from
the sources named below.  Entries marked ASSUMED are not from a checked source and must be
replaced (or shown as a sensitivity) before any claim is made.
"""
import numpy as np
EPS0 = 8.854187817e-12

# PZT-4 layer.  c11,c12,c13,c33,c66, e31,e33, eps33: Berlincourt, Morgan TP-226 (c^E, eps^S).
# c44, e15, eps11, rho: Liu 2008 Table 1 (note: TP-226 gives c44E = 22.2 GPa; Liu uses 25.6).
# alpha1, alpha3: TP-226, poled PZT-4, "subsequent heating", 0-50 C.
# K, C: TP-226 generic "PZT" values (not PZT-4 specific).
# p3: TP-226 value unclear in units -> 0 here (ASSUMED; run sensitivity).
PZT4 = dict(name="PZT-4", rho=7.5e3,
            c11=135e9, c12=67.9e9, c13=68.1e9, c33=113e9, c44=25.6e9, c66=33.4e9,
            e31=-5.2, e33=15.1, e15=12.7,
            eps11=6.46e-9, eps33=635*EPS0,
            h31=0.0, h33=0.0, h15=0.0, mu11=5e-6, mu33=5e-6,
            alpha1=3.8e-6, alpha3=1.7e-6, K1=1.25, K3=1.25, C=420.0,
            p3=0.0, m3=0.0)

# PZT4_CLEVITE (added in WP3, approved by the author 2026-12-13; see docs/12_PZT4_provenance_decision.md).
# Consistent PZT-4 set.  c11, c12, c13, c33, c66 = inverse of the Clevite (1965) compliances s^E of PZT-4
# (s11 12.3, s12 -4.05, s13 -5.31, s33 15.5, s44 39.0, s66 = 2(s11 - s12); 1e-12 m^2/N) as printed in
# NASA CR-4350 (Fabunmi 1991), Appendix Table III; equal to Yang (2006), Analysis of Piezoelectric Devices,
# App. 2 (13.9, 7.78, 7.40, 11.5, 3.06 x 1e10 N/m^2).  c44, e15, eps11, rho, mu as Liu 2008 Table 1 (= Clevite
# to 0.2 %), so the gamma = 0 SH problem is exactly Liu's.  e31, e33, eps33^S as in PZT4.
# Thermal constants are NOT measured for this material: they are copied unchanged from PZT4 (K 1.25, C 420,
# p3 0) and are treated as assumed/parametric inputs (WP3 report).  The historical dict PZT4 above is the
# mixed set (PZT-2 in-plane stiffness) and is kept unchanged for reproduction of earlier results.
def _pzt4_clevite():
    S = np.zeros((6, 6)); s11, s12, s13, s33, s44 = 12.3e-12, -4.05e-12, -5.31e-12, 15.5e-12, 39.0e-12
    S[0,0]=S[1,1]=s11; S[0,1]=S[1,0]=s12; S[0,2]=S[2,0]=S[1,2]=S[2,1]=s13; S[2,2]=s33
    S[3,3]=S[4,4]=s44; S[5,5]=2*(s11 - s12)
    C = np.linalg.inv(S)
    m = dict(PZT4); m.update(name="PZT-4 (Clevite)", c11=C[0,0], c12=C[0,1], c13=C[0,2], c33=C[2,2], c66=C[5,5])
    return m
PZT4_CLEVITE = _pzt4_clevite()

# CoFe2O4 half-space.  c11,c12,c13,c33,c66, eps33, h31,h33: Tocci Monaco et al. 2021,
# Nanomaterials 11:87, doi 10.3390/nano11010087 (Table 1, via Aboudi 2001).
# c44, h15, eps11, mu11, rho: Liu 2008 Table 1.  mu33 set equal to Liu's mu11 = 157e-6
# (the often-quoted mu11 = -590e-6 is negative, i.e. unphysical, and is not used).
# alpha, K: Ganesan, Kumaravel, Sethuraman 2007, JoMMS 2(4) (via Ootao & Tanigawa 2005).
# m3 (pyromagnetic): Tocci Monaco 2021 lists -36.2e-5 Wb/(m^2 K), source not given -> 0 here.
# C: ASSUMED 640 J/(kg K) (no checked source yet).
CoFe2O4 = dict(name="CoFe2O4", rho=5.3e3,
               c11=286e9, c12=173e9, c13=170.5e9, c33=269.5e9, c44=45.3e9, c66=56.5e9,
               e31=0.0, e33=0.0, e15=0.0,
               eps11=0.08e-9, eps33=0.093e-9,
               h31=580.3, h33=699.7, h15=550.0, mu11=157e-6, mu33=157e-6,
               alpha1=10e-6, alpha3=10e-6, K1=3.2, K3=3.2, C=640.0,
               p3=0.0, m3=0.0)

VOIGT = {(0,0):0,(1,1):1,(2,2):2,(1,2):3,(2,1):3,(0,2):4,(2,0):4,(0,1):5,(1,0):5}

def tensors(m, gamma=0.0, thermal=True):
    """Return C(3,3,3,3), e(3,3,3), h(3,3,3), eps(3,3), mu(3,3), beta(3,3), p(3), mm(3), K(3,3)
    in the global frame, poling axis rotated by gamma (rad) about x1 (propagation direction)."""
    Cv = np.zeros((6,6))
    Cv[0,0]=Cv[1,1]=m["c11"]; Cv[2,2]=m["c33"]; Cv[0,1]=Cv[1,0]=m["c12"]
    Cv[0,2]=Cv[2,0]=Cv[1,2]=Cv[2,1]=m["c13"]; Cv[3,3]=Cv[4,4]=m["c44"]; Cv[5,5]=m["c66"]
    ev = np.zeros((3,6)); ev[2,0]=ev[2,1]=m["e31"]; ev[2,2]=m["e33"]; ev[0,4]=ev[1,3]=m["e15"]
    hv = np.zeros((3,6)); hv[2,0]=hv[2,1]=m["h31"]; hv[2,2]=m["h33"]; hv[0,4]=hv[1,3]=m["h15"]
    C = np.zeros((3,3,3,3)); e = np.zeros((3,3,3)); h = np.zeros((3,3,3))
    for (i,j),I in VOIGT.items():
        for (k,l),J in VOIGT.items():
            C[i,j,k,l] = Cv[I,J]
        for k in range(3):
            e[k,i,j] = ev[k,I]; h[k,i,j] = hv[k,I]
    eps = np.diag([m["eps11"], m["eps11"], m["eps33"]])
    mu = np.diag([m["mu11"], m["mu11"], m["mu33"]])
    a = np.diag([m["alpha1"], m["alpha1"], m["alpha3"]])
    beta = np.einsum("ijkl,kl->ij", C, a) if thermal else np.zeros((3,3))
    p = np.array([0, 0, m["p3"]]) if thermal else np.zeros(3)
    mm = np.array([0, 0, m["m3"]]) if thermal else np.zeros(3)
    K = np.diag([m["K1"], m["K1"], m["K3"]])
    c, s = np.cos(gamma), np.sin(gamma)
    R = np.array([[1,0,0],[0,c,-s],[0,s,c]])   # new axis 3' = R e3 = (0,-s,c)
    C = np.einsum("ia,jb,kc,ld,abcd->ijkl", R,R,R,R, C)
    e = np.einsum("ka,ib,jc,abc->kij", R,R,R, e)
    h = np.einsum("ka,ib,jc,abc->kij", R,R,R, h)
    eps = R@eps@R.T; mu = R@mu@R.T; beta = R@beta@R.T; K = R@K@R.T
    return dict(C=C, e=e, h=h, eps=eps, mu=mu, beta=beta, p=R@p, m=R@mm, K=K,
                rho=m["rho"], Cv=m["C"], alpha=R@a@R.T, s0=0.0)

def thermal_prestress(tL, tS, dT):
    """Initial stress in a thin layer bonded to a thick, stress-free substrate after a uniform
    temperature change dT (perfect bond, E = H = 0 in the static state).
    In-plane strains (11, 33, 13) of the layer follow the substrate's free thermal strain;
    the layer's sigma_22 = sigma_12 = sigma_23 = 0 (free surface).  Returns the 3x3 stress."""
    C, aL, aS = tL["C"], tL["alpha"], tS["alpha"]
    fixed = {(0,0): aS[0,0]*dT, (2,2): aS[2,2]*dT, (0,2): aS[0,2]*dT}
    free = [(1,1), (0,1), (1,2)]
    def stress(x):
        eps = np.zeros((3,3))
        for (i,j),v in fixed.items(): eps[i,j] = eps[j,i] = v
        for (i,j),v in zip(free, x): eps[i,j] = eps[j,i] = v
        return np.einsum("ijkl,kl->ij", C, eps - aL*dT)
    s0 = np.array([stress(np.zeros(3))[i,j] for i,j in free])
    J = np.array([[ (stress(np.eye(3)[q])[i,j] - stress(np.zeros(3))[i,j]) for q in range(3)] for i,j in free])
    x = np.linalg.solve(J, -s0)
    return stress(x)
