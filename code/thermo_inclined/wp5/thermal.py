"""WP5 local thermal modes: complex wavenumber at real frequency of the flat guide with layer thickness (1+d)h.

Since the flat guide with interface at x2 = d h is the flat guide with layer thickness (1+d)h, the exact
partial-wave solver of WP1/WP2 (wp1/solver_v2.py: 6 fields, insulated traction-free electrically and
magnetically open surface, perfect continuity of temperature and heat flux, radiation condition in the
half-space) gives k_n(d) without any mesh.  All constants of thermal set A/B are ASSUMED."""
from common5 import *
from common3 import media3, DATASETS, CoFe2O4, CL, S2
from materials import thermal_prestress
L0 = DATASETS["PZT4_CLEVITE"]
SETS = {"A": (L0, CoFe2O4), "B": (dict(L0, p3=-2.36e-4, K1=1.8, K3=1.8), dict(CoFe2O4, C=600.0))}

def law(name, om, wt=1.0, r=0.5):
    """name in Fourier, LS, DPL, MGT; wt = omega*tau (tau0 / tau_q / tau); r = tau K*/K (MGT), passive for r <= 1."""
    if name == "Fourier": return dict(law="fourier")
    if name == "LS": return dict(law="LS", tau0=wt/om)
    if name == "DPL": return dict(law="DPL", tauq=wt/om, tauT=0.5*wt/om)
    if name == "MGT": return dict(law="MGT", tau=wt/om, kstar_ratio=r*om/wt)
    raise ValueError(name)

def media(setname="A", thermal=False, dT=0.0):
    L, S = SETS[setname]
    tL, tS = media3(45, "PZT4_CLEVITE", thermal=thermal, L=L, S=S)
    if dT:
        a, b = media3(45, "PZT4_CLEVITE", thermal=True, L=L, S=S)
        tL["s0"] = thermal_prestress(a, b, dT)[0, 0]          # thin layer forced to follow a stress-free substrate
    return tL, tS

def k_exact(Om, d, k_guess, tL, tS, model, h=1e-6):
    """k h (complex, nondimensional with the reference thickness h); returns (kh, info)."""
    om = Om*CL/h; hh = h*(1+d)
    k, info = S2.solve_k(k_guess/h + 0j, om, hh, tL, tS, model)
    if not S2.accept(info):
        raise RuntimeError(f"root not accepted: d={d} smin={info['smin']:.1e} converged={info['converged']}")
    return k*h, info
