"""
SH (Love-type) waves in a layer on a half-space, both magneto-electro-elastic (MEE) of 6mm class
without magnetoelectric coupling (alpha11 = 0). Covers both cases of
Liu, Fang, Wei, Zhao, J. Sound Vib. 315 (2008) 146-156:
  (a) piezomagnetic (PM) layer on piezoelectric (PE) half-space,
  (b) PE layer on PM half-space.
Flat, perfectly bonded interface (this is the H0 -> 0 limit of the parabolic-irregularity model).

Geometry: vacuum y<0 | layer 0<y<h | half-space y>h. Fields ~ exp(i(kx - wt)).
In each material: phib = phi - (e15/eps11) w and psib = psi - (h15/mu11) w are harmonic,
  w satisfies cbar w_,ii = rho w_,tt with cbar = c44 + e15^2/eps11 + h15^2/mu11,
  tau_yz = cbar w_,y + e15 phib_,y + h15 psib_,y,  D_y = -eps11 phib_,y,  B_y = -mu11 psib_,y.
Surface y=0: traction free plus
  elec: 'short' (phi=0) | 'open' (D continuous with vacuum, eps0) | 'open0' (D_y=0, vacuum neglected)
  mag : 'short' (psi=0) | 'open' (B continuous with vacuum, mu0)  | 'open0' (B_y=0)
Interface y=h: w, tau, phi, D_y, psi, B_y continuous.
All matrix entries are real for any c (cosh/sinh vs cos/sin form), so the dispersion function is real.
"""
import numpy as np
from scipy.optimize import brentq

EPS0 = 8.854e-12
MU0 = 4e-7 * np.pi

# Material constants as quoted by Sun et al., Ultrasonics 51 (2011) 831-838, who take them from Liu et al. (2008).
# The PDF text lost the exponent signs; standard values restored. CONFIRM against the Liu 2008 PDF.
BaTiO3 = dict(c44=4.39e10, e15=11.4, h15=0.0, eps11=9.82e-9, mu11=5.0e-6, rho=5.7e3)
CoFe2O4 = dict(c44=4.53e10, e15=0.0, h15=550.0, eps11=8.0e-11, mu11=1.57e-4, rho=5.3e3)


def stiff(m):
    return m["c44"] + m["e15"] ** 2 / m["eps11"] + m["h15"] ** 2 / m["mu11"]


def bulk_speed(m):
    return np.sqrt(stiff(m) / m["rho"])


def dispersion_matrix(c, kh, L, S, elec="open", mag="short", sigma0_L=0.0):
    """sigma0_L: initial normal stress sigma0_11 in the layer (Pa); 0 gives Liu 2008."""
    cL, cS = bulk_speed(L), bulk_speed(S)
    cbL, cbS = stiff(L), stiff(S)
    eL, hL, epL, muL = L["e15"], L["h15"], L["eps11"], L["mu11"]
    eS, hS, epS, muS = S["e15"], S["h15"], S["eps11"], S["mu11"]
    reL, rmL, reS, rmS = eL / epL, hL / muL, eS / epS, hS / muS
    q2 = 1.0 + sigma0_L / cbL - (c / cL) ** 2   # layer: w_,yy = k^2 q2 w
    qm = np.sqrt(1.0 - (c / cS) ** 2)      # half-space decay; needs c < cS
    if q2 >= 0:
        q = np.sqrt(q2); a = kh * q
        Ch, Sq, qS = np.cosh(a), (np.sinh(a) / q if q > 0 else kh), q * np.sinh(a)
    else:
        b = np.sqrt(-q2); a = kh * b
        Ch, Sq, qS = np.cos(a), np.sin(a) / b, -b * np.sin(a)
    E, Ei = np.exp(kh), np.exp(-kh)
    # unknowns: A1 A2 (w), A3 A4 (phib), A5 A6 (psib) in the layer; B1 (w), B2 (phib), B3 (psib) in the half-space
    M = np.zeros((9, 9))
    M[0] = [Ch, Sq, 0, 0, 0, 0, -1, 0, 0]                                             # w
    M[1] = [cbL * qS, cbL * Ch, eL * E, -eL * Ei, hL * E, -hL * Ei, cbS * qm, eS, hS]  # tau / k
    M[2] = [reL * Ch, reL * Sq, E, Ei, 0, 0, -reS, -1, 0]                             # phi
    M[3] = [0, 0, -epL * E, epL * Ei, 0, 0, 0, -epS, 0]                               # D_y / k
    M[4] = [rmL * Ch, rmL * Sq, 0, 0, E, Ei, -rmS, 0, -1]                             # psi
    M[5] = [0, 0, 0, 0, -muL * E, muL * Ei, 0, 0, -muS]                               # B_y / k
    M[6] = [0, cbL, eL, -eL, hL, -hL, 0, 0, 0]                                        # tau = 0 at y = 0
    M[7] = {"short": [reL, 0, 1, 1, 0, 0, 0, 0, 0],
            "open": [EPS0 * reL, 0, -epL + EPS0, epL + EPS0, 0, 0, 0, 0, 0],
            "open0": [0, 0, 1, -1, 0, 0, 0, 0, 0]}[elec]
    M[8] = {"short": [rmL, 0, 0, 0, 1, 1, 0, 0, 0],
            "open": [MU0 * rmL, 0, 0, 0, -muL + MU0, muL + MU0, 0, 0, 0],
            "open0": [0, 0, 0, 0, 1, -1, 0, 0, 0]}[mag]
    return M


def D(c, kh, L, S, **kw):
    M = dispersion_matrix(c, kh, L, S, **kw)
    M = M / np.max(np.abs(M), axis=1, keepdims=True)   # row scaling for conditioning
    return np.linalg.det(M)


def roots_in_c(kh, cmin, cmax, L, S, n=4000, **kw):
    cs = np.linspace(cmin, cmax, n)
    vals = np.array([D(c, kh, L, S, **kw) for c in cs])
    out = []
    for i in range(n - 1):
        if np.sign(vals[i]) != np.sign(vals[i + 1]):
            r = brentq(lambda c: D(c, kh, L, S, **kw), cs[i], cs[i + 1], xtol=1e-10)
            # reject sign changes caused by poles (tan-type branches)
            if abs(D(r, kh, L, S, **kw)) < 1e-6 * max(abs(vals[i]), abs(vals[i + 1])):
                out.append(r)
    return out


def dispersion_curves(L, S, kh_list, nmodes=3, **kw):
    """phase velocity c(kh) for the first nmodes modes, NaN where a mode does not exist."""
    cL, cS = bulk_speed(L), bulk_speed(S)
    lo, hi = 0.5 * min(cL, cS), cS * 0.999999   # wide lower bound: coupled waves may be slower than both bulk speeds
    out = np.full((len(kh_list), nmodes), np.nan)
    for i, kh in enumerate(kh_list):
        r = roots_in_c(kh, lo, hi, L, S, **kw)
        for j, c in enumerate(r[:nmodes]):
            out[i, j] = c
    return out


def group_velocity(kh, c):
    """c_g = c + k dc/dk, by central differences on a kh grid (h fixed)."""
    if len(c) < 3:
        return np.full_like(c, np.nan)
    return c + kh * np.gradient(c, kh)
