"""Parabolic interface dip, slowly varying (local-mode) treatment.

Interface depth below the flat value: H0 (1 - 4 x^2 / s^2) for |x| <= s/2 (same profile as AMM 2026, eq. 1),
so the local layer thickness is H(x) = h + H0 (1 - 4 x^2 / s^2).  At fixed frequency omega the local
wavenumber k(x) solves the flat secular equation with thickness H(x) (validated solver).  Valid when the
dip is long compared with the wavelength (s >> 2 pi / k); reflection and mode conversion at the dip are
not included here.

Outputs over the dip:
  c_eff  = s / (time to cross the dip at the phase speed) = s * omega / int Re k dx   (phase-slowness average)
  alpha  = int Im k dx  (extra amplitude decay in nepers, from heat conduction)
For H0 = 0: c_eff = flat (Liu at gamma = 0, dT = 0)."""
import numpy as np
import solver
from solver import secular, muller

def local_k(omega, H, k0, tL, tS, model):
    solver._ROWS = None
    f = lambda k: secular(omega / k, k * H, H, tL, tS, model)[0]
    return muller(f, k0 * (1 - 1e-6), k0 * (1 + 1e-6), k0 * (1 + 0.5e-6j))

def across_dip(omega, h, H0, k_flat, tL, tS, model, n=41):
    """Gauss-Legendre over |x| <= s/2 in the variable t = 2x/s; returns c_eff/s-independent quantities:
    mean slowness <Re k>/omega and mean <Im k>, plus k(t) on the nodes."""
    t, w = np.polynomial.legendre.leggauss(n)          # t in (-1, 1), dx = (s/2) dt
    order = np.argsort(np.abs(t))                       # continue from the edges (thin) inward
    ks = np.zeros(n, complex)
    kprev = k_flat
    for i in order[::-1]:                               # largest |t| first: thickness closest to h
        H = h + H0 * (1 - t[i] ** 2)
        kprev = local_k(omega, H, kprev, tL, tS, model)
        ks[i] = kprev
    mean_k = np.sum(w * ks) / 2.0
    return mean_k, t, ks
