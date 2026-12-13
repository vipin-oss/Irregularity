"""Shared setup for the WP1 scripts."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..")); sys.path.insert(0, os.path.join(HERE, "..", "..", "benchmark_liu2008"))
import numpy as np
from materials import PZT4, CoFe2O4, tensors, thermal_prestress
import liu2008_table1 as T1
from love_pe_pm import bulk_speed, roots_in_c
import solver_v2 as S2
CL = bulk_speed(T1.PZT4)            # normalising speed: stiffened SH speed of the PZT-4 layer (Liu)
H = 1e-6
FOURIER = dict(law="fourier")
OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)

def media(gdeg, thermal=False, dT=0.0):
    tL, tS = tensors(PZT4, np.radians(gdeg), thermal), tensors(CoFe2O4, np.radians(gdeg), thermal)
    if dT:
        tL["s0"] = thermal_prestress(tL, tS, dT)[0, 0]
    return tL, tS

def c_limit(tS, h=H, lo=0.5, hi=1.5, tol=1e-12):
    """Limiting speed of the half-space (heat off): the lowest c at which a substrate partial wave
    becomes non-decaying (|Im p| -> 0).  Independent of k for the elastic partial waves."""
    k = 2 * np.pi / h
    def ndec(c):
        p, _, _ = S2.partial_waves(tS, k * c * CL, k, 1.0, 1.0)
        pe = p[np.abs(p) < 50]                   # exclude the (decoupled) thermal waves
        return np.min(np.abs(pe.imag))
    cs = np.linspace(lo, hi, 2001)
    v = np.array([ndec(c) for c in cs])
    j = np.argmax(v < 1e-7)
    a, b = cs[j - 1], cs[j]
    while b - a > tol:
        m = (a + b) / 2
        if ndec(m) < 1e-7: b = m
        else: a = m
    return a * CL

def save(name, lines):
    with open(os.path.join(OUT, name), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[-3:]))
