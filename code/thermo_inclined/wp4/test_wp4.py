"""WP4 regression tests (about 1 minute).  python3 test_wp4.py"""
import os, hashlib
import numpy as np
from core import *
from reduced import Local

def T_of(o, inc):
    return dict(zip(o["modes"], o["T"][o["modes"].index(inc)]))

def test_wp3_numbers():
    ref = {("x12", 0.3, 5): ("b1", "b2", 0.72019), ("x12", 0.3, 20): ("b1", "b2", 0.59672),
           ("x34", 0.1, 5): ("b3", "b4", 0.14688), ("x34", 0.1, 20): ("b3", "b4", 0.68312)}
    pbs = {}
    for (c, H0, sl), (inc, par, v) in ref.items():
        pb = pbs.setdefault(c, Problem(c, FINE))
        got = T_of(solve(pb, H0, sl), inc)[par]
        assert abs(got - v) < 2e-5, (c, H0, sl, got, v)

def test_flat_guide():
    pb = Problem("x12", SCAN); o = solve(pb, 0.0, 8)
    # measured discretization floor: 6e-8 (scan mesh), 3e-10 (fine mesh)
    assert np.abs(o["T"] - np.eye(len(pb.fp))).max() < 1e-6 and o["R"].max() < 1e-6

def test_reduced_model():
    pb = Problem("x12", SCAN); L = Local(pb, 0.3, nd=31)
    for sl in (8, 20):
        a = T_of(solve(pb, 0.3, sl), "b1"); r = L.solve(sl, keep=["b1", "b2"])
        assert abs(T_of(r, "b1")["b2"] - a["b2"]) < 0.02

if __name__ == "__main__":
    for t in (test_wp3_numbers, test_flat_guide, test_reduced_model):
        t(); print("passed", t.__name__)
