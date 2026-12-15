import numpy as np
import core
from reduced import Local

for case, pair, widths in [
    ("x12", ("b1", "b2"), (6.75, 13.5, 20.0)),
    ("x34", ("b3", "b4"), (6.75, 13.0, 18.5, 30.0)),
]:
    pb = core.Problem(case, core.SCAN)
    local = Local(pb, 0.3)
    print(case, local.modes, flush=True)
    inc, partner = pair
    variants = {"pair": pair, "all": local.modes}
    for mode in local.modes:
        if mode not in pair:
            variants["add_" + mode] = (*pair, mode)
            variants["omit_" + mode] = [m for m in local.modes if m != mode]
    solve_chain = pb.chain
    for width in widths:
        original = core.solve(pb, 0.3, width)
        i, j = original["modes"].index(inc), original["modes"].index(partner)
        target = original["t"][i, j]
        results = {}
        for label, keep in variants.items():
            reduced = local.solve(width, keep=keep)
            amplitude = reduced["t"][keep.index(inc), keep.index(partner)]
            results[label] = (round(abs(amplitude)**2, 6), round(abs(amplitude-target), 6))
        print(width, "SEM power", round(abs(target)**2, 6), results, flush=True)
    width = widths[0]
    s = width / pb.kt_ref
    edges = core.half_edges(s, pb.cfg)
    depth = lambda x: core.parabola(x, 0.3, s)
    half_matrix = solve_chain(edges, depth, lambda xa, xb: xb <= -s/2 + 1e-12)
    reflected = pb.mirror(half_matrix)
    direct = solve_chain(-edges[::-1], depth, lambda xa, xb: xa >= s/2 - 1e-12)
    print("relative reflected operator defect", np.linalg.norm(reflected-direct)/np.linalg.norm(direct), flush=True)
