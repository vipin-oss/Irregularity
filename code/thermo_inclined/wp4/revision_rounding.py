import core

for case, inc, partner in [("x12", "b1", "b2"), ("x34", "b3", "b4")]:
    pb = core.Problem(case, core.SCAN)
    for width in (20.0, 30.0, 40.0):
        values = []
        for fraction in (0.0, 0.3, 0.5):
            nominal = width * (1.0 - fraction)
            if fraction:
                half_nominal = nominal / (2.0 * pb.kt_ref)
                profile = core.smoothed(fraction * half_nominal)
                half_support = profile.support(0.3, 2.0 * half_nominal)
                assert abs(2.0 * half_support * pb.kt_ref - width) < 1e-10
                edges = core.half_edges(2.0 * half_nominal, pb.cfg, half_support)
                # Align an element boundary with the change in curvature.
                edges = core.np.unique(core.np.append(edges, -half_nominal * (1.0 - fraction)))
                result = core.solve(pb, 0.3, nominal, profile=profile, edges=edges)
            else:
                result = core.solve(pb, 0.3, width)
            i, j = result["modes"].index(inc), result["modes"].index(partner)
            values.append(float(result["T"][i, j]))
        print(case, width, *values, flush=True)
