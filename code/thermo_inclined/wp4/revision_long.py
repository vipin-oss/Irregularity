import core

_, kt_ref, c_ref = core.FREQ["x34"]
omega_ref = 2.0 * core.np.pi * kt_ref * c_ref
cfg = dict(core.SCAN, Ls=4.5, beta=6.0, p=6)
for ratio in (0.9196, 0.9206, 0.9216):
    problem = core.Problem(cfg=cfg, Om=ratio * omega_ref, kt_ref=kt_ref, b_inc=3)
    for width in (57.6, 58.6, 59.6):
        result = core.solve(problem, 0.3, width)
        i, j = result["modes"].index("b3"), result["modes"].index("b4")
        print(ratio, width, result["T"][i, j], result["rad"][i], result["recip"], flush=True)
