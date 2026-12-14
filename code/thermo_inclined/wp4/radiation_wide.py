"""remaining flux-based radiation checks (wide/other cases) on the lighter scan mesh."""
import radiation as R, core
R.FINE = core.SCAN
lines = ["same as radiation.py, scan mesh (memory limit)"]
for case, H0, sl in (("x34", 0.3, 20), ("x34", 0.1, 5), ("liu075", 0.3, 5), ("iso05", 0.3, 5)):
    lines.append(R.run(case, H0, sl)); print(lines[-1], flush=True)
    open(core.OUT + "/radiation_scanmesh.txt", "w").write("\n".join(lines) + "\n")
