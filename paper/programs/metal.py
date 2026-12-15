"""Surface-condition sensitivity: replace the open condition D2 = 0 at x2 = -h by a metallised surface (phi = 0), by a penalty term on
phi (and optionally psi) at the top node line.  Patches F.safe_matrices and core.Problem.column_matrix; nothing else changes."""
import numpy as np, scipy.sparse as sp
from pcommon import *
import core
from core import F, NF
PEN = dict(phi=0.0, psi=0.0)
_orig_safe = F.safe_matrices; _orig_col = core.Problem.column_matrix
def safe(mesh, QM):
    out = _orig_safe(mesh, QM)
    for f, key in ((3, "phi"), (4, "psi")):
        if PEN[key]: out[2][f, f] += -PEN[key]               # K22: same sign as the -eps / -mu blocks
    return out
def column_matrix(self, xa, xb, depth):
    A = _orig_col(self, xa, xb, depth)
    if not (PEN["phi"] or PEN["psi"]): return A
    mesh = self.mesh; p = mesh.p; NY = self.NY; J1 = (xb - xa) / 2
    rows, vals = [], []
    for a in range(p + 1):
        for f, key in ((3, "phi"), (4, "psi")):
            if PEN[key]: rows.append((a * NY + 0) * NF + f); vals.append(-PEN[key] * mesh.w[a] * J1)
    return A + sp.csr_matrix((vals, (rows, rows)), shape=A.shape)
F.safe_matrices = safe; core.Problem.column_matrix = column_matrix
def set_surface(kind, P=1e5):
    PEN["phi"] = P if kind in ("metal", "metal_both") else 0.0
    PEN["psi"] = P if kind == "metal_both" else 0.0
