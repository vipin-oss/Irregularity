"""closure checks: material sets and helpers.  PZT4_CLEVITE stays the reference; TC20 is Tang & Cao at 20 C."""
import os, sys, csv
import numpy as np, pandas as pd
CDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(CDIR, "..", "wp5"))
from common5 import *
from thermal import CL
from common3 import DATASETS, CoFe2O4
from materials import tensors, EPS0
TAB = pd.read_csv(os.path.join(CDIR, "tang_cao_tableI.csv"), comment="#").set_index("T_C")
LAY = DATASETS["PZT4_CLEVITE"]
def tang_cao(T):
    r = TAB.loc[T]; G = 1e10
    m = dict(LAY)                                  # keys not used by the heat-off solver are left as they are
    m.update(name=f"PZT-4 Tang-Cao {T} C", c11=r.c11*G, c12=r.c12*G, c13=r.c13*G, c33=r.c33*G, c44=r.c44*G,
             c66=(r.c11-r.c12)/2*G, e15=r.e15, e31=r.e31, e33=r.e33, eps11=r.eps11*EPS0, eps33=r.eps33*EPS0, rho=7609.2)
    return m                                       # mu11, mu33 (not in that data set): as in the reference
def qm(m): return F.qmat(tensors(m, np.radians(45), False), CL)
QREF = (QM[0], QM[1])
assert np.allclose(qm(LAY)[0], QM[0][0]) and np.allclose(qm(LAY)[1], QM[0][1])
class layer:
    """use (Q, M) of the given layer material in ports AND columns."""
    def __init__(self, qml): self.q = qml
    def __enter__(self): QM[0] = self.q
    def __exit__(self, *a): QM[0] = QREF[0]
CASES = {"x12": dict(freq="x12", inc=1, out=2), "x34": dict(freq="x34", inc=3, out=4),
         "liu075": dict(freq="liu075", inc=1, out=2)}
SREF = {"x12": 6.6631, "x34": 6.7629, "liu075": 12.0532, "strongest": 9.9127}
