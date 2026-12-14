"""temporary operator modifications (prestress, isentropic moduli); exec-ed by predict.py and strongest.py."""
QM0 = QM[0]
QM1 = QM[1]
class modified:
    """temporarily replace the operator used by the 2-D solver and the coupled-mode model (both media)."""
    def __init__(self, dQ0, dQ1=0): self.d0, self.d1 = dQ0, dQ1
    def __enter__(self):
        QM[0] = (QM0[0] + self.d0, QM0[1]); QM[1] = (QM1[0] + self.d1, QM1[1])
    def __exit__(self, *a): QM[0], QM[1] = QM0, QM1
def dQ_prestress(s0):
    D = np.zeros_like(QM0[0])
    for a in range(3): D[0, 0, a, a] = s0/(7500.0*CL**2)
    return D
def dQ_isentropic(t):
    """T0/(rho C) c_a c_b^T with c_a = (beta_ia, -p_a, -m_a), in the scaling of fe2d.qmat (phi, psi scaled)."""
    c0 = 7500.0*CL**2
    c = np.array([np.r_[t["beta"][:3, a], -t["p"][a]*c0/10.0, -t["m"][a]*c0/500.0] for a in range(2)])
    return 293.0/(t["rho"]*t["Cv"])*np.einsum("ai,bj->abij", c, c)/c0

