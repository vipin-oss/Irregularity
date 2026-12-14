"""2-D wave solver with a spatially varying initial stress sigma0_ab(x1, x2) (initial-stress term only:
int sigma0_ab d_a v_j d_b w_j, j = 1..3).  Flat ends carry the flat-layer value s0_flat (port modes)."""
import scipy.sparse as sp
from static import *
exec(open(os.path.join(ADIR, "..", "wp5", "operators.py")).read())

class FieldProblem(Problem):
    """field(x1, x2, layer) -> (s11, s12, s22)/c0 ; s0 = flat-layer sigma11 (Pa)."""
    def __init__(self, s0, field, **kw):
        self.field = field
        with modified(dQ_prestress(s0), 0):
            super().__init__(**kw)

    def column_matrix(self, xa, xb, depth):
        A = super().column_matrix(xa, xb, depth)                  # operator WITHOUT initial stress
        mesh = self.mesh; p = mesh.p; n1 = p+1
        J1 = (xb-xa)/2; X1 = xa + (mesh.xg+1)*J1; d = depth(X1)
        x0 = mesh.x; lay = x0 <= 0; sub = (x0 > 0) & (x0 <= mesh.Ls + 1e-14)
        X2 = np.tile(x0, (n1, 1))
        X2[:, lay] = -1 + (x0[lay]+1)[None, :]*(1+d[:, None])
        X2[:, sub] = d[:, None] + x0[sub][None, :]*((mesh.Ls-d)/mesh.Ls)[:, None]
        vals = []
        for ey in range(mesh.ne):
            n = n1*n1; Ke = np.zeros((n, NF, n, NF), complex)
            if not mesh.pml[ey]:
                x2 = X2[:, ey*p:ey*p+n1].ravel()
                xxi = self.Dxi @ x2; xeta = self.Deta @ x2
                G = (self.Dxi/J1 - (xxi/(J1*xeta))[:, None]*self.Deta, self.Deta/xeta[:, None]); wd = self.Wq*J1*xeta
                s11, s12, s22 = self.field(np.repeat(X1, n1), x2, mesh.mat[ey] == 0)
                sg = ((s11, s12), (s12, s22))
                K = sum(G[a].T @ ((wd*sg[a][b])[:, None]*G[b]) for a in range(2) for b in range(2))
                for j in range(3): Ke[:, j, :, j] = K
            vals.append(Ke.reshape(-1))
        return A + sp.csr_matrix((np.concatenate(vals), (self.rows, self.cols)), shape=A.shape)

    def chain(self, edges, depth, flat_test):
        Z = None                                                  # no flat-column cache: the stress varies everywhere
        for xa, xb in zip(edges[:-1], edges[1:]):
            Zc = self.column_schur(xa, xb, depth)
            Z = Zc if Z is None else F.cascade([Z, Zc])
        return Z

def uniform_field(s0):
    def f(x1, x2, layer):
        z = np.zeros(len(x1)); return (z + (s0/C0 if layer else 0.0), z, z)
    return f
