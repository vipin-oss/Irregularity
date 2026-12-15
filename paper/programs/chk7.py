"""Audit checks on the flat-guide modes: (i) biorthogonality of the reciprocity form, (ii) power sign and
mirror pairing, (iii) cross-power between distinct trapped modes; both data sets, M1..M4 frequency points."""
import json
from pcommon import *
import fe2d as F2
res = {}
for name in ("CLEVITE", "TC20"):
    for case in ("x12", "x34"):
        a = At(name, case, 1.0); md = a.pb.md; fp = a.pb.fp; pr = md.pair()
        # (i) reciprocity form J(i,j) = W_i^T F_j - F_i^T W_j between forward i and backward partner of j
        J = np.array([[md.recip(i, pr[j]) for j in fp] for i in fp])
        d = np.abs(np.diag(J)); off = np.abs(J - np.diag(np.diag(J))).max()
        # (ii) powers
        P = md.P[fp]
        # (iii) power orthogonality W_i^H F_j - F_i^H W_j = 0 for distinct trapped modes
        m = md.W[:, fp]; f = md.F[:, fp]
        cross = max(abs(m[:, i].conj() @ f[:, j] - f[:, i].conj() @ m[:, j]) for i in range(len(fp)) for j in range(len(fp)) if i != j)
        res[f"{name}_{case}"] = dict(n_trapped=len(fp), power_all_positive=bool((P > 0).all()), diag_J_min=float(d.min()), offdiag_J_max=float(off),
                                      max_cross_power=float(cross), pair_err=float(max(abs(md.k[pr[i]] + md.k[i]) for i in fp)))
print(json.dumps(res, indent=1)); json.dump(res, open(os.path.join(DATA, "audit_modes.json"), "w"), indent=1)
