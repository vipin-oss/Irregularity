"""Zero-depth switch and direct comparison of all profile wrappers."""
from shapes import *
import json
pb=problem(omega=4.956508)
out={}
for name in SHAPES:
    o=solve(pb,name,9.915,0,H=0.)
    T=o["T"];R=o["R"]
    out[name]=dict(max_offdiag=float(np.max(abs(T-np.diag(np.diag(T))))),
                   max_transmission_diagonal_error=float(np.max(abs(np.diag(T)-1))),
                   max_reflected=float(np.max(R)),max_abs_deficit=float(np.max(abs(o["rad"]))))
(HERE/"out"/"flat_check.json").write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
