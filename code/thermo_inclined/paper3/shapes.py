"""Paper 3 shape solver. Reuses the immutable WP4 column and port blocks."""
import os
import sys
from pathlib import Path
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "wp4"))
import core
import numpy as np

H0 = 0.3
SHAPES = ("parabolic", "triangular", "elliptic")
AREAS = dict(parabolic=2/3, triangular=1/2, elliptic=np.pi/4)

def profile(name):
    def depth(x, H, s):
        t = np.abs(np.asarray(x) * 2 / s)
        z = np.maximum(0., 1-t)
        if name == "parabolic":
            return H*z*(1+t)
        if name == "triangular":
            return H*z
        if name == "elliptic":
            return H*np.sqrt(z*(1+t))
        raise ValueError(name)
    return depth

def problem(cfg=None, case="x12", omega=None):
    _, kt, c = core.FREQ[case]
    return core.Problem(cfg=cfg, Om=omega if omega is not None else 4.956508,
                        kt_ref=kt, b_inc=1 if case=="x12" else 3)

def positions(pb, inc=1, partner=2):
    # Paper 1 pcommon.At.pos: b0 is largest k, not smallest.
    n = len(pb.fp)
    if partner >= n:
        raise RuntimeError("Requested partner is not trapped")
    return n-1-inc, n-1-partner

def solve(pb, name, sl, levels=0, H=H0):
    s = sl/pb.kt_ref
    e = core.half_edges(s, pb.cfg, grade=(levels, 0.5) if levels else None)
    out = core.solve(pb, H, sl, profile=profile(name), edges=e)
    out["edges"] = np.r_[e, -e[-2::-1]]
    return out

if __name__ == "__main__":
    import json, time
    outdir=HERE/"out"; outdir.mkdir(exist_ok=True)
    opt=json.loads((HERE.parents[2]/"paper/data/optima.json").read_text())["x12_CLEVITE"]
    _, kt, c=core.FREQ["x12"]
    pb=problem(omega=opt["r"]*2*np.pi*kt*c)
    i,j=positions(pb)
    start=time.perf_counter()
    a=core.solve(pb,H0,opt["s"])
    b=solve(pb,"parabolic",opt["s"])
    record=dict(omega=pb.Om,width=opt["s"],modes=a["modes"],
                k=a["k"].real.tolist(),indices=[i,j],
                original=float(a["T"][i,j]),general=float(b["T"][i,j]),
                max_matrix_difference=float(np.max(np.abs(a["T"]-b["T"]))),
                stored_reference=opt["partner"],seconds=time.perf_counter()-start)
    print(json.dumps(record,indent=2),flush=True)
    (outdir/"baseline.json").write_text(json.dumps(record,indent=2))
    if abs(record["general"]-opt["partner"])>1e-5 or record["max_matrix_difference"]>1e-8:
        raise SystemExit("Baseline failed; do not start other profiles")
