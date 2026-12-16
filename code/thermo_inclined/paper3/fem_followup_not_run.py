"""Independent FEM follow-up driver — NOT RUN (scikit-fem installation failed).

The parent adapter and original independent Voigt/P3 implementation remain unchanged.
Run gate first. Only a successful gate allows the six requested cases.
"""
from pathlib import Path
import argparse,csv,json
import numpy as np
from independent_shapes import Model,indep
from shapes import problem,positions,solve
HERE=Path(__file__).resolve().parent
OUT=HERE/"out"/"independent_followup"
OUT.mkdir(exist_ok=True)
def one(name,width,omega,hx,nl,ns,npml,grade,gate=False):
    pb=problem(omega=omega);i,j=positions(pb)
    # Paper 1 independent-program truncation for its benchmark; common Paper 3
    # physical/truncation dimensions for new shape checks. PML stretch of the
    # independent implementation is cubic, not the SEM's quadratic stretch.
    cfg=dict(Ls=4.,Lp=2.5,beta=4.) if gate else dict(Ls=3.,Lp=2.,beta=3.)
    model=Model(name,levels=grade,hx=hx,nl=nl,ns=ns,npml=npml,**cfg)
    sem=solve(pb,name,width,6 if name=="elliptic" else 0)
    ksem=sem["k"].real
    pt=indep.Ports(model,pb.Om)
    ids=indep.pick(pt,ksem/(2*np.pi))
    if len(set(ids))!=len(ids) or np.any(pt.P[ids]<=0):
        raise RuntimeError("Bloch mode selection not unique and forward")
    rel=float(np.max(abs(pt.k[ids].real-ksem)/abs(ksem)))
    if rel>0.01:
        raise RuntimeError("Bloch wavenumber matching failed")
    o=indep.solve(model,pb.Om,.3,width/pb.kt_ref,ksem/(2*np.pi),margin=1.,pt=pt)
    p=float(o["T"][i,j]);q=float(sem["T"][i,j]);difference=abs(p-q)
    tol=6e-4 if gate else 5e-3
    return dict(shape=name,width=width,omega=omega,hx=hx,nl=nl,ns=ns,npml=npml,
                grade=grade,**cfg,partner_fem=p,partner_sem=q,abs_difference=difference,
                tolerance=tol,passed=bool(difference<=tol),ndof=o["ndof"],
                max_relative_k_mismatch=rel,selected_bloch_indices=";".join(map(str,ids)),
                power_outside_selected_trapped_modes=float(1-o["T"][i].sum()-o["R"][i].sum()))
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["gate","cases"])
    ap.add_argument("--hx",type=float,default=.25);ap.add_argument("--nl",type=int,default=3)
    ap.add_argument("--ns",type=int,default=5);ap.add_argument("--npml",type=int,default=4)
    ap.add_argument("--elliptic-grade",type=int,default=4);a=ap.parse_args()
    gatefile=OUT/"fem_gate.json"
    args=(a.hx,a.nl,a.ns,a.npml)
    if a.stage=="gate":
        if gatefile.exists():raise SystemExit("Preserve existing gate file; run in a fresh worktree.")
        r=one("parabolic",9.9145,4.956295,*args,0,gate=True)
        with gatefile.open("x") as f:json.dump(r,f,indent=2)
        print(r)
        if not r["passed"]:raise SystemExit("Gate FAILED; other shapes prohibited.")
    else:
        if not gatefile.exists() or not json.loads(gatefile.read_text())["passed"]:
            raise SystemExit("Gate not passed; no shape runs.")
        path=OUT/"independent_cases.csv"
        with path.open("x",newline="") as f:
            writer=None
            for name in ("parabolic","triangular","elliptic"):
                for width in (4.,9.915):
                    r=one(name,width,4.956508,*args,a.elliptic_grade if name=="elliptic" else 0)
                    if writer is None:
                        writer=csv.DictWriter(f,fieldnames=r);writer.writeheader()
                    writer.writerow(r);f.flush();print(r,flush=True)
