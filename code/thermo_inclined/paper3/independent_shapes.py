"""Independent FEM geometry adapter (NOT RUN: scikit-fem unavailable locally).

Uses the independent WP4 Voigt assembly, quadratic triangles, and Bloch port
solver. The geometry is defined independently of shapes.py. No SEM matrices
are passed; only the mode wavenumbers are used to identify Bloch branches.
"""
import os,sys,csv
from pathlib import Path
from dataclasses import replace
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"wp4"))
import indep
import numpy as np
import skfem as fem

class Model(indep.Model):
    def __init__(self,name,levels=0,**kwargs):
        super().__init__(**kwargs);self.name=name;self.levels=levels

    def basis(self,x1,H0,s):
        x1=np.asarray(x1)
        if H0 and s>0:
            a=s/2
            x1=np.unique(np.r_[x1,-a,0.,a])
            for x in (-a,a):
                idx=np.argmin(abs(x1-x))
                if self.levels:
                    extra=[x+(x1[j]-x)*0.5**m for j in (idx-1,idx+1)
                           for m in range(1,self.levels+1)]
                    x1=np.unique(np.r_[x1,extra])
        m1=fem.MeshTri.init_tensor(x1,self.xi)
        m2=fem.MeshTri2.from_mesh(m1)
        X,xi=m2.doflocs.copy()
        if s<=0:
            d=np.zeros_like(X)
        else:
            t=np.abs(2*X/s)
            if self.name=="parabolic":d=H0*np.maximum(0.,1-t*t)
            elif self.name=="triangular":d=H0*np.maximum(0.,1-t)
            elif self.name=="elliptic":d=H0*np.sqrt(np.maximum(0.,1-t*t))
            else:raise ValueError(self.name)
        x2=np.where(xi<=0,-1+(xi+1)*(1+d),
                    np.where(xi<=self.Ls,d+xi*(self.Ls-d)/self.Ls,xi))
        return replace(m2,doflocs=np.array([X,x2])),m1.p[1,m1.t].mean(axis=0)

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("shape",choices=["parabolic","triangular","elliptic"])
    p.add_argument("width",type=float);p.add_argument("--hx",type=float,default=.25)
    p.add_argument("--grade",type=int,default=0);p.add_argument("--nl",type=int,default=3)
    p.add_argument("--ns",type=int,default=5);p.add_argument("--npml",type=int,default=4)
    a=p.parse_args()
    from shapes import problem,positions,solve
    pb=problem(omega=4.956508);i,j=positions(pb)
    model=Model(a.shape,levels=a.grade,hx=a.hx,nl=a.nl,ns=a.ns,npml=a.npml)
    sem=solve(pb,a.shape,a.width,6 if a.shape=="elliptic" else 0)
    ktilde=sem["k"].real/(2*np.pi)
    o=indep.solve(model,pb.Om,.3,a.width/pb.kt_ref,ktilde)
    row=dict(shape=a.shape,width=a.width,hx=a.hx,grade=a.grade,nl=a.nl,ns=a.ns,
             npml=a.npml,partner_fem=float(o["T"][i,j]),partner_sem=float(sem["T"][i,j]),
             ndof=o["ndof"],max_k_difference=float(np.max(abs(o["k"]-sem["k"].real))))
    row["absolute_difference"]=abs(row["partner_fem"]-row["partner_sem"])
    print(row)
    out=HERE/"out";out.mkdir(exist_ok=True)
    path=out/"independent.csv"
    with path.open("a",newline="") as f:
        w=csv.DictWriter(f,fieldnames=row); 
        if f.tell()==0:w.writeheader()
        w.writerow(row)
