"""Preregistered shape-ranking test, new quadrature using parent local modes."""
from pathlib import Path
import csv,json,itertools
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
from scipy.interpolate import CubicSpline
HERE=Path(__file__).resolve().parent
BASE=HERE/"out";OUT=BASE/"independent_followup";OUT.mkdir(exist_ok=True)
SHAPES=("parabolic","triangular","elliptic")
def read(name):
    with (BASE/name).open() as f:return list(csv.DictReader(f))
local=read("local_modes.csv")
d=np.array([float(r["depth"]) for r in local])
K=CubicSpline(d,[float(r["gap_local"]) for r in local])
C=CubicSpline(d,[complex(float(r["C_real"]),float(r["C_imag"])) for r in local])
H=d[-1];kt=.9275
def first(name,width,N):
    s=width/kt;total=0j;phi_end=0.
    if name=="elliptic":
        u=np.linspace(0,np.pi,N+1)
        z=H*np.sin(u);z=np.clip(z,0,H)
        dx=s/2*np.sin(u);dz=H*np.cos(u)
        phi=cumulative_simpson(dx*K(z),x=u,initial=0)
        return simpson(dz*C(z)*np.exp(1j*phi),x=u)
    for sign,lo,hi in ((-1,-1,0),(1,0,1)):
        t=np.linspace(lo,hi,N//2+1)
        if name=="parabolic":z=H*(1-t*t);dz=-2*H*t
        else:z=H*(1-sign*t);dz=np.full_like(t,-sign*H)
        phi=phi_end+cumulative_simpson(s/2*K(z),x=t,initial=0)
        total+=simpson(dz*C(z)*np.exp(1j*phi),x=t);phi_end=phi[-1]
    return total
def baseline(r):
    return r["p"]=="5" and r["epu"]=="2.0" and float(r["Ls"])==3 and float(r["margin"])==1 and int(r["grade"])==(4 if r["shape"]=="elliptic" else 0)
# New SEM ellipse only; earlier parabola and triangle data are read-only.
from shapes import problem,positions,solve
pb=problem(omega=4.956508);i,j=positions(pb)
history=read("wide_checks.csv");rows=[];groups=[]
for width in (60.,80.,100.):
    e=solve(pb,"elliptic",width,6)
    v=[]
    for name in SHAPES:
        sem=float(e["T"][i,j]) if name=="elliptic" else next(float(r["partner"]) for r in history if r["shape"]==name and float(r["width"])==width)
        a=first(name,width,4000);b=first(name,width,8000)
        v.append(dict(shape=name,width=width,sem=sem,first_power=abs(b)**2,first_real=b.real,first_imag=b.imag,
                       amplitude_quadrature_change=abs(a-b),source="new elliptic SEM" if name=="elliptic" else "parent wide_checks.csv"))
    yes=no=tie=0
    for a,b in itertools.combinations(v,2):
        x=a["sem"]-b["sem"];y=a["first_power"]-b["first_power"]
        if min(abs(x),abs(y))<=1e-6:tie+=1
        elif x*y>0:yes+=1
        else:no+=1
    groups.append(dict(width=width,exact=int(yes==3),yes=yes,no=no,tie=tie,
                       sem_rank=" > ".join(r["shape"] for r in sorted(v,key=lambda x:-x["sem"])),
                       integral_rank=" > ".join(r["shape"] for r in sorted(v,key=lambda x:-x["first_power"]))))
    rows.extend(v)
    with (OUT/"wide_ranking.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(groups[-1],flush=True)
yes=sum(r["yes"] for r in groups);no=sum(r["no"] for r in groups);exact=sum(r["exact"] for r in groups)
status="supported" if exact/len(groups)>=.8 and yes/(yes+no)>=.9 else "not supported" if exact/len(groups)<.5 or yes/(yes+no)<.75 else "partly supported"
summary=dict(groups=groups,status=status,exact_fraction=exact/len(groups),pair_fraction=yes/(yes+no))
(OUT/"wide_ranking_summary.json").write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
