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
groups={}
for r in read("sweep.csv"):groups.setdefault(("equal_width",float(r["width"])),[]).append(r)
for r in read("pilot.csv"):
    if baseline(r):groups.setdefault(("pilot",float(r["width"])),[]).append(r)
for r in read("matched.csv"):groups.setdefault(("equal_"+r["match"],float(r["reference_width"])),[]).append(r)
records=[];ranks=[]
for (cohort,ref),g in groups.items():
    assert len(g)==3 and set(r["shape"] for r in g)==set(SHAPES), (cohort,ref)
    vals=[]
    for r in g:
        width=float(r["width"]);p=float(r["partner"]);name=r["shape"]
        a=first(name,width,4000);b=first(name,width,8000)
        rec=dict(cohort=cohort,reference_width=ref,shape=name,width=width,sem=p,
                 first_real=b.real,first_imag=b.imag,first_power=abs(b)**2,
                 quadrature_amplitude_change=abs(a-b),absolute_first_power_error=abs(abs(b)**2-p),
                 parent_reduced=float(r["reduced"]) if "reduced" in r and r["reduced"] else None)
        if rec["parent_reduced"] is not None:rec["absolute_reduced_power_error"]=abs(rec["parent_reduced"]-p)
        else:rec["absolute_reduced_power_error"]=None
        records.append(rec);vals.append(rec)
    v=sorted(vals,key=lambda z:z["shape"])
    semrank=" > ".join(z["shape"] for z in sorted(v,key=lambda z:-z["sem"]))
    irank=" > ".join(z["shape"] for z in sorted(v,key=lambda z:-z["first_power"]))
    yes=no=tie=0
    for a,b in itertools.combinations(v,2):
        x=a["sem"]-b["sem"];y=a["first_power"]-b["first_power"]
        if min(abs(x),abs(y))<=1e-6:tie+=1
        elif x*y>0:yes+=1
        else:no+=1
    ranks.append(dict(cohort=cohort,reference_width=ref,sem_rank=semrank,first_rank=irank,
                      exact=int(yes==3),concordant=yes,discordant=no,indeterminate=tie))
def save(name,rows):
    with (OUT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
save("integral_cases.csv",records);save("integral_ranks.csv",ranks)
summary={}
for cohort in sorted(set(r["cohort"] for r in ranks)):
    g=[r for r in ranks if r["cohort"]==cohort];v=[r for r in records if r["cohort"]==cohort]
    exact=sum(r["exact"] for r in g)/len(g);yes=sum(r["concordant"] for r in g);no=sum(r["discordant"] for r in g)
    pair=yes/(yes+no) if yes+no else 0
    status="supported" if exact>=.8 and pair>=.9 else "not supported" if exact<.5 or pair<.75 else "partly supported"
    rr=[r["absolute_reduced_power_error"] for r in v if r["absolute_reduced_power_error"] is not None]
    summary[cohort]=dict(groups=len(g),exact=sum(r["exact"] for r in g),exact_fraction=exact,
                        concordant=yes,discordant=no,indeterminate=sum(r["indeterminate"] for r in g),
                        pair_fraction=pair,status=status,median_first_error=float(np.median([r["absolute_first_power_error"] for r in v])),
                        median_parent_reduced_error=float(np.median(rr)) if rr else None,
                        max_first_power=max(r["first_power"] for r in v),
                        max_amplitude_quadrature_change=max(r["quadrature_amplitude_change"] for r in v))
# Keep historical H2 failure in the new summary, without changing parent outputs.
h2=json.loads((BASE/"summary.json").read_text())["H2"]["triangular"]
summary["historical_H2_failure"]={"widths":"30–42","edge_only_median":h2["median_edge_only_vs_first"],
    "edge_apex_median":h2["median_edge_apex_vs_first"],"status":"not supported in preregistered subset"}
(OUT/"integral_summary.json").write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
