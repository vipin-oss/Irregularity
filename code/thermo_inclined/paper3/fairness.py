"""Upper-pair SEM fairness tests; durable per-row journals in a new directory."""
from shapes import *
import completion as cp
import argparse,csv,json,os,itertools,time
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
OUT=HERE/"out"/"fairness";OUT.mkdir(exist_ok=True)
cp.OUT=OUT
OMEGA=6.9898826868350925
REF=58.59023385770698
TOL=.005
def upper(pb,name,w):
    q=cp.evaluate(pb,name,float(w),6 if name=="elliptic" else 0,"b3","b4")
    q["incident_residual"]=q.pop("b3_power")
    return q
def pb_upper(deep=False):
    cfg=dict(core.SCAN,Ls=4.5,Lp=3.,nS=6,nP=5) if deep else None
    return problem(cfg,case="x34",omega=OMEGA)
def phase_rates(pb):
    j=cp.Journal("scaled_gap.csv",("depth_index",))
    ds=H0*.5*(1-np.cos(np.pi*np.arange(41)/40))
    for ix,d in enumerate(ds):
        if j.get(depth_index=ix):continue
        md=core.F.Modes(core.F.safe_matrices(pb.mesh,core.QM),pb.Om*(1+d))
        fp=core.RS.trapped(md)
        if len(fp)<5:raise RuntimeError("Scaled upper pair not available")
        a,b=fp[-4],fp[-5]
        labs=[core.RS.label(md.k[x].real/(2*np.pi),pb.Om*(1+d)/md.k[x].real) for x in (a,b)]
        j.add(dict(depth_index=ix,depth=float(d),omega_scaled=float(pb.Om*(1+d)),
                   trapped_count=len(fp),label_b3=int(labs[0]),label_b4=int(labs[1]),
                   k_b3=float(md.k[a].real),k_b4=float(md.k[b].real),
                   gap_scaled=float((md.k[a].real-md.k[b].real)/(1+d))))
    rows=sorted(j.rows,key=lambda r:int(r["depth_index"]))
    if any((int(r["label_b3"]),int(r["label_b4"]))!=(3,4) for r in rows):
        raise RuntimeError("Scaled-guide mode label mismatch; inspect scaled_gap.csv before matched solves")
    gap=CubicSpline([float(r["depth"]) for r in rows],[float(r["gap_scaled"]) for r in rows])
    def rate(name,N):
        t=-np.cos(np.linspace(0,np.pi,N+1)) if name=="elliptic" else np.linspace(-1,1,N+1)
        d=profile(name)(t,H0,2.)
        dm=(d[:-1]+d[1:])/2 if name=="elliptic" else profile(name)((t[1:]+t[:-1])/2,H0,2.)
        return float(np.sum(np.diff(t)*gap(dm)/(2*pb.kt_ref)))
    rates={name:rate(name,2000) for name in SHAPES}
    if not all(np.isfinite(x) and x>0 for x in rates.values()):raise RuntimeError(rates)
    cp.finish("phase_rates.json",dict(rate_per_width=rates,quadrature_4000={s:rate(s,4000) for s in SHAPES},
        reference_width=REF,reference_phase=rates["parabolic"]*REF,kt_ref=pb.kt_ref))
    return rates
def matched():
    pb=pb_upper();rates=phase_rates(pb);j=cp.Journal("matched.csv",("match","shape"))
    def add(name,w,match):
        if j.get(match=match,shape=name):return
        q=upper(pb,name,w)
        q.update(match=match,phase=rates[name]*w,area=H0*w/pb.kt_ref*AREAS[name],reference_width=REF)
        j.add(q)
    add("parabolic",REF,"reference")
    for match in ("phase","area"):
        for name in SHAPES[1:]:
            w=REF*(rates["parabolic"]/rates[name] if match=="phase" else AREAS["parabolic"]/AREAS[name])
            add(name,w,match)
    ref=next(r for r in j.rows if r["match"]=="reference")
    groups={}
    for match in ("phase","area"):
        v=[ref]+[r for r in j.rows if r["match"]==match]
        p={r["shape"]:float(r["partner"]) for r in v}
        groups[match]=dict(ranking=">".join(sorted(p,key=p.get,reverse=True)),power=p,
            width={r["shape"]:float(r["width"]) for r in v},
            absolute_power_differences={a+"-"+b:abs(p[a]-p[b]) for a,b in itertools.combinations(p,2)},
            phase_spread=max(float(r["phase"]) for r in v)-min(float(r["phase"]) for r in v),
            area_spread=max(float(r["area"]) for r in v)-min(float(r["area"]) for r in v))
    cp.finish("matched_summary.json",groups)
def scan(name,batch):
    # batch is an integer index 0..8 of the prescribed 161-point grid.
    if not 0<=batch<=8:raise ValueError(batch)
    j=cp.Journal(f"scan_{name}_{batch:02d}.csv",("width",))
    pb=pb_upper()
    for ix in range(batch*20,min((batch+1)*20,161)):
        w=20.+ix*.5
        if j.get(width=w):continue
        j.add(upper(pb,name,w))
def read_scan(name):
    rows=[]
    for batch in range(9):
        path=OUT/f"scan_{name}_{batch:02d}.csv"
        if not path.exists():raise RuntimeError("Grid batch not complete: "+str(path))
        rows+=cp.read(path)
    rows.sort(key=lambda r:float(r["width"]))
    if [float(r["width"]) for r in rows]!=[20.+i*.5 for i in range(161)]:raise RuntimeError("Missing or duplicate grid keys")
    return rows
def refine(name):
    rows=read_scan(name);v=np.array([float(r["partner"]) for r in rows]);w=np.array([float(r["width"]) for r in rows])
    peaks=[i for i in range(len(v)) if (i==0 or v[i]>=v[i-1]) and (i==len(v)-1 or v[i]>=v[i+1])]
    peaks=sorted(peaks,key=lambda i:(-v[i],i))[:3]
    j=cp.Journal(f"refine_{name}.csv",("bracket","width"))
    pb=pb_upper();candidates=list(rows);brackets=[]
    for rank,i in enumerate(peaks):
        if i in (0,len(v)-1):
            brackets.append(dict(rank=rank,grid_width=float(w[i]),kind="edge",local_search=False));continue
        key=str(rank)
        def fun(x):
            width=float(x);r=j.get(bracket=key,width=width)
            if not r:
                q=upper(pb,name,width);q["bracket"]=key;r=j.add(q)
            return -float(r["partner"])
        z=minimize_scalar(fun,bounds=(float(w[i-1]),float(w[i+1])),method="bounded",options={"xatol":.002,"maxiter":18})
        brackets.append(dict(rank=rank,grid_width=float(w[i]),bounds=[float(w[i-1]),float(w[i+1])],
                             x=float(z.x),power=float(-z.fun),success=bool(z.success),nfev=int(z.nfev)))
    candidates+=j.rows
    best=max(candidates,key=lambda r:float(r["partner"]))
    cp.finish(f"best_{name}.json",dict(shape=name,grid_cases=len(rows),refinement_cases=len(j.rows),
        brackets=brackets,best_width=float(best["width"]),best_power=float(best["partner"]),
        location="edge" if float(best["width"]) in (20.,100.) else "interior local candidate"))
def depth(stage):
    j=cp.Journal("upper_depth_"+stage+".csv",("shape","Ls"))
    pbs={3.:pb_upper(),4.5:pb_upper(True)}
    for name in SHAPES[1:]:
        w=REF if stage=="common" else json.loads((OUT/f"best_{name}.json").read_text())["best_width"]
        for Ls,pb in pbs.items():
            if j.get(shape=name,Ls=Ls):continue
            j.add(upper(pb,name,w))
    result={}
    for name in SHAPES[1:]:
        a,b=[j.get(shape=name,Ls=Ls) for Ls in (3.,4.5)]
        p,q=float(a["partner"]),float(b["partner"]);r,s=float(a["reciprocity"]),float(b["reciprocity"])
        result[name]=dict(width=float(a["width"]),partner_3h=p,partner_4_5h=q,absolute_power_change=abs(q-p),
            partner_stable=abs(q-p)<TOL,reciprocity_3h=r,reciprocity_4_5h=s,reciprocity_change=s-r,reciprocity_decreased=s<r,
            partner_reciprocity_3h=float(a["partner_reciprocity"]),partner_reciprocity_4_5h=float(b["partner_reciprocity"]))
    cp.finish("upper_depth_"+stage+"_summary.json",result)
def renamed_lower():
    # Byte-level source journals remain unchanged; export semantically named columns.
    for name in ("wide","depth"):
        source=HERE/"out"/"completion"/(name+".csv")
        rows=cp.read(source)
        if len(rows)!=(9 if name=="wide" else 12):raise RuntimeError("Incomplete recovered "+name)
        keys=("width","variation") if name=="wide" else ("width","shape","Ls")
        j=cp.Journal("lower_"+name+".csv",keys)
        for row in rows:
            if j.get(**{k:row[k] for k in keys}):continue
            row["b3_fourth"]=row.pop("b3_power")
            j.add(row)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["matched","scan","refine","depth-common","depth-best","rename-lower"])
    ap.add_argument("--shape",choices=SHAPES);ap.add_argument("--batch",type=int)
    a=ap.parse_args()
    if a.stage=="matched":matched()
    elif a.stage=="scan":scan(a.shape,a.batch)
    elif a.stage=="refine":refine(a.shape)
    elif a.stage=="rename-lower":renamed_lower()
    else:depth("common" if a.stage=="depth-common" else "best")
