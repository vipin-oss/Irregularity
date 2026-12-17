"""SEM-only completion. Durable CSV checkpoint, one row per finished case.
Run wide, upper or depth. Re-run the same command to resume missing cases.
No inherited file is written. Numerical library threads set in shapes.py.
"""
from shapes import *
import argparse,csv,json,time,os,itertools
OUT=HERE/"out"/"completion"
OUT.mkdir(exist_ok=True)
BASE=HERE/"out"/"independent_followup"
PRIOR=HERE/"out"/"sensitivity_followup"
TOL=.005
def read(path):
    with path.open(newline="") as f:return list(csv.DictReader(f))
def finish(name,data):
    path=OUT/name
    if path.exists():
        # Never overwrite a previously generated summary.
        if json.loads(path.read_text())!=data:raise RuntimeError("Existing summary differs: "+str(path))
        return
    with path.open("x") as f:
        json.dump(data,f,indent=2);f.flush();os.fsync(f.fileno())
    print(json.dumps(data),flush=True)
class Journal:
    def __init__(self,name,keys):
        self.path=OUT/name;self.keys=keys
        self.rows=read(self.path) if self.path.exists() and self.path.stat().st_size else []
        self.ids={}
        for row in self.rows:
            if None in row or any(v is None for v in row.values()):raise RuntimeError("Incomplete checkpoint row")
            k=tuple(row[x] for x in keys)
            if k in self.ids:raise RuntimeError("Duplicate case "+str(k))
            self.ids[k]=row
    def get(self,**kw):return self.ids.get(tuple(str(kw[x]) for x in self.keys))
    def add(self,r):
        k=tuple(str(r[x]) for x in self.keys)
        if k in self.ids:raise RuntimeError("Duplicate case "+str(k))
        exists=self.path.exists() and self.path.stat().st_size>0
        with self.path.open("a" if exists else "w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(r))
            if not exists:w.writeheader()
            w.writerow(r);f.flush();os.fsync(f.fileno())
        # Reload persisted representation and validate immediately.
        self.rows=read(self.path);row=self.rows[-1]
        if tuple(row[x] for x in self.keys)!=k:raise RuntimeError("Checkpoint mismatch")
        self.ids[k]=row
        print("Saved "+str(k),flush=True)
        return row
def evaluate(pb,name,w,grade,inc,partner):
    start=time.perf_counter();o=solve(pb,name,w,grade);labels=o["modes"]
    if len(set(labels))!=len(labels) or inc not in labels or partner not in labels:
        raise RuntimeError("Non-unique or absent tracked labels: "+str(labels))
    i=labels.index(inc);j=labels.index(partner)
    T=o["T"];R=o["R"];diff=np.abs(T-T.T)
    a,b=np.unravel_index(diff.argmax(),diff.shape)
    t={lab:float(T[i,k]) for k,lab in enumerate(labels)}
    r={lab:float(R[i,k]) for k,lab in enumerate(labels)}
    other=[k for k,lab in enumerate(labels) if lab!="b4"]
    return dict(shape=name,width=w,omega=pb.Om,incident=inc,partner_label=partner,grade=grade,
                p=pb.cfg["p"],epu=pb.cfg["epu"],Ls=pb.cfg["Ls"],Lp=pb.cfg["Lp"],nS=pb.cfg["nS"],nP=pb.cfg["nP"],
                modes=";".join(labels),k=json.dumps([[float(k.real),float(k.imag)] for k in o["k"]]),
                partner=t[partner],T=json.dumps(t),R=json.dumps(r),T_matrix=json.dumps(T.tolist()),
                b3_power=t["b3"]+r["b3"] if "b3" in labels else "",
                outside_selected=float(o["rad"][i]),reciprocity=float(o["recip"]),
                max_reciprocity_pair=labels[a]+";"+labels[b],
                partner_reciprocity=float(diff[i,j]),reciprocity_excluding_b4=float(diff[np.ix_(other,other)].max()),
                seconds=time.perf_counter()-start)
def wide():
    j=Journal("wide.csv",("width","variation"))
    data=read(BASE/"wide_ranking.csv")
    old={(float(r["width"]),r["variation"]):r for r in read(PRIOR/"wide_sensitivity_partial_console.csv")}
    pbs={"base":problem(omega=4.956508),"p6":problem(dict(core.SCAN,p=6),omega=4.956508)}
    ranking=lambda x:">".join(sorted(x,key=x.get,reverse=True))
    for w in (60.,80.,100.):
        v={r["shape"]:float(r["sem"]) for r in data if float(r["width"])==w}
        for key,g in (("base",4),("base",8),("p6",6)):
            variation=f"{key}_grade{g}"
            if j.get(width=w,variation=variation):continue
            r=evaluate(pbs[key],"elliptic",w,g,"b1","b2")
            previous=old.get((w,variation));rank=ranking(dict(v,elliptic=r["partner"]))
            r.update(variation=variation,reference=v["elliptic"],abs_difference=abs(r["partner"]-v["elliptic"]),
                stable=abs(r["partner"]-v["elliptic"])<=TOL,rank=rank,reference_rank=ranking(v),rank_unchanged=rank==ranking(v),
                console_reference=float(previous["partner"]) if previous else "",
                abs_difference_from_console=abs(r["partner"]-float(previous["partner"])) if previous else "")
            j.add(r)
    rows=j.rows
    finish("wide_summary.json",dict(cases=len(rows),stable=sum(r["stable"]=="True" for r in rows),
        rank_unchanged=sum(r["rank_unchanged"]=="True" for r in rows),
        max_abs_difference=max(float(r["abs_difference"]) for r in rows),
        console_comparisons=sum(bool(r["console_reference"]) for r in rows),
        max_console_difference=max(float(r["abs_difference_from_console"]) for r in rows if r["console_reference"])))
def upper():
    opt=json.loads((HERE.parents[2]/"paper/data/optima.json").read_text())["x34_CLEVITE_long"]
    _,kt,c=core.FREQ["x34"];omega=opt["r"]*2*np.pi*kt*c
    pb=problem(case="x34",omega=omega);w=opt["s"];ref=opt["partner"]
    j=Journal("upper.csv",("shape",))
    for name in SHAPES:
        r=j.get(shape=name)
        if not r:
            q=evaluate(pb,name,w,6 if name=="elliptic" else 0,"b3","b4")
            q["delta_vs_historical_parabola"]=q["partner"]-ref
            r=j.add(q)
        if name=="parabolic" and abs(float(r["partner"])-ref)>TOL:
            raise RuntimeError("Parabola gate failed; do not run other shapes")
    v={r["shape"]:float(r["partner"]) for r in j.rows}
    finish("upper_summary.json",dict(cases=len(v),ranking=">".join(sorted(v,key=v.get,reverse=True)),
        expected_order="parabolic>elliptic>triangular",
        differences={a+"-"+b:abs(v[a]-v[b]) for a,b in itertools.combinations(v,2)},
        partner=v,parabola_gate_difference=abs(v["parabolic"]-ref),
        reciprocity={r["shape"]:float(r["reciprocity"]) for r in j.rows}))
def depth():
    j=Journal("depth.csv",("width","shape","Ls"))
    for Ls in (3,12):
        cfg=dict(core.SCAN,Ls=float(Ls),Lp=2*Ls/3,nS=4*Ls//3,nP=Ls)
        pb=problem(cfg,omega=4.956508)
        for w in (4.,24.):
            for name in SHAPES:
                if j.get(width=w,shape=name,Ls=float(Ls)):continue
                j.add(evaluate(pb,name,w,4 if name=="elliptic" else 0,"b1","b2"))
    def pair(a,b):
        v=float(a["outside_selected"]);b3=float(b["b3_power"]) if b["b3_power"] else None
        delta=abs(float(a["partner"])-float(b["partner"]))
        frac=b3/v if b3 is not None and v>0 else None
        return dict(width=float(a["width"]),shape=a["shape"],partner_3h=float(a["partner"]),partner_12h=float(b["partner"]),
          absolute_partner_change=delta,partner_stable=delta<TOL,power_outside_3h=v,b3_power_12h=b3,
          share=frac,material=frac is not None and frac>.1,power_outside_12h=float(b["outside_selected"]))
    new=[pair(j.get(width=w,shape=s,Ls=3.),j.get(width=w,shape=s,Ls=12.)) for w in (4.,24.) for s in SHAPES]
    old=read(PRIOR/"depth_pilot.csv")
    prev=[pair(next(r for r in old if r["shape"]==s and float(r["Ls"])==3),
               next(r for r in old if r["shape"]==s and float(r["Ls"])==12)) for s in SHAPES]
    finish("depth_summary.json",dict(new=new,recomputed_parent_9_915=prev,
        stable=sum(r["partner_stable"] for r in new),material=sum(r["material"] for r in new)))
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["wide","upper","depth"]);a=ap.parse_args()
    {"wide":wide,"upper":upper,"depth":depth}[a.stage]()
