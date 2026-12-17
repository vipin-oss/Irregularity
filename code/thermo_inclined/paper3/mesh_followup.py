"""Preregistered fixed-point SEM mesh sensitivity; does not modify earlier outputs."""
from shapes import *
import csv,json,time,argparse
OUT=HERE/"out"/"sensitivity_followup"
OUT.mkdir(exist_ok=True)
BASE=HERE/"out"/"independent_followup"
def read(name):
    with (BASE/name).open() as f:return list(csv.DictReader(f))
def run(pb,name,width,grade,ref):
    start=time.perf_counter()
    o=solve(pb,name,width,grade)
    if len(set(o["modes"]))!=len(o["modes"]):raise RuntimeError(o["modes"])
    i=o["modes"].index("b1");j=o["modes"].index("b2")
    val=float(o["T"][i,j])
    return dict(shape=name,width=width,p=pb.cfg["p"],epu=pb.cfg["epu"],grade=grade,partner=val,reference=ref,delta=val-ref,
                outside_trapped=float(o["rad"][i]),reciprocity=float(o["recip"]),seconds=time.perf_counter()-start)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["extrema","wide"]);a=ap.parse_args()
    path=OUT/(a.stage+"_sensitivity.csv")
    rows=[]
    cfgs=[("p6",dict(core.SCAN,p=6)),("epu3",dict(core.SCAN,epu=3.))]
    pbs={key:problem(cfg,omega=4.956508) for key,cfg in cfgs}
    pbs["base"]=problem(omega=4.956508)
    with path.open("x",newline="") as f:
        writer=None
        def emit(r):
            nonlocal writer
            if writer is None:writer=csv.DictWriter(f,fieldnames=r);writer.writeheader()
            writer.writerow(r);f.flush();rows.append(r);print(json.dumps(r),flush=True)
        if a.stage=="extrema":
            for q in read("refined_extrema.csv"):
                for key in ("p6","epu3"):
                    r=run(pbs[key],q["shape"],float(q["refined_width"]),int(q["grade"]),float(q["refined_partner"]))
                    r.update(kind=q["kind"],variation=key,stable=abs(r["delta"])<=.005)
                    emit(r)
        else:
            data=read("wide_ranking.csv")
            for w in (60.,80.,100.):
                v={r["shape"]:float(r["sem"]) for r in data if float(r["width"])==w}
                ranking=lambda x:">".join(sorted(x,key=x.get,reverse=True))
                base=ranking(v)
                for key,g in (("base",4),("base",8),("p6",6)):
                    r=run(pbs[key],"elliptic",w,g,v["elliptic"])
                    rank=ranking(dict(v,elliptic=r["partner"]))
                    r.update(variation=f"{key}_grade{g}",stable=abs(r["delta"])<=.005,rank=rank,reference_rank=base,rank_unchanged=rank==base)
                    emit(r)
    summary=dict(cases=len(rows),max_abs_delta=max(abs(r["delta"]) for r in rows),stable_count=sum(r["stable"] for r in rows),
                 by_shape={s:max(abs(r["delta"]) for r in rows if r["shape"]==s) for s in sorted(set(r["shape"] for r in rows))})
    if a.stage=="wide":summary["rank_unchanged_count"]=sum(r["rank_unchanged"] for r in rows)
    with (OUT/(a.stage+"_sensitivity_summary.json")).open("x") as f:json.dump(summary,f,indent=2)
    print(json.dumps(summary),flush=True)
if __name__=="__main__":main()
