"""SEM depth ladder and upper pair gate, preregistered; never replaces data."""
from shapes import *
import csv,json,time,argparse
OUT=HERE/"out"/"sensitivity_followup"
OUT.mkdir(exist_ok=True)
def evaluate(pb,name,w,grade,inc,partner):
    start=time.perf_counter()
    o=solve(pb,name,w,grade);labels=o["modes"]
    if len(set(labels))!=len(labels) or inc not in labels or partner not in labels:
        raise RuntimeError("Ambiguous or absent tracked mode: "+str(labels))
    i=labels.index(inc);j=labels.index(partner)
    t={lab:float(o["T"][i,k]) for k,lab in enumerate(labels)}
    r={lab:float(o["R"][i,k]) for k,lab in enumerate(labels)}
    return dict(shape=name,width=w,omega=pb.Om,incident=inc,partner_label=partner,grade=grade,
                Ls=pb.cfg["Ls"],Lp=pb.cfg["Lp"],nS=pb.cfg["nS"],nP=pb.cfg["nP"],
                modes=";".join(labels),k=json.dumps([[float(k.real),float(k.imag)] for k in o["k"]]),
                partner=t[partner],T=json.dumps(t),R=json.dumps(r),
                b3_power=t["b3"]+r["b3"] if "b3" in labels else None,
                outside_selected=float(o["rad"][i]),reciprocity=float(o["recip"]),seconds=time.perf_counter()-start)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["depth","upper"]);a=ap.parse_args()
    rows=[]
    with (OUT/(a.stage+"_pilot.csv")).open("x",newline="") as f:
        writer=None
        def emit(r):
            nonlocal writer
            if writer is None:writer=csv.DictWriter(f,fieldnames=r);writer.writeheader()
            writer.writerow(r);f.flush();rows.append(r);print(json.dumps(r),flush=True)
        if a.stage=="depth":
            ref={}
            for Ls in (3,6,12):
                cfg=dict(core.SCAN,Ls=float(Ls),Lp=2*Ls/3,nS=4*Ls//3,nP=Ls)
                pb=problem(cfg,omega=4.956508)
                for name in SHAPES:
                    r=evaluate(pb,name,9.915,4 if name=="elliptic" else 0,"b1","b2")
                    if Ls==3:ref[name]=r["partner"]
                    r["delta_partner_from_3h"]=r["partner"]-ref[name]
                    emit(r)
            summary={}
            for name in SHAPES:
                base,d6,d12=[r for r in rows if r["shape"]==name]
                v6,v12=d6["b3_power"],d12["b3_power"]
                summary[name]=dict(max_abs_partner_change=max(abs(r["delta_partner_from_3h"]) for r in (d6,d12)),
                   partner_stable=all(abs(r["delta_partner_from_3h"])<=.005 for r in (d6,d12)),
                   b3_material=(v6 is not None and v12 is not None and min(v6,v12)>.0001),
                   b3_change_6_to_12=None if v6 is None or v12 is None else v12-v6,
                   outside_change_6_to_12=d12["outside_selected"]-d6["outside_selected"])
        else:
            opt=json.loads((HERE.parents[2]/"paper/data/optima.json").read_text())["x34_CLEVITE_long"]
            _,kt,c=core.FREQ["x34"];omega=opt["r"]*2*np.pi*kt*c
            pb=problem(case="x34",omega=omega);w=opt["s"]
            ref=opt["partner"]
            for name in SHAPES:
                r=evaluate(pb,name,w,6 if name=="elliptic" else 0,"b3","b4")
                r["delta_vs_historical_parabola"]=r["partner"]-ref
                emit(r)
                if name=="parabolic" and abs(r["partner"]-ref)>.005:
                    print("Parabolic gate failed, other shapes not run",flush=True);break
            summary=dict(gate_passed=abs(rows[0]["partner"]-ref)<=.005,
                         historical_parabola=ref,cases=len(rows),ranking=">".join(r["shape"] for r in sorted(rows,key=lambda t:-t["partner"])))
    with (OUT/(a.stage+"_pilot_summary.json")).open("x") as h:json.dump(summary,h,indent=2)
    print(json.dumps(summary),flush=True)
if __name__=="__main__":main()
