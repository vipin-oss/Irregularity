"""Author-approved SEM width grid and explicit bracket refinement. New outputs only."""
from fairness import *
from scipy.signal import peak_widths
OUT=HERE/"out"/"fairness_scan";OUT.mkdir(exist_ok=True);cp.OUT=OUT
def grid(name,batch):
    if not 0<=batch<=8:raise ValueError(batch)
    j=cp.Journal(f"grid_{name}_{batch:02d}.csv",("width",))
    pb=pb_upper()
    for i in range(batch*10,min((batch+1)*10,81)):
        w=float(20+i)
        if j.get(width=w):continue
        j.add(upper(pb,name,w))
def complete_grid(name):
    rows=[]
    for b in range(9):
        path=OUT/f"grid_{name}_{b:02d}.csv"
        if not path.exists():raise RuntimeError("Missing grid batch: "+str(path))
        rows+=cp.read(path)
    rows.sort(key=lambda r:float(r["width"]))
    if [float(r["width"]) for r in rows]!=[float(20+i) for i in range(81)]:
        raise RuntimeError("Incomplete or duplicated grid")
    return rows
def refine(name):
    rows=complete_grid(name)
    v=np.array([float(r["partner"]) for r in rows])
    peaks=[i for i in range(81) if (i==0 or v[i]>=v[i-1]) and (i==80 or v[i]>=v[i+1])]
    peaks=sorted(peaks,key=lambda i:(-v[i],i))[:3]
    by_width={float(r["width"]):r for r in rows}
    j=cp.Journal(f"refinement_{name}.csv",("width",))
    for r in j.rows:
        w=float(r["width"])
        if w in by_width:raise RuntimeError("Duplicate refinement width")
        by_width[w]=r
    pb=pb_upper();brackets=[]
    for order,i in enumerate(peaks):
        left=max(20,20+i-1);right=min(100,20+i+1)
        width=None if i in (0,80) else float(peak_widths(v,[i],rel_height=.5)[0][0])
        narrow=width is None or width<3.
        def sample(tenths,stage):
            w=tenths/10
            if w in by_width:return
            q=upper(pb,name,w);q.update(bracket=order,stage=stage)
            by_width[w]=j.add(q)
        if narrow:
            for n in range(left*10,right*10+1,5):sample(n,"local_half_step")
        for n in range(left*10,right*10+1):sample(n,"local_tenth_step")
        bracket_rows=[r for w,r in by_width.items() if left<=w<=right]
        b=max(bracket_rows,key=lambda r:float(r["partner"]))
        brackets.append(dict(rank=order+1,coarse_width=float(20+i),coarse_power=float(v[i]),
            bounds=[left,right],half_prominence_width=width,narrow_or_endpoint=bool(narrow),
            bracket_best_width=float(b["width"]),bracket_best_power=float(b["partner"])))
    best=max(by_width.values(),key=lambda r:float(r["partner"]))
    coarse=max(rows,key=lambda r:float(r["partner"]))
    w,p=float(best["width"]),float(best["partner"])
    prior=json.loads((HERE/"out"/"fairness"/"matched_summary.json").read_text())
    phase,area=(prior[k]["power"][name] for k in ("phase","area"))
    common=next(float(r["partner"]) for r in cp.read(HERE/"out"/"completion"/"upper.csv") if r["shape"]==name)
    cp.finish(f"best_{name}.json",dict(shape=name,coarse_cases=len(rows),refinement_cases=len(j.rows),brackets=brackets,
        coarse_best_width=float(coarse["width"]),coarse_best_power=float(coarse["partner"]),
        best_width=w,best_power=p,location="edge" if w in (20.,100.) else "interior sampled candidate",
        equal_phase_power=phase,equal_area_power=area,common_width_power=common,
        exceeds_equal_phase=p>phase,exceeds_equal_area=p>area,exceeds_common=p>common,
        delta_phase=p-phase,delta_area=p-area))
def depth_best():
    # Require all three searches complete before running either best-width depth test.
    best={s:json.loads((OUT/f"best_{s}.json").read_text()) for s in SHAPES}
    j=cp.Journal("best_depth.csv",("shape","Ls"))
    pbs={3.:pb_upper(),4.5:pb_upper(True)}
    for name in SHAPES[1:]:
        for Ls,pb in pbs.items():
            if j.get(shape=name,Ls=Ls):continue
            j.add(upper(pb,name,best[name]["best_width"]))
    summary={}
    for name in SHAPES[1:]:
        a,b=[j.get(shape=name,Ls=z) for z in (3.,4.5)]
        p,q=float(a["partner"]),float(b["partner"]);r,s=float(a["reciprocity"]),float(b["reciprocity"])
        summary[name]=dict(width=float(a["width"]),partner_3h=p,partner_4_5h=q,absolute_power_change=abs(q-p),
             partner_stable=abs(q-p)<TOL,reciprocity_3h=r,reciprocity_4_5h=s,reciprocity_decreased=s<r,
             partner_reciprocity_3h=float(a["partner_reciprocity"]),partner_reciprocity_4_5h=float(b["partner_reciprocity"]))
    cp.finish("best_depth_summary.json",summary)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["grid","refine","depth-best"])
    ap.add_argument("--shape",choices=SHAPES);ap.add_argument("--batch",type=int)
    a=ap.parse_args()
    if a.stage=="grid":grid(a.shape,a.batch)
    elif a.stage=="refine":refine(a.shape)
    else:depth_best()
