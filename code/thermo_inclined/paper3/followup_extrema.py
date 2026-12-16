"""Local refinement of all parent sampled extrema; never overwrite parent data."""
from shapes import *
import csv,json,time
from scipy.optimize import minimize_scalar
BASE=HERE/"out"
OUT=BASE/"independent_followup"
OUT.mkdir(exist_ok=True)
rows=list(csv.DictReader((BASE/"extrema.csv").open()))
# The task specifies the stored optimum to six/four decimal places.
pb0=problem(omega=4.956295)
i,j=positions(pb0)
v=solve(pb0,"parabolic",9.9145)
base=json.loads((BASE/"baseline.json").read_text())
pilot=list(csv.DictReader((BASE/"pilot.csv").open()))
old=next(float(r["partner"]) for r in pilot if r["shape"]=="parabolic" and float(r["width"])==9.915 and r["p"]=="5" and r["epu"]=="2.0" and r["Ls"]=="3.0" and r["margin"]=="1.0")
rec=dict(omega=pb0.Om,width=9.9145,partner=float(v["T"][i,j]),
         rounded_parent=old,delta_from_rounded=float(v["T"][i,j])-old,
         full_precision_parent=base["general"],delta_from_full_precision=float(v["T"][i,j])-base["general"],
         modes=v["modes"],k=v["k"].real.tolist())
print(json.dumps(rec),flush=True)
(OUT/"optimum_check.json").write_text(json.dumps(rec,indent=2))
pb=problem(omega=4.956508);i,j=positions(pb)
results=[]
for r in rows:
    name=r["shape"];w=float(r["width"]);old=float(r["partner"])
    sign=-1 if r["kind"]=="max" else 1
    grade=int(r["grade"])
    # One neighbouring grid interval on each side; include old sample as a candidate.
    def f(x):
        return sign*float(solve(pb,name,x,grade)["T"][i,j])
    start=time.perf_counter()
    z=minimize_scalar(f,bounds=(w-2,w+2),method="bounded",options={"xatol":0.002,"maxiter":18})
    val=sign*z.fun
    if sign*old<z.fun: x=w;val=old
    else:x=float(z.x)
    result=dict(shape=name,kind=r["kind"],sample_width=w,sample_partner=old,
                refined_width=x,refined_partner=val,delta_width=x-w,delta_partner=val-old,
                grade=grade,converged=bool(z.success),evaluations=z.nfev,seconds=time.perf_counter()-start)
    results.append(result);print(json.dumps(result),flush=True)
    with (OUT/"refined_extrema.csv").open("w",newline="") as h:
        wr=csv.DictWriter(h,fieldnames=results[0]);wr.writeheader();wr.writerows(results)
