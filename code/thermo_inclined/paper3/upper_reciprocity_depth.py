"""Additional preregistered SEM depth diagnostic at upper parabolic point."""
from completion import *
opt=json.loads((HERE.parents[2]/"paper/data/optima.json").read_text())["x34_CLEVITE_long"]
_,kt,c=core.FREQ["x34"];omega=opt["r"]*2*np.pi*kt*c
old=next(r for r in read(OUT/"upper.csv") if r["shape"]=="parabolic")
j=Journal("upper_reciprocity_depth.csv",("shape","Ls"))
r=j.get(shape="parabolic",Ls=4.5)
if not r:
    pb=problem(dict(core.SCAN,Ls=4.5,Lp=3.,nS=6,nP=5),case="x34",omega=omega)
    q=evaluate(pb,"parabolic",opt["s"],0,"b3","b4")
    q.update(reference_partner=float(old["partner"]),reference_reciprocity=float(old["reciprocity"]),
             abs_partner_change=abs(q["partner"]-float(old["partner"])),
             partner_stable=abs(q["partner"]-float(old["partner"]))<.005,
             reciprocity_below_threshold=q["reciprocity"]<5e-5)
    j.add(q)
