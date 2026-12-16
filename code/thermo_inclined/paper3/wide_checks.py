"""Selected wider cases: check whether the jump asymptotic becomes useful."""
from study import *
rows=[]
pb=problem(omega=OMEGA);loc,gap,i,j=phase_model(pb)
for name in ("parabolic","triangular"):
    for sl in (60.,80.,100.):
        row=evaluate(pb,name,sl)
        row.update(reduced(loc,gap,i,j,name,sl))
        rows.append(row);save("wide_checks.csv",rows)
