"""Additional short/wide sensitivity, independent of the centre-width pilot."""
from study import *
rows=[]
for name in SHAPES:
    for sl in (4.,24.):
        for cfg,lev in [(dict(core.SCAN,p=6),4 if name=="elliptic" else 0),
                        (dict(core.SCAN,epu=3.),4 if name=="elliptic" else 0)]:
            rows.append(evaluate(problem(cfg,omega=OMEGA),name,sl,lev))
            save("sensitivity_extra.csv",rows)
        if name=="elliptic":
            pb=problem(omega=OMEGA)
            for lev in (0,6,8):
                rows.append(evaluate(pb,name,sl,lev))
                save("sensitivity_extra.csv",rows)
