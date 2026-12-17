"""Additional preregistered historical SEM config hypotheses."""
from fairness import *
j=cp.Journal("paper1_reconstruction_mesh.csv",("nS",))
for n in (5,6):
    if j.get(nS=n):continue
    pb=problem(dict(core.SCAN,Ls=4.5,nS=n),case="x34",omega=OMEGA)
    q=upper(pb,"parabolic",REF)
    q.update(historical_partner=.9710715995160797,historical_pair_reciprocity=1.237848631441274e-5,
             partner_abs_difference=abs(q["partner"]-.9710715995160797),
             pair_reciprocity_abs_difference=abs(q["partner_reciprocity"]-1.237848631441274e-5))
    j.add(q)
