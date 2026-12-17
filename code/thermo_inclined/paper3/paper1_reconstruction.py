"""Reconstruct historical SEM one-factor substrate depth sensitivity, not FEM."""
from fairness import *
j=cp.Journal("paper1_reconstruction.csv",("shape","Ls"))
if not j.get(shape="parabolic",Ls=4.5):
    pb=problem(dict(core.SCAN,Ls=4.5),case="x34",omega=OMEGA)
    q=upper(pb,"parabolic",REF)
    historical_partner=.9710715995160797
    historical_reciprocity=1.237848631441274e-5
    q.update(historical_partner=historical_partner,historical_pair_reciprocity=historical_reciprocity,
             partner_abs_difference=abs(q["partner"]-historical_partner),
             pair_reciprocity_abs_difference=abs(q["partner_reciprocity"]-historical_reciprocity))
    j.add(q)
