"""sensitivity of the field result to the distance of the modal ports from the dip edges.  -> out/margin_check.txt"""
from waves import *
lines = []
for case, sl in (("x12", 6.66), ("x34", 6.76)):
    ref = Problem(case, SCAN); S = Static(0.3, sl/ref.kt_ref, margin=30.0, hx=0.8)
    for m in (3.0, 7.0, 12.0, 18.0, 25.0):
        kw = dict(cfg=dict(SCAN, margin=m), Om=ref.Om, kt_ref=ref.kt_ref, b_inc=ref.b_inc)
        off = Problem(**kw); lab = [off.lab[q] for q in off.fp]; i, j = lab.index(INC[case]), lab.index(PARTNER[case])
        o = solve(off, 0.3, sl); e = solve(FieldProblem(S.s0, S.stress, **kw), 0.3, sl)
        with modified(dQ_prestress(S.s0), 0): u = solve(Problem(**kw), 0.3, sl)
        lines.append(f"{case} s/l {sl} margin {m:.0f}: field - off {e['T'][i,j]-o['T'][i,j]:+.6f}; field - uniform coupled {e['T'][i,j]-u['T'][i,j]:+.6f}"); print(lines[-1], flush=True)
open(os.path.join(ADIR, "out", "margin_check.txt"), "w").write("\n".join(lines)+"\n")
