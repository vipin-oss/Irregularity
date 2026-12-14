"""numerical verification of the Tang-Cao 20 C optimum: finer meshes and the independent solver (its material
tables replaced in memory).  -> out/verify2.txt"""
from common6 import *
sys.path.insert(0, os.path.join(CDIR, "..", "wp4"))
import indep
ref = Problem("x12", SCAN); Om0, kt0 = ref.Om, ref.kt_ref
d = pd.read_csv(os.path.join(CDIR, "out", "ds2_x12.csv")); b = d[(d.set == "TC20") & (d.level == "C")].iloc[0]
r, sl = float(b.r), float(b.s_over_lambda0); q = qm(tang_cao(20))
lines = []
def P(t):
    print(t, flush=True); lines.append(t); open(os.path.join(CDIR, "out", "verify2.txt"), "w").write("\n".join(lines)+"\n")
P(f"Tang-Cao 20 C, x12 pair optimum: r {r:.4f}, s/lambda0 {sl:.3f}")
for name, cfg in (("scan p5", SCAN), ("fine p6", FINE), ("p7 Ls4.5 Lp3", dict(FINE, p=7, nS=9, Ls=4.5, Lp=3.0, nP=6))):
    with layer(q):
        pb = Problem(cfg=cfg, Om=r*Om0, kt_ref=kt0, b_inc=1); o = solve(pb, 0.3, sl); n = len(pb.fp); i, j = n-2, n-3
    P(f"  {name:14s}: partner {o['T'][i,j]:.6f}, same {o['T'][i,i]:.6f}, radiated {o['rad'][i]:.6f}, recip {o['recip']:.1e}")
# independent solver: same layer constants, entered through its own rotation / weak form
m = tang_cao(20)
lay = dict(C=indep.voigt_c(m["c11"], m["c12"], m["c13"], m["c33"], m["c44"], m["c66"]), e=indep.piezo(m["e31"], m["e33"], m["e15"]),
           h=indep.piezo(0, 0, 0), eps=np.diag([m["eps11"], m["eps11"], m["eps33"]]), mu=np.diag([m["mu11"], m["mu11"], m["mu33"]]), rho=m["rho"])
indep.MEDIA = [indep.rotate(lay, indep.GAMMA), indep.MEDIA[1]]
indep.KS = [indep.stiffness(x) for x in indep.MEDIA]; indep.RHOS = [x["rho"]/indep.C0*(indep.CL**2) for x in indep.MEDIA]
assert np.isclose(indep.CL, CL, rtol=1e-9)
M = indep.Model(hx=0.12, nl=6, ns=10, npml=6); kt = o["k"].real/(2*np.pi)
res = indep.solve(M, r*Om0, 0.3, sl/kt0, kt, pt=indep.Ports(M, r*Om0))
P(f"  independent   : partner {res['T'][i,j]:.6f}, same {res['T'][i,i]:.6f}")
