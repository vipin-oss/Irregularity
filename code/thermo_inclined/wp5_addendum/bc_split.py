"""flat-layer thermal stress sigma11 under different static electric / magnetic conditions.  -> out/bc_split.txt"""
from static import *
def flat(setn, elec_open, mag_open, dT=100.0):
    tL, tS = media(setn, thermal=True)
    def solve_state(t, free, fixed):
        def res(x):
            e = np.array([[x[0],x[5],x[4]],[x[5],x[1],x[3]],[x[4],x[3],x[2]]])
            sig = np.einsum("ijkl,kl->ij", t["C"], e) + t["e"][1]*x[6] + t["h"][1]*x[7] - t["beta"]*dT
            D = np.einsum("kij,ij->k", t["e"], e) - t["eps"][:,1]*x[6] + t["p"]*dT
            B = np.einsum("kij,ij->k", t["h"], e) - t["mu"][:,1]*x[7] + t["m"]*dT
            r = np.r_[sig[0,0],sig[1,1],sig[2,2],sig[1,2],sig[0,2],sig[0,1], D[1]*1e10 if elec_open else x[6]*1e4, B[1]*1e8 if mag_open else x[7]*1e6]
            return r, sig
        sc = np.r_[np.full(6,1e-3),1e5,1e2]
        def f(y):
            x = fixed.copy(); x[free] = y*sc[free]; return res(x)[0][free]
        r0 = f(np.zeros(len(free))); J = np.column_stack([f(u)-r0 for u in np.eye(len(free))])
        x = fixed.copy(); x[free] = np.linalg.solve(J,-r0)*sc[free]; return x, res(x)[1]
    xS,_ = solve_state(tS, list(range(8)), np.zeros(8))
    fx = np.zeros(8); fx[[0,2,4]] = xS[[0,2,4]]
    return solve_state(tL, [1,3,5,6,7], fx)[1][0,0]
lines = []
for setn in "AB":
    for eo, mo in ((False,False),(True,False),(False,True),(True,True)):
        lines.append(f"set {setn}: electric {'open D2=0' if eo else 'short E=0 '} | magnetic {'open B2=0' if mo else 'short H=0 '} | sigma11 = {flat(setn,eo,mo)/1e6:+.2f} MPa (dT +100 K)")
        print(lines[-1])
open(os.path.join(ADIR,"out","bc_split.txt"),"w").write("\n".join(lines)+"\n")
