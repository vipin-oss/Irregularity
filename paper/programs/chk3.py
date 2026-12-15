"""Check 4: trapped-mode count 4 -> 3 at the x12 frequency in the corrected Tang-Cao 120/20 C ratio scenario:
continue the flat-guide modes from the reference material to the scenario material and follow each branch (MAC)."""
import json
from pcommon import *
C = TAB.loc[120]; B = TAB.loc[20]
ratio = {k: C[k] / B[k] for k in ("c11", "c12", "c13", "c33", "c44", "e15", "e31", "e33", "eps11", "eps33")}
m = dict(LAY); 
for k, v in ratio.items(): m[k] = LAY[k] * v
m["c66"] = LAY["c66"] * (m["c11"] - m["c12"]) / (LAY["c11"] - LAY["c12"])
q0, q1 = QREF[0], qm(m)
prev = None; rows = []
base = Problem("x12", SCAN)
for lam in np.linspace(0, 1, 41):
    with layer(((1 - lam) * q0[0] + lam * q1[0], (1 - lam) * q0[1] + lam * q1[1])):
        pb = Problem(cfg=SCAN, Om=base.Om, kt_ref=base.kt_ref, b_inc=1)
    V = pb.md.W[:, pb.fp]; V = V / np.linalg.norm(V, axis=0); n = len(pb.fp); k = pb.md.k[pb.fp].real
    mac = {}
    if prev is not None:
        P, npv = prev
        M = np.abs(P.conj().T @ V)
        for b in (1, 2):
            a_ = npv - 1 - b; j = int(np.argmax(M[a_])); mac[b] = (float(M[a_, j]), n - 1 - j)
    prev = (V, n)
    rows.append(dict(lam=float(lam), n=n, kh={f"b{n-1-q}": float(k[q]) for q in range(n)}, mac={f"b{b}": v for b, v in mac.items()}))
ok = all(v[1] == int(b[1]) and v[0] > 0.95 for r in rows[1:] for b, v in r["mac"].items())
drop = next(r for r in rows if r["n"] == 3)
last4 = [r for r in rows if r["n"] == 4][-1]
res = dict(n_ref=rows[0]["n"], n_scen=rows[-1]["n"], identity_kept=bool(ok), min_mac=min(v[0] for r in rows[1:] for v in r["mac"].values()),
           lam_drop=drop["lam"], kh_last4=last4["kh"], kh_first3=drop["kh"], kh_ref=rows[0]["kh"], kh_scen=rows[-1]["kh"])
print(json.dumps(res, indent=1)); json.dump(res, open(os.path.join(DATA, "mode_identity_TC120.json"), "w"), indent=1)
