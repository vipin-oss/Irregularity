"""Step 3a: two-path prediction for N = 2 from ONE-DIP data only, written before any two-dip sweep is computed.

Input: the one-dip forward transmission amplitudes D_jm (flux-normalised, incident m, outgoing j, phases referred to the
dip edges) and the flat-guide wavenumbers k_j.  Two-path model for the partner amplitude after two identical dips
separated by the flat edge-to-edge gap g (forward paths only, modes m and n only):
    A_nm(g) = (D P D)_nm = D_nm [ D_mm exp(i k_m g) + D_nn exp(i k_n g) ],  P = diag(exp(i k_m g), exp(i k_n g)).
Partner power |A_nm|^2 = |D_nm|^2 |D_mm|^2 + |D_nm|^2 |D_nn|^2 + 2 |D_nm|^2 |D_mm| |D_nn| cos(phi(g)),
    phi(g) = arg D_nn - arg D_mm + (k_n - k_m) g.
Maxima at phi = 2 pi q, minima at phi = pi + 2 pi q; period in g: 2 pi / |k_n - k_m|.
Extreme values |D_nm|^2 (|D_mm| +- |D_nn|)^2; deep cancellation needs |D_mm| = |D_nn| (depth ratio ((a-b)/(a+b))^2).
The same model for the incident mode: A_mm = D_mm^2 exp(i k_m g) + D_nm D_mn exp(i k_n g) (stay-stay and convert-back).
Run: python3 predict2.py  ->  out/array/prediction.json, out/array/prediction.txt"""
import os, sys, json, time, datetime, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import array2 as A
A.SL_HALF = 5.0
GMAX = {"low": 50.0, "low_half": 50.0, "up": 100.0}   # range in lambda0 for the listed extrema
res = {}; L = []
def P(s): L.append(s); print(s, flush=True)
P(f"Two-path prediction from one-dip data, written {datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')} "
  "before the two-dip sweep (sweep2.py) was run.  Gaps g in units of lambda0 (= h / kt_ref) and of h.")
for name in ("low", "low_half", "up"):
    pb, sl, inc, par = A.case(name); s = sl / pb.kt_ref; lam0 = 1 / pb.kt_ref
    Sd = A.dip_S(pb, A.dip_Z(pb, s)); t, r = A.flux(pb, Sd)
    k = pb.md.k[pb.fp].real
    m, n = inc, par; Dmm, Dnn, Dnm, Dmn = t[m, m], t[n, n], t[m, n], t[n, m]     # t[a, b]: incident a, outgoing b
    dk = k[n] - k[m]; per = 2 * np.pi / abs(dk)
    a, b = abs(Dmm), abs(Dnn)
    phi0 = np.angle(Dnn) - np.angle(Dmm)
    def ext(target):                       # g >= 0 with phi0 + dk g = target (mod 2 pi)
        g0 = ((target - phi0) / dk) % per; return [g0 + q * per for q in range(int(GMAX[name] * lam0 / per) + 2) if g0 + q * per <= GMAX[name] * lam0]
    gmax, gmin = ext(0.0), ext(np.pi)
    lab = [pb.lab[i] for i in pb.fp]
    d = dict(case=name, Omega=pb.Om, s_over_lambda0=sl, s=s, lambda0=lam0, modes=lab, inc=lab[m], partner=lab[n],
             k=k.tolist(), D_mm=[Dmm.real, Dmm.imag], D_nn=[Dnn.real, Dnn.imag], D_nm=[Dnm.real, Dnm.imag], D_mn=[Dmn.real, Dmn.imag],
             one_dip_T=(abs(t[m])**2).tolist(), one_dip_R=float((abs(r[m])**2).sum()), one_dip_rad=float(1 - (abs(t[m])**2).sum() - (abs(r[m])**2).sum()),
             period_h=per, period_lambda0=per / lam0,
             g_max_h=gmax, g_min_h=gmin, g_max_lambda0=[g / lam0 for g in gmax], g_min_lambda0=[g / lam0 for g in gmin],
             P_max=abs(Dnm)**2 * (a + b)**2, P_min=abs(Dnm)**2 * (a - b)**2, depth_ratio=((a - b) / (a + b))**2,
             incident_P_at_partner_min=abs(Dmm**2 + Dnm * Dmn * np.exp(1j * (k[n] - k[m]) * gmin[0]))**2 if gmin else None)
    res[name] = d
    P(f"\n{name}: Omega {pb.Om:.6f}, s/lambda0 {sl}, modes {lab}, incident {lab[m]}, partner {lab[n]}, k_m {k[m]:.6f}, k_n {k[n]:.6f}")
    P(f"  one dip: T_mm {a**2:.6f}, T_mn {abs(Dnm)**2:.6f}, T_nn (partner self) {b**2:.6f}, other {np.round(abs(t[m])**2, 6).tolist()}, R {d['one_dip_R']:.2e}, rad {d['one_dip_rad']:.6f}")
    P(f"  |D_mm| {a:.5f}, |D_nn| {b:.5f}, arg D_nn - arg D_mm = {phi0:+.5f} rad; k_n - k_m = {dk:+.6f} /h")
    P(f"  period 2 pi/|k_n - k_m| = {per:.4f} h = {per / lam0:.4f} lambda0")
    P(f"  predicted partner power: max {d['P_max']:.6f}, min {d['P_min']:.6f} (depth ratio {d['depth_ratio']:.4f}; deep cancellation needs |D_mm| = |D_nn|)")
    P("  maxima at g/lambda0 = " + ", ".join(f"{x:.4f}" for x in d["g_max_lambda0"]))
    P("  minima at g/lambda0 = " + ", ".join(f"{x:.4f}" for x in d["g_min_lambda0"]))
    if gmin: P(f"  two-path incident-mode power at the first partner minimum: {d['incident_P_at_partner_min']:.6f}")
json.dump(res, open(os.path.join(A.OUT, "prediction.json"), "w"), indent=1)
open(os.path.join(A.OUT, "prediction.txt"), "w").write("\n".join(L) + "\n")
