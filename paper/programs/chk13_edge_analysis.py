"""Peak positions of the exact coupled-mode amplitude versus the leading edge term (complex, one phase convention)."""
import numpy as np, json, os, sys
from pcommon import DATA
from scipy.signal import argrelextrema
out = {}
for tag in ("x12_r1.0", "x34_r1.0", "x34_r0.9206"):
    d = np.loadtxt(os.path.join(DATA, f"edge_decomp_{tag}.csv"), delimiter=",", skiprows=1)
    s = d[:, 0]; bex = d[:, 1] + 1j*d[:, 2]; born = d[:, 3] + 1j*d[:, 4]; E = d[:, 5] + 1j*d[:, 6]; R = d[:, 7] + 1j*d[:, 8]; dphi = d[:, 9]
    def peaks(v): return [int(i) for i in argrelextrema(np.abs(v)**2, np.greater)[0]]
    rows = []
    for name, v in (("exact", bex), ("born", born), ("edge", E)):
        pk = peaks(v); out.setdefault(tag, {})[name] = [dict(s=float(s[i]), T=float(abs(v[i])**2), dphi_over_pi=float(dphi[i]/np.pi)) for i in pk]
    # relative size and phase of the interior remainder at the exact peaks
    pk = peaks(bex)
    out[tag]["remainder_at_exact_peaks"] = [dict(s=float(s[i]), R_over_E=float(abs(R[i])/abs(E[i])), arg_R_over_E_deg=float(np.degrees(np.angle(R[i]/E[i]))),
                                                   born_vs_exact_amp=float(abs(born[i]-bex[i])/abs(bex[i]))) for i in pk]
    out[tag]["relative_error_born_vs_exact_s_gt_60"] = float(np.mean(np.abs(born-bex)[s > 60]/np.abs(bex)[s > 60]))
    print(tag); 
    for k in ("exact", "edge"):
        print(" ", k, [(round(p["s"]), round(p["dphi_over_pi"], 2), round(p["T"], 3)) for p in out[tag][k]][:10])
    print("  R/E at exact peaks", [(round(p["s"]), round(p["R_over_E"], 2), round(p["arg_R_over_E_deg"])) for p in out[tag]["remainder_at_exact_peaks"]][:10])
json.dump(out, open(os.path.join(DATA, "edge_analysis.json"), "w"), indent=1)
