import json, numpy as np, csv
R = json.load(open('digitised2.json'))
OUT = "/home/claude/irregularity/paper/verification/kubrusly2019/"
Q = {"fig12a": ("R11", "R10"), "fig12b": ("TT11", "TT10"), "fig13a": ("R11", "R10"), "fig13b": ("TT11", "TT10")}
TICK = {"fig12a": 0.1, "fig12b": 0.2, "fig13a": 0.2, "fig13b": 0.2}
PXV = {"fig12a": 1092.0, "fig12b": 520.0, "fig13a": 547.0, "fig13b": 817.5}   # pixels per unit value
HEAD = ["# Digitised from a published figure: Kubrusly, Freitas, von der Weid & Dixon, NDT&E Int. 101 (2019) 94-103,",
        "# doi:10.1016/j.ndteint.2018.10.007, accepted manuscript (WRAP eprint 110381), Fig. 12 (25% depth) and Fig. 13 (75% depth).",
        "# These are NOT the authors' tabulated data. Pixel trace of a 2x screen rendering of the PDF vector figure.",
        "# Plate h = 8 mm aluminium, SH1 incident at 367 kHz (centre of an 8-cycle burst), lambda = 10 mm, l = taper length."]
rows = []
for name in R:
    for k, qi in (("grey", 0), ("black", 1)):
        p = np.array(R[name]["curves"][k]); x, y = p[:, 0], p[:, 1]
        keep = np.ones(len(x), bool)
        t = TICK[name]
        keep &= ~((x < 0.06) & (abs(y / t - np.round(y / t)) * t < 0.004) & (y > 0.05))
        x, y = x[keep], y[keep]
        med = np.array([np.median(y[max(0, i-3):i+4]) for i in range(len(y))])
        ok = abs(y - med) < 0.02; x, y = x[ok], y[ok]
        for a, b in zip(x, y): rows.append((name[:5], name[5], Q[name][qi], "numerical", round(a, 4), round(b, 4)))
uc = {n: round(max(0.004, 2.0 / PXV[n] + 0.002), 3) for n in PXV}
with open(OUT + "fig12_fig13_curves_digitised.csv", "w", newline="") as f:
    for h in HEAD: f.write(h + "\n")
    f.write("# Uncertainty of a digitised curve point: l/lambda +-0.02; value +-" + ", ".join(f"{n}: {uc[n]}" for n in uc) + " (line width, calibration and rendering).\n")
    f.write("# Gaps: curve points hidden under experimental symbols were removed, not interpolated.\n")
    w = csv.writer(f); w.writerow(["figure", "panel", "quantity", "kind", "l_over_lambda", "value"]); w.writerows(rows)
with open(OUT + "fig12_fig13_symbols_digitised.csv", "w", newline="") as f:
    for h in HEAD: f.write(h + "\n")
    f.write("# Experimental symbols. l_over_lambda_nominal = d cot(alpha)/lambda for the machined angles of Sec. 4 (p. 16); l_over_lambda_digitised = symbol centre.\n")
    f.write("# Uncertainty of a symbol centre: value +-0.005, l/lambda +-0.02. error_bar_half: half-length of a visible error bar (blank = inside the symbol).\n")
    f.write("# fig13b TT10 at l/lambda=1.287 is hidden under the TT11 symbol and is not resolvable (flagged).\n")
    w = csv.writer(f); w.writerow(["figure", "panel", "quantity", "kind", "l_over_lambda_nominal", "l_over_lambda_digitised", "value", "error_bar_half", "flag"])
    for name in R:
        for kind, qi in (("open", 0), ("filled", 1)):
            for s in R[name]["symbols"][kind]:
                flag = "hidden" if s["score"] < 0.7 else ""
                w.writerow([name[:5], name[5], Q[name][qi], "experimental", s["x_nominal"], round(s["x_dig"], 3), round(s["y"], 3) if not flag else "",
                            round(s["bar_half"], 3) if s["bar_half"] else "", flag])
print(len(rows), uc)
