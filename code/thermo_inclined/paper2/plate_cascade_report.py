"""Tables for step 1 from out/plate_cascade.pkl -> out/plate_cascade.txt, out/plate_cascade.csv"""
import os, pickle, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "out")
rows = pickle.load(open(os.path.join(OUT, "plate_cascade.pkl"), "rb"))
L = []; P = L.append
P("Step 1: cascade consistency, free plate, scalar SH (paper2/plate_cascade.py).  Taper angle 45 deg (ell = depth),")
P("p = 8, hx = 0.4, ny = 3, corner refinement (3, 0.3).  Lengths in units of the plate thickness h; lambda0 = 2 pi / Omega")
P("(SH0 wavelength in the thick plate).  Outer ports at x1 = a - 1.5 and b + 1.5; junction planes at the two kinks.")
P("Errors are absolute, on flux-normalised complex amplitudes of all propagating thick-plate modes (max over incident")
P("mode m and outgoing mode n); dP = max absolute difference of the power fractions |t|^2, |r|^2.")
P("")
for d in (0.25, 0.75):
    for f in (270, 367, 450):
        rs = [r for r in rows if r["depth"] == d and r["f_kHz"] == f]
        r0 = [r for r in rs if "_thr" in r][0]
        P(f"depth {d:.2f} h, f {f} kHz (Omega {r0['Omega']:.4f}): thick modes {r0['n_thick']}, thin modes {r0['n_thin']}, "
          f"decay of first evanescent thin modes kappa h = " + ", ".join(f"{x:.3f}" for x in r0["_kappa"]))
        P("   g/h    g/lam0 | full-direct |dt| |dr|   dP     | trapped-direct |dt| |dr|  dP   | trapped-full | balance dir/full/trap")
        for g in sorted(set(r["g"] for r in rs)):
            q = [r for r in rs if r["g"] == g]
            mx = lambda key: max(r[key] for r in q)
            P(f"  {g:6.3f} {q[0]['g_over_lam0']:7.3f} | {mx('full_dt'):8.1e} {mx('full_dr'):8.1e} {mx('full_dP'):8.1e} | "
              f"{mx('trapped_dt'):8.1e} {mx('trapped_dr'):8.1e} {mx('trapped_dP'):8.1e} | {max(mx('trapped_vs_full_dt'), mx('trapped_vs_full_dr')):8.1e} | "
              f"{max(abs(r['direct_balance']) for r in q):.0e} {max(abs(r['full_balance']) for r in q):.0e} {max(abs(r['trapped_balance']) for r in q):+.1e}")
        thr = r0["_thr"]
        P("  smallest g beyond which trapped-mode cascade stays within tol of the full-trace cascade (fine grid step 0.005 h, g <= 4 h):")
        P("   " + "; ".join(f"tol {t:.0e}: g = {g:.3f} h ({g * r0['Omega'] / (2 * np.pi):.3f} lam0; kappa g = {g * r0['_kappa'][0]:.2f})" for t, g in thr.items()))
        # powers in all outgoing channels for incident SH1 (or SH0) at three gaps
        P("  power fractions, direct solve (|r_n|^2 ; |t_n|^2 per thick mode n, incident m):")
        for g in (0.0, 0.5, 2.0, 10.0):
            for r in [r for r in rs if r["g"] == g]:
                P(f"    g {g:5.2f} inc SH{r['inc']}: R " + " ".join(f"{x:.5f}" for x in abs(r['direct_r'])**2) +
                  " ; T " + " ".join(f"{x:.5f}" for x in abs(r['direct_t'])**2) + f" ; sum {np.sum(abs(r['direct_r'])**2) + np.sum(abs(r['direct_t'])**2):.12f}")
        P("")
open(os.path.join(OUT, "plate_cascade.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
import csv
keys = ["depth", "alpha", "f_kHz", "Omega", "ell", "g", "g_over_lam0", "inc", "n_thick", "n_thin", "kappa_thin", "ndof"]
with open(os.path.join(OUT, "plate_cascade.csv"), "w", newline="") as fh:
    fh.write("# step 1 cascade check; t_<tag>_<n> = flux-normalised complex transmission into thick mode n (re, im); see plate_cascade.py\n")
    w = csv.writer(fh)
    nmax = max(r["n_thick"] for r in rows)
    hdr = keys + [f"{tag}_{q}{n}_{c}" for tag in ("direct", "full", "trapped") for q in "tr" for n in range(nmax) for c in ("re", "im")]
    w.writerow(hdr)
    for r in rows:
        v = [r[k] for k in keys]
        for tag in ("direct", "full", "trapped"):
            for q in "tr":
                a = r[f"{tag}_{q}"]
                for n in range(nmax):
                    v += [f"{a[n].real:.12e}", f"{a[n].imag:.12e}"] if n < len(a) else ["", ""]
        w.writerow(v)
