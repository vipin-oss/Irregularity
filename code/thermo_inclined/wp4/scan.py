"""WP4-B adaptive dip-width scans.   python3 scan.py CASE H0 [CASE H0 ...]  -> out/scan/CASE_H0.csv
Initial grid: step 1 in s/lambda up to 30, step 2.5 up to 100.  An interval is bisected (down to 0.125) while the
midpoint differs from linear interpolation by more than TOL in any power fraction or radiated fraction, or the phase
of a same-mode amplitude by more than 0.1 rad.  Every midpoint computed is kept.  Every trapped mode is incident."""
import sys, os, csv, time
import numpy as np
from core import *

TOL, DMIN = 0.006, 0.25
GRID = np.r_[np.arange(2, 30.01, 1.0), np.arange(32.5, 100.01, 2.5)]
os.makedirs(os.path.join(OUT, "scan"), exist_ok=True)

def rows_of(o, case, H0, sl):
    m = o["modes"]
    for a, inc in enumerate(m):
        for b, out in enumerate(m):
            for kind, amp in (("T", o["t"]), ("R", o["r"])):
                v = amp[a, b]
                yield [case, H0, f"{sl:.6f}", inc, kind, out, f"{abs(v)**2:.8e}", f"{v.real:.10e}", f"{v.imag:.10e}"]
        yield [case, H0, f"{sl:.6f}", inc, "rad", "-", f"{o['rad'][a]:.8e}", "", ""]

def differs(a, mid, b):
    lin = 0.5 * (a["T"] + b["T"]); e = max(np.abs(mid["T"] - lin).max(), np.abs(mid["rad"] - 0.5 * (a["rad"] + b["rad"])).max())
    if e > TOL: return True
    # relative transmitted phases (to the lowest mode of the set), wrapped
    for i in range(len(mid["modes"])):
        if min(a["T"][i, i], mid["T"][i, i], b["T"][i, i]) < 0.02: continue
        z = lambda o: o["t"][i, i] * np.exp(-1j * np.angle(o["t"][0, 0]))
        d1 = np.angle(z(mid) / z(a)); d2 = np.angle(z(b) / z(mid))
        if abs(np.angle(np.exp(1j * (d1 - d2)))) > 0.35: return True
    return False

def run(case, H0, cfg=SCAN, lo=None, hi=None):
    pb = Problem(case, cfg); res = {}
    path = os.path.join(OUT, "scan", f"{case}_H{H0}.csv")
    fh = open(path, "w"); w = csv.writer(fh)
    fh.write("# " + header("PZT4_CLEVITE", "gamma 45 deg, heat off") + f"; case {case}, H0 {H0}, mesh {pb.cfg}\n")
    fh.write("# trapped modes: " + "; ".join(f"{pb.lab[i]} k_tilde {pb.md.k[i].real/(2*np.pi):.7f}" for i in pb.fp) + f"; incident of interest b{pb.b_inc}\n")
    w.writerow("case H0 s_over_lambda incident kind outgoing power re im".split())
    def ev(sl):
        if sl not in res:
            o = solve(pb, H0, sl); res[sl] = o
            w.writerows(rows_of(o, case, H0, sl)); fh.flush()
        return res[sl]
    grid = GRID
    stack = [(float(a), float(b)) for a, b in zip(grid[:-1], grid[1:])]
    for g in grid: ev(float(g))
    while stack:
        a, b = stack.pop()
        if b - a <= DMIN + 1e-9: continue
        m = 0.5 * (a + b); om = ev(m)
        if differs(res[a], om, res[b]): stack += [(a, m), (m, b)]
    fh.close()
    return len(res), max(o["recip"] for o in res.values())

if __name__ == "__main__":
    for case, H0 in zip(sys.argv[1::2], sys.argv[2::2]):
        lock = os.path.join(OUT, "scan", f".lock_{case}_{H0}")
        try: os.close(os.open(lock, os.O_CREAT | os.O_EXCL))      # lets several workers share one job list
        except FileExistsError: continue
        t = time.time(); n, rec = run(case, float(H0))
        print(f"{case} H0 {H0}: {n} widths, max reciprocity defect {rec:.1e}, {time.time()-t:.0f} s", flush=True)
