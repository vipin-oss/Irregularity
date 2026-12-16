"""Reproduction of Kubrusly et al. (2019) Figs 12 and 13 (SH1 incident at a one-sided linear wall thinning,
25% and 75% depth) with the free-plate SH option (shplate.py).  Run: python3 kubrusly_benchmark.py [nproc]
Geometry (paper p. 6-7, Fig. 2): h = 8 mm aluminium, c_T = 3111 m/s; defect 150 mm long including both tapers;
taper length l = d cot(alpha); reading position (1) 69 mm before the taper start, (3) 73 mm after the trailing end.
Definitions (paper Eq. 5): R_1j = A_j^(1)- / A_1^(1)+,  TT_1j = A_j^(3)+ / A_1^(1)+, A = maximum peak-to-peak
amplitude of the time-gated received signal of mode j (SH0 = symmetric part, SH1 = antisymmetric part).
What is computed (all ratios of u_3 on the surface x2 = 0, where the SH0/SH1 separation of the paper is exact):
  mono      : single frequency 367 kHz; R from one thinning edge (the gate of the paper keeps only the front-edge
              echo); TT = first-pass coherent sum over the propagating modes of the thinned section (internal
              reverberations are gated out); no probe filter.
  mono_P    : as mono, with the probe spatial filter (3-cycle sine, 10 mm period, paper Eq. 4 and p. 17) applied
              on reception (it cancels for j = 1, not for j = 0).
  full      : single frequency, the whole 150 mm trapezoid, ungated (all echoes interfere) - shows why a single
              frequency without gating cannot be compared directly.
  burst     : 8-cycle Hann tone burst at 367 kHz synthesised from 61 frequencies (250-490 kHz), same paths as mono,
              peak-to-peak of each path signal; burst_P adds the probe filter on excitation and reception;
              burstPrect uses a plain (rectangular) 8-cycle burst.  The paper states no window
              (p. 7, l. 164: "8 cycle tone burst"), so both are reported."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, csv, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shplate as S
OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)
H, CT, LAM = 8.0, 3111.0, 10.0              # mm, m/s, mm
F0, NCYC = 367e3, 8
LTOT = 150.0 / H; D1 = 69.0 / H; D3 = 73.0 / H; ML = MR = 1.5
FREQ = np.arange(250e3, 490e3 + 1, 4e3)
def Om_of(f): return 2 * np.pi * f * H * 1e-3 / CT
def k_sh(Om, n, thick=1.0):
    v = Om**2 - (n * np.pi / thick)**2; return np.sqrt(v) if v > 0 else None
def probe(k_h):
    """P(k) = int_{-1.5 lam}^{1.5 lam} sin(2 pi x / lam) exp(-i k x) dx, k in 1/h, returned in mm."""
    k = k_h / H; kp = 2 * np.pi / LAM; a = 1.5 * LAM
    def I(q):  # int_{-a}^{a} exp(i q x) dx
        return 2 * a if abs(q) < 1e-12 else 2 * np.sin(q * a) / q
    return (I(kp - k) - I(-kp - k)) / (2j)
def burst_spectrum(f, window):
    t = np.linspace(0, NCYC / F0, 4001); b = np.sin(2 * np.pi * F0 * t)
    if window == "hann": b *= np.sin(np.pi * t / t[-1])**2
    return np.array([np.trapezoid(b * np.exp(2j * np.pi * fi * t), t) for fi in f])
def edge_paths(d, ell_h, Om):
    """surface-ratio responses of one edge: R_1j at the reading point (1) relative to the incident there, and the
    first-pass transmission to (3) through the thinned section, per thin mode m (to be summed)."""
    pl = S.Plate(d, ell_h, 0, p=8, hx=0.4, ny=3, corner=(3, 0.3), kind="edge")
    e = S.solve_edge(pl, Om)
    L = [r for r in e["res"] if r["side"] == "L" and r["inc"] == 1][0]
    Rmap = {r["inc"]: r for r in e["res"] if r["side"] == "R"}
    k1 = k_sh(Om, 1); out = {}
    for j in (0, 1):
        kj = k_sh(Om, j)
        out[f"R1{j}"] = L["Rs"][j] * np.exp(1j * (k1 + kj) * (D1 - ML))
        out[f"TT1{j}"] = {}
        Lf = LTOT - 2 * ell_h - 2 * MR
        for m, tm in L["Ts"].items():
            km = k_sh(Om, m, 1 - d)
            out[f"TT1{j}"][m] = np.exp(1j * k1 * (D1 - ML)) * tm * np.exp(1j * km * Lf) * Rmap[m]["Ts"][j] * np.exp(1j * kj * (D3 - ML))
    out["k"] = {0: k_sh(Om, 0), 1: k_sh(Om, 1)}
    return out
def job(args):
    d, ell_lam = args; ell_h = ell_lam * LAM / H; t0 = time.time()
    res = dict(depth=d, ell_lam=ell_lam)
    # single frequency 367 kHz
    Om = Om_of(F0); e = edge_paths(d, ell_h, Om); k = e["k"]
    for j in (0, 1):
        res[f"mono_R1{j}"] = abs(e[f"R1{j}"]); res[f"mono_TT1{j}"] = abs(sum(e[f"TT1{j}"].values()))
        fac = abs(probe(k[j]) / probe(k[1]))
        res[f"monoP_R1{j}"] = res[f"mono_R1{j}"] * fac; res[f"monoP_TT1{j}"] = res[f"mono_TT1{j}"] * fac
    pl = S.Plate(d, ell_h, LTOT, p=8, hx=0.4, ny=3, corner=(3, 0.3), mL=D1, mR=D3)
    o = S.solve(pl, Om, inc=("L",)); r1 = [r for r in o["res"] if r["inc"] == 1][0]
    for j in (0, 1): res[f"full_R1{j}"] = abs(r1["Rs"][j]); res[f"full_TT1{j}"] = abs(r1["Ts"][j])
    # tone burst
    H_ = {key: [] for key in ("R10", "R11", "TT10", "TT11")}; kk = {0: [], 1: []}
    for f in FREQ:
        e = edge_paths(d, ell_h, Om_of(f))
        for j in (0, 1):
            H_[f"R1{j}"].append(e[f"R1{j}"]); H_[f"TT1{j}"].append(sum(e[f"TT1{j}"].values())); kk[j].append(e["k"][j])
    res["_H"] = {key: np.array(v) for key, v in H_.items()}; res["_k"] = {j: np.array(v) for j, v in kk.items()}
    res["sec"] = time.time() - t0
    return res
def synth(res, window, probe_on):
    f = FREQ; df = f[1] - f[0]; B = burst_spectrum(f, window)
    k0, k1 = res["_k"][0], res["_k"][1]
    Pe = np.array([probe(k) for k in k1]) if probe_on else np.ones(len(f))
    Pr = {j: (np.array([probe(k) for k in res["_k"][j]]) if probe_on else np.ones(len(f))) for j in (0, 1)}
    X = B * Pe / k1                                     # SH1 excitability ~ 1/k_1 for a surface source
    t = np.arange(4096) / 4096 / df
    def pp(Y):
        u = np.real(2 * (Y[None, :] * np.exp(-2j * np.pi * f[None, :] * t[:, None])).sum(1) * df); return u.max() - u.min()
    Ainc = pp(X * Pr[1]); out = {}
    for key in ("R10", "R11", "TT10", "TT11"):
        j = int(key[-1]); out[key] = pp(X * res["_H"][key] * Pr[j]) / Ainc
    return out
if __name__ == "__main__":
    from multiprocessing import Pool
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    exp_pos = {0.25: [0.0, 0.14004, 0.2, 1.13426], 0.75: [0.0, 0.42012, 0.6, 0.85689, 1.03923, 1.28671, 3.40276]}
    jobs = []
    for d in (0.25, 0.75):
        grid = sorted(set(np.round(np.concatenate([np.arange(0, 0.5, 0.025), np.arange(0.5, 5.0001, 0.1), exp_pos[d]]), 5)))
        jobs += [(d, g) for g in grid]
    t0 = time.time()
    allres = []
    with Pool(nproc) as pool:
        for i, r in enumerate(pool.imap(job, jobs, chunksize=1)):
            allres.append(r); print(f"{i + 1}/{len(jobs)} depth={r['depth']} ell/lam={r['ell_lam']} {r['sec']:.0f} s", flush=True)
    rows = []
    for r in allres:
        b = synth(r, "hann", False); bp = synth(r, "hann", True); br = synth(r, "rect", True)
        row = {k: v for k, v in r.items() if not k.startswith("_") and k != "sec"}
        for key in ("R10", "R11", "TT10", "TT11"):
            row[f"burst_{key}"] = b[key]; row[f"burstP_{key}"] = bp[key]; row[f"burstPrect_{key}"] = br[key]
        rows.append(row)
    keys = list(rows[0].keys())
    with open(os.path.join(OUT, "kubrusly_benchmark.csv"), "w", newline="") as fh:
        fh.write("# Free-plate SH solver (paper2/shplate.py) vs Kubrusly et al. (2019) Figs 12-13; see kubrusly_benchmark.py docstring.\n")
        fh.write("# depth = d/h; ell_lam = taper length / 10 mm; columns: <variant>_<R1j|TT1j>, amplitude ratios of surface u_3.\n")
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        for row in rows: w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in row.items()})
    print(f"{len(rows)} rows in {time.time() - t0:.0f} s")
