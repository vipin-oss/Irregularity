"""Mechanism beyond the reference frequency + edge-asymptotics reconciliation.
(1) Upper pair, set A, at r = 1 (reference) and r = 0.9206 (detuned long-dip optimum): SEM vs coupled-mode models
    (two modes, M2-M3-M4, all trapped modes): complex partner amplitude and converted power.
(2) Complex Born/edge decomposition on one phase convention (b_n = a_n exp(-i int k_n)):
    exact coupled-mode amplitude, first-order (Born) amplitude, leading edge term E, interior remainder R = Born - E.
usage: python3 chk10_mech.py  -> data/mech_detuned.json, data/edge_decomp_*.csv"""
import sys, os, json, numpy as np
from pcommon import *
from reduced import Local
from scipy.linalg import expm
out = {}; H0 = 0.3

def exact_b(L, sl, idx, N=None):
    s = sl / L.pb.kt_ref
    kmax = np.ptp(L.K[:, idx]) if len(idx) > 1 else 0
    N = N or int(max(600, 8 * s * (kmax + 0.3)))
    t = np.linspace(-1, 1, N + 1); tm = 0.5 * (t[1:] + t[:-1]); h = 2 / N
    d = L.H0 * (1 - tm**2); dd = -2 * L.H0 * tm * h
    K = L.kf(d)[:, idx]; C = L.Cf(d)[:, idx][:, :, idx]
    A = C * dd[:, None, None]; r = np.arange(len(idx)); A[:, r, r] += 1j * (s / 2) * h * K
    U = expm(A); Y = np.eye(len(idx), dtype=complex)
    for i in range(N): Y = U[i] @ Y
    intk = (s / 2) * h * K.sum(axis=0)           # int k_n dx
    return Y, intk

def born_edge(L, sl, m, n, N=20000):
    """first-order (Born) amplitude, edge term and remainder for conversion m -> n (global mode indices), b convention."""
    s = sl / L.pb.kt_ref
    x = (np.arange(N) + 0.5) / N * s - s / 2; h = s / N
    d = H0 * (1 - 4 * x**2 / s**2); dp = -8 * H0 * x / s**2
    km, kn = L.kf(d)[:, m], L.kf(d)[:, n]; C = L.Cf(d)[:, n, m]
    phi = np.cumsum(km - kn) * h - 0.5 * (km - kn) * h        # phi(x_i) midpoint rule from -s/2
    born = np.sum(dp * C * np.exp(1j * phi)) * h
    dk0 = L.kf(0.0)[m] - L.kf(0.0)[n]; C0 = L.Cf(0.0)[n, m]
    dphi = np.sum(km - kn) * h
    E = 4j * H0 * C0 / (s * dk0) * (1 + np.exp(1j * dphi))
    return born, E, born - E, dphi

for case, r in (("x34", 1.0), ("x34", 0.9206), ("x12", 1.0)):
    a = At("CLEVITE", case, r)
    with layer(a.q):
        L = Local(a.pb, H0)
    inc, par = f"b{a.inc}", f"b{a.out}"
    print(case, "r", r, "trapped", a.n, "modes in Local (continuation from d=0):", L.modes, "min MAC", round(L.minmac, 5), flush=True)
    sets = {"pair": [inc, par], "M2M3M4": ["b2", inc, par] if (case == "x34" and "b2" in L.modes) else None, "all": list(L.modes)}
    res = dict(modes=L.modes, minmac=float(L.minmac), widths={})
    for sl in (10.0, 20.0, 30.0, 40.0, 58.6, 59.6):
        sem = a.solve(sl); i, j = a.pos(a.inc), a.pos(a.out); tsem = sem["t"][i, j]
        row = dict(sem_t=[tsem.real, tsem.imag], sem_T=float(abs(tsem)**2), radiated=float(sem["rad"][i]))
        for name, keep in sets.items():
            if keep is None: continue
            rd = L.solve(sl, keep=keep); tl = rd["t"][keep.index(inc), keep.index(par)]
            row[name] = dict(t=[tl.real, tl.imag], T=float(abs(tl)**2), dT=float(abs(tl)**2 - abs(tsem)**2), dt=float(abs(tl - tsem)))
        res["widths"][str(sl)] = row; print(r, sl, {k: (round(v["T"], 4), round(v["dt"], 4)) if isinstance(v, dict) and "T" in v else v for k, v in row.items() if k in sets}, "SEM", round(row["sem_T"], 4), flush=True)
    out[f"{case}_r{r}"] = res
    json.dump(out, open(os.path.join(DATA, "mech_detuned.json"), "w"), indent=1)
    # edge decomposition for the pair
    idx = [L.modes.index(inc), L.modes.index(par)]
    rows = []
    for sl in np.arange(8, 121, 1.0):
        Y, intk = exact_b(L, sl, idx); bex = Y[1, 0] * np.exp(-1j * intk[1])
        born, E, R, dphi = born_edge(L, sl, idx[0], idx[1])
        rows.append([sl, bex.real, bex.imag, born.real, born.imag, E.real, E.imag, R.real, R.imag, dphi])
    np.savetxt(os.path.join(DATA, f"edge_decomp_{case}_r{r}.csv"), np.array(rows), delimiter=",", header="s_over_lambda0,b_exact_re,b_exact_im,born_re,born_im,E_re,E_im,R_re,R_im,dphi", comments="")
