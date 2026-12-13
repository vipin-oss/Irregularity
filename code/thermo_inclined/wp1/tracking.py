"""Full trapped-mode spectrum at fixed k and multimode tracking through avoided crossings.

spectrum(): seeds from the independent collocation solver, every root refined and checked with the
partial-wave solver (convergence flag, scaled smallest singular value, decay count); duplicates
removed; depth-integrated SH kinetic-energy fraction, layer kinetic-energy fraction and interface SH fraction attached.

track(): branches linked between neighbouring k by the mass-weighted overlap (MAC) of the
reconstructed displacement profiles (Hungarian assignment).  A step is accepted only if every link
has MAC >= MAC_OK and the runner-up for each link is <= MAC_AMBIG; otherwise the step is halved
(down to a minimum step), so both branches of an avoided crossing are followed adiabatically.
The root with the largest SH fraction is NOT assumed to be the continuation of anything."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from common import *
from collocation import Collocation

MAC_OK, MAC_AMBIG = 0.90, 0.30

class Root:
    def __init__(self, kt, c, info):
        self.kt, self.c, self.info = kt, c, info
        self.mode = S2.Mode(info["system"])
        self.sh = self.mode.sh_fraction()
        self.layer = self.mode.layer_fraction()
        u = self.mode.fields(np.array([0.0]))[:3, 0]
        self.sh_iface = abs(u[2])**2 / np.sum(abs(u)**2)

def spectrum(kt, tL, tS, clim, h=H, model=FOURIER, colloc=(30, 70), margin=1e-4):
    k = 2 * np.pi * kt / h
    seeds = [c for c, _, _ in Collocation(tL, tS, h, *colloc).modes(k, clim * (1 - margin))]
    roots = []
    for c0 in seeds:
        c, info = S2.solve_c(c0 + 0j, k, h, tL, tS, model)
        if not S2.accept(info) or c.real >= clim:
            continue
        if any(abs(c - r.c) < 1e-9 * abs(c) for r in roots):
            continue
        roots.append(Root(kt, c, info))
    roots.sort(key=lambda r: r.c.real)
    return roots

def link(prev, new):
    """Assignment prev -> new by MAC; returns (pairs, ok, minmac, maxrunnerup, Mmatrix)."""
    if not prev or not new:
        return [], True, 1.0, 0.0, None
    M = np.array([[S2.mac(a.mode, b.mode) for b in new] for a in prev])
    r, c = linear_sum_assignment(-M)
    pairs = list(zip(r, c))
    minmac = min(M[i, j] for i, j in pairs)
    runner = 0.0
    for i, j in pairs:
        row = np.delete(M[i], j); col = np.delete(M[:, j], i)
        runner = max(runner, row.max() if row.size else 0, col.max() if col.size else 0)
    ok = minmac >= MAC_OK and runner <= MAC_AMBIG
    return pairs, ok, minmac, runner, M

class UnresolvedLink(RuntimeError):
    """Raised when a MAC link is still ambiguous at the minimum step; such a link is never accepted."""

def track(kts, tL, tS, clim, h=H, model=FOURIER, min_step=1e-4, log=None):
    """Adaptive multimode tracking over the k~ list.  Returns list of branches; each branch is a list
    of Root, plus a list of step records."""
    pts = [spectrum(kts[0], tL, tS, clim, h, model)]
    ks = [kts[0]]
    steps = []
    for kt in kts[1:]:
        pending = [kt]
        while pending:
            kn = pending[-1]
            sp = spectrum(kn, tL, tS, clim, h, model)
            pairs, ok, mn, ru, _ = link(pts[-1], sp)
            dk = kn - ks[-1]
            if not ok and dk <= min_step:
                msg = f"unresolved MAC link at minimum step, k~ {ks[-1]:.6f}->{kn:.6f}: min MAC {mn:.3f}, runner-up {ru:.3f}"
                if log: log("    " + msg)
                raise UnresolvedLink(msg)
            if ok:
                steps.append(dict(k0=ks[-1], k1=kn, minmac=mn, runner=ru, ok=ok, n0=len(pts[-1]), n1=len(sp), pairs=pairs))
                pts.append(sp); ks.append(kn); pending.pop()
            else:
                pending.append(ks[-1] + dk / 2)
    # build branches
    branches = []
    cur = {i: len(branches) + i for i in range(len(pts[0]))}
    branches = [[r] for r in pts[0]]
    for s, sp in zip(steps, pts[1:]):
        nxt = {}
        for i, j in s["pairs"]:
            b = cur[i]; branches[b].append(sp[j]); nxt[j] = b
        for j in range(len(sp)):
            if j not in nxt:
                branches.append([sp[j]]); nxt[j] = len(branches) - 1
        cur = nxt
    return branches, steps, ks

def track_gamma(kt, c_start, gammas, clim, dT=0.0, h=H, max_step=2.5, min_step=0.02):
    """Follow one root in gamma (heat off, optional dT prestress) by MAC, adaptive step.
    Returns {gamma: Root} for the requested gammas, and the minimum MAC met on the way."""
    sp = spectrum(kt, *media(0.0, False, dT), clim, h)
    j = int(np.argmin([abs(r.c.real - c_start) for r in sp]))
    out, g, dg, minmac = {}, 0.0, max_step, 1.0
    targets = sorted(gammas)
    if abs(targets[0]) < 1e-12: out[0.0] = sp[j]
    while g < targets[-1] - 1e-9:
        nxt = min([t for t in targets if t > g + 1e-9] + [g + dg])
        spn = spectrum(kt, *media(nxt, False, dT), clim, h)
        pairs, ok, mn, ru, M = link(sp, spn)
        if not ok:
            if nxt - g > min_step:
                dg = (nxt - g) / 2; continue
            raise UnresolvedLink(f"unresolved MAC link in gamma at k~ {kt}: {g:.4f}->{nxt:.4f} deg, "
                                 f"min MAC {mn:.3f}, runner-up {ru:.3f}")
        j = dict(pairs)[j]; minmac = min(minmac, M[:, j].max() if M is not None else 1.0)
        g, sp = nxt, spn; dg = max_step
        if any(abs(g - t) < 1e-9 for t in targets): out[g] = sp[j]
    return out, minmac, j
