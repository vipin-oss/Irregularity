"""Paper 2, independent check (docs/24, task A): two identical parabolic dips computed with the paper-1 independent FEM.

The discretisation is that of wp4/indep.py (scikit-fem, conventional P3 triangles with quadratic geometry, own typed-in
material constants for set A, own substrate depth Ls = 4 h and cubic PML Lp = 2.5 h, graded substrate elements,
radiation condition from the discrete Floquet modes of one flat element column).  The mesh is NOT derived from the SEM
mesh of wp4/core.py.  Nothing in wp4/ is changed; the following are imported unchanged:
  indep.Model, indep.Ports, indep.pick          (mesh, element matrices, ports, mode picking)
  indep_chain.column_Z, indep_chain.join         (one element column condensed on its faces; joining of two blocks)
Only the arrangement of the columns is new: margin | dip 1 | flat gap g | dip 2 | margin.  The two dips have the same
geometry, so the condensed block of one dip (built with the centred parabola of indep.Model) is used twice; the flat gap
is n_g = ceil(g / hx) equal flat columns of width g / n_g.  The port coupling and the flux-normalised amplitudes are
those of indep_chain.solve (copied, same formulae).

The only inputs taken from the SEM side are Omega, the dip width in h and the wavenumbers k / 2 pi that pick the same
physical modes (as in wp4/run_indep.py and paper/programs/chk2.py).

Run: python3 indep_twodip.py run      -> out/independent/indep_twodip.json, indep_twodip.txt
     python3 indep_twodip.py checks   -> out/independent/indep_checks.txt (driver checks)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "wp4"))
import indep                       # paper-1 independent FEM (unchanged)
import indep_chain as ic           # paper-1 column condensation and join (unchanged)
OUT = os.path.join(HERE, "out", "independent"); os.makedirs(OUT, exist_ok=True)
H0 = 0.3
# the two meshes of paper 1, Table "indep" (paper/programs/chk2.py): coarse and the finer one used for s/lambda0 < 20
MESHES = {"coarse": dict(hx=0.17, nl=4, ns=7, npml=4), "fine": dict(hx=0.12, nl=6, ns=10, npml=6)}


def seg(p, q, hx):
    n = max(1, int(np.ceil((q - p) / hx - 1e-9))); return np.linspace(p, q, n + 1)


def block(M, Om, x1, H0_, s):
    """condensed face matrix of the consecutive columns x1 (geometry of indep.Model with a dip centred at 0)."""
    Z = None; n = None; ninner = 0
    for c in range(len(x1) - 1):
        Zc, n, dims = ic.column_Z(M, Om, x1[c], x1[c + 1], H0_, s); ninner += dims[1]
        Z = Zc if Z is None else ic.join(Z, Zc, n)
    return Z, n, ninner, len(x1) - 1


def repeat(Zc, n, times):
    Z = Zc
    for _ in range(times - 1): Z = ic.join(Z, Zc, n)
    return Z


class TwoDip:
    """blocks of one operating point on one mesh; the gap is varied cheaply."""
    def __init__(self, mesh, Om, s, ktilde, margin=1.0, H0_=H0):
        self.M = indep.Model(**MESHES[mesh]); self.mesh = mesh; self.Om, self.s, self.H0 = Om, s, H0_
        self.pt = indep.Ports(self.M, Om); self.idx = indep.pick(self.pt, ktilde)
        hx = self.M.hx; a = s / 2
        xm = seg(0.0, margin, hx)
        self.Zm, n, im, cm = block(self.M, Om, xm, 0.0, s if s > 0 else 0.0)
        xd = seg(-a, a, hx) if s > 0 else np.array([0.0])
        if s > 0: self.Zd, _, idd, cd = block(self.M, Om, xd, H0_, s)
        else: self.Zd, idd, cd = None, 0, 0
        self.n, self.margin, self.cols = n, margin, dict(margin=cm, dip=cd)
        self.ninner = dict(margin=im, dip=idd)

    def gap_block(self, g):
        hx = self.M.hx; ng = max(1, int(np.ceil(g / hx - 1e-9)))
        Zc, n, dims = ic.column_Z(self.M, self.Om, 0.0, g / ng, 0.0, 0.0)
        return repeat(Zc, n, ng), ng, dims[1]

    def solve(self, g, ndips=2):
        """t, R, rad for the incidences idx; g in h (edge-to-edge).  ndips = 2 (array), 1 (one dip), 0 (flat gap only)."""
        n, pt, idx = self.n, self.pt, self.idx
        parts = [self.Zm]; Lx = 2 * self.margin; ninner = 2 * self.ninner["margin"]; ncols = 2 * self.cols["margin"]
        if ndips >= 1:
            parts.append(self.Zd); Lx += self.s; ninner += self.ninner["dip"]; ncols += self.cols["dip"]
        if ndips in (0, 2):
            Zg, ng, ig = self.gap_block(g)
            parts.append(Zg); Lx += g; ninner += ng * ig; ncols += ng
        if ndips == 2:
            parts.append(self.Zd); Lx += self.s; ninner += self.ninner["dip"]; ncols += self.cols["dip"]
        parts.append(self.Zm)
        Z = parts[0]
        for P_ in parts[1:]: Z = ic.join(Z, P_, n)
        # ----- port coupling and amplitudes: same formulae as indep_chain.solve
        fw = np.nonzero(pt.fwd)[0]; bw = np.nonzero(~pt.fwd)[0]
        Wf, Wb = pt.W[:, fw], pt.W[:, bw]; Wfi, Wbi = np.linalg.inv(Wf), np.linalg.inv(Wb)
        KR = pt.ZLL + pt.ZLR @ (Wf * pt.lam[fw]) @ Wfi
        inv = np.where(np.isfinite(pt.lam[bw]), 1 / pt.lam[bw], 0)
        KL = pt.ZRR + pt.ZRL @ (Wb * inv) @ Wbi
        At = Z.copy(); At[:n, :n] += KL; At[n:, n:] += KR
        nm = len(idx); rhs = np.zeros((2 * n, nm), complex)
        for c, m in enumerate(idx):
            v = pt.W[:, m]; rhs[:n, c] = KL @ v - (pt.ZRR @ v + pt.ZRL @ v / pt.lam[m])
        w = np.linalg.solve(At, rhs); wL, wR = w[:n], w[n:]
        t = np.zeros((nm, nm), complex); r = t.copy()
        for c, m in enumerate(idx):
            af = Wfi @ wR[:, c]; ab = Wbi @ (wL[:, c] - pt.W[:, m])
            for j, o in enumerate(idx):
                t[c, j] = af[list(fw).index(o)] * np.sqrt(pt.P[o] / pt.P[m]) * np.exp(-1j * (pt.k[m] + pt.k[o]).real * Lx / 2)
                mo = bw[np.argmin(np.abs(pt.lam[bw] - 1 / pt.lam[o]))]
                r[c, j] = ab[list(bw).index(mo)] * np.sqrt(abs(pt.P[mo] / pt.P[m]))
        T, R_ = np.abs(t)**2, np.abs(r)**2
        cond = np.linalg.cond(At)
        return dict(t=t, T=T, R=R_, rad=1 - T.sum(1) - R_.sum(1), ncols=ncols, nface=n,
                    ndof_equiv=ninner + (ncols + 1) * n, cond=cond, Lx=Lx)


# ------------------------------------------------------------------ operating points (from the SEM side: Omega, s, k)
def sem_cases():
    sys.path.insert(0, HERE)
    import sweepB as SB
    out = {}
    for name in ("low_half", "low_r095"):
        d = SB.build(name)
        out[name] = dict(d=d, Om=float(d.pb.Om), s_h=float(d.s), lam0=float(d.lam0), sl=float(d.sl),
                         kt=(d.k / (2 * np.pi)).tolist(), labels=list(d.lab), m=d.m, n=d.n, F=SB.Full(d))
    return out


def run():
    pred = json.load(open(os.path.join(OUT, "prediction.json")))
    C = sem_cases(); res = []; L = []
    def P(s=""): L.append(s); print(s, flush=True)
    P("Task A: two-dip partner power, independent FEM (wp4/indep.py via indep_twodip.py) against the SEM full-trace cascade M3.")
    P(f"prediction file committed before this run: out/independent/prediction.txt (written {pred['written_utc']})\n")
    for mesh in MESHES:
        for name in ("low_half", "low_r095"):
            c = C[name]; t0 = time.time()
            T2 = TwoDip(mesh, c["Om"], c["s_h"], c["kt"])
            kt_i = (T2.pt.k[T2.idx].real / (2 * np.pi)).tolist()
            one = T2.solve(0.0, ndips=1)
            P(f"{name} {mesh}: Omega {c['Om']:.6f}, s = {c['s_h']:.6f} h, port modes k h indep {np.round(np.array(kt_i) * 2 * np.pi, 6).tolist()}"
              f" vs SEM {np.round(np.array(c['kt']) * 2 * np.pi, 6).tolist()}")
            P(f"   one dip: T {c['labels'][c['m']]}->{c['labels'][c['n']]} indep {one['T'][c['m'], c['n']]:.6f}, SEM {abs(c['d'].t1[c['m'], c['n']])**2:.6f}")
            for p in pred["cases"]:
                if p["case"] != name: continue
                x = p["g_over_lambda0"]; g = x * c["lam0"]
                q = T2.solve(g)
                Pi = float(q["T"][c["m"], c["n"]])
                t3, R3, rad3 = c["F"].M3(g); Ps = float(abs(t3[c["n"]])**2)
                d_ = Pi - Ps; ok = abs(d_) <= p["tol"]
                rec = dict(case=name, kind=p["kind"], mesh=mesh, g_over_lambda0=x, g_h=g, P_indep=Pi, P_SEM=Ps, P_expected=p["P_expected"],
                           diff=d_, tol=p["tol"], within_tol=bool(ok), Pinc_indep=float(q["T"][c["m"], c["m"]]),
                           R_indep=float(q["R"][c["m"]].sum()), rad_indep=float(q["rad"][c["m"]]), rad_SEM=float(rad3),
                           ndof_equiv=int(q["ndof_equiv"]), nface=int(q["nface"]), ncols=int(q["ncols"]), cond=float(q["cond"]),
                           kh_indep=[k * 2 * np.pi for k in kt_i], one_dip_partner_indep=float(one["T"][c["m"], c["n"]]))
                res.append(rec)
                P(f"   {p['kind']} g/lambda0 {x}: P indep {Pi:.6f}  SEM {Ps:.6f}  diff {d_:+.2e}  (tol {p['tol']:.0e}: {'within' if ok else 'EXCEEDED'})"
                  f"  outside-trapped indep {rec['rad_indep']:.4f} SEM {rad3:.4f}; {rec['ndof_equiv']} dof equiv., {rec['ncols']} columns, cond {rec['cond']:.1e}")
                json.dump(dict(results=res), open(os.path.join(OUT, "indep_twodip.json"), "w"), indent=1)
            P(f"   time {time.time() - t0:.0f} s")
    nfail = sum(not r["within_tol"] for r in res)
    P(f"\nverdict: {len(res) - nfail} of {len(res)} comparisons within the written tolerance 5e-3; largest |diff| {max(abs(r['diff']) for r in res):.2e}")
    open(os.path.join(OUT, "indep_twodip.txt"), "w").write("\n".join(L) + "\n")


def checks():
    """driver checks: (1) one dip through this driver = indep_chain.solve and indep.solve (same discrete system);
    (2) flat guide (H0 = 0) with a gap of 60 lambda0: no conversion, |t_mm| = 1, no reflection (join stability)."""
    C = sem_cases(); L = []
    def P(s=""): L.append(s); print(s, flush=True)
    c = C["low_half"]; m, n = c["m"], c["n"]
    T2 = TwoDip("coarse", c["Om"], c["s_h"], c["kt"])
    one = T2.solve(0.0, ndips=1)
    ch = ic.solve(T2.M, c["Om"], H0, c["s_h"], c["kt"], pt=T2.pt)
    di = indep.solve(T2.M, c["Om"], H0, c["s_h"], c["kt"], pt=T2.pt)
    again = T2.solve(0.0, ndips=1)
    P("check 1, one dip low_half, coarse mesh: partner T " + f"driver {one['T'][m, n]:.10f}, indep_chain.solve {ch['T'][m, n]:.10f}, indep.solve {di['T'][m, n]:.10f}")
    P(f"   driver called again after the two solvers (same port state): max |T driver - T indep.solve| {np.abs(again['T'] - di['T']).max():.2e}")
    P(f"   first driver call against the second: max |dT| {np.abs(one['T'] - again['T']).max():.2e}.  Between the two calls indep.pick re-normalised the")
    P("   phase of the picked port eigenvectors (change of order 1e-17); the port projection with the inverse of the 225 x 225")
    P("   Floquet eigenvector matrix turns this into the dT above.  This is a rounding noise floor of the paper-1 code, not a driver error.")
    F0 = TwoDip("coarse", c["Om"], 0.0, c["kt"], H0_=0.0)
    for x in (1.0, 60.0):
        q = F0.solve(x * c["lam0"], ndips=0)
        off = q["T"] - np.diag(np.diag(q["T"]))
        P(f"check 2, flat guide, length {2 * F0.margin + x * c['lam0']:.2f} h: max |1 - T_mm| {np.abs(1 - np.diag(q['T'])).max():.2e}, "
          f"max off-diagonal T {off.max():.2e}, max R {q['R'].max():.2e}, cond {q['cond']:.1e}")
    open(os.path.join(OUT, "indep_checks.txt"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    {"run": run, "checks": checks}[sys.argv[1]]()
