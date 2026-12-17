"""Temperature pilot, Step 1 (flat guide only, SAFE): mode gap of the pair b1, b2 (M1, M2) of the set-B layer at the
paper-1 lower-pair frequency of set B, for the 11 temperatures of the corrected Tang and Cao table.

Frequency: r = Omega/Omega0 = 1.0847 (set B, M1 -> M2 local optimum of paper 1, Table 'opt'; exact value read from
wp5_closure/out/ds2_x12.csv), Omega0 and lambda0 of set A, x12.  Scan mesh (wp4/core.SCAN), as paper 1.
Labels: index from the largest wavenumber (b0 = largest k); a MAC check between neighbouring temperatures confirms
that b1 and b2 keep their identity.
Pass rule (written by the author before the run): delta_k = k_b1 - k_b2 changes by at least 2 % between 20 and 120 C
AND the number of trapped modes does not change over 20-120 C.  If either fails, Step 2 is not run.
Also reported (context only, no pass mark): the same at r = 1 (Omega0 of set A), and delta_k on the finer WP3 mesh
(wp4/core.FINE) at 20 and 120 C.
Run: python3 step1_flat.py -> out/step1_flat.txt, out/step1_flat.csv, out/step1_flat.json"""
import json, time
from common_t import *

LINES = []


def P(s=""):
    LINES.append(s)
    print(s, flush=True)


def sweep(Om, kt, cfg=None, temps=TEMPS):
    rows, prevV, mac_ok, mac_min = [], None, True, 1.0
    for T in temps:
        pb = problem(T, Om, kt, cfg)
        lab = branch(pb); n = len(pb.fp)
        k = {b: pb.md.k[i].real for b, i in lab.items()}
        V = pb.md.W[:, pb.fp]; V = V / np.linalg.norm(V, axis=0)
        if prevV is not None and prevV.shape[1] == n:
            mac = np.abs(prevV.conj().T @ V)
            for q in (1, 2):                                   # branch index from the end
                a = n - 1 - q; b = int(np.argmax(mac[a]))
                mac_ok &= (b == a) and mac[a, b] > 0.9
                mac_min = min(mac_min, mac[a, a])
        elif prevV is not None:
            mac_ok = False
        prevV = V
        ku, iu, pu = nearest_untrapped(pb)
        rows.append(dict(T=T, n=n, k=k, dk=k["b1"] - k["b2"] if "b2" in k else np.nan,
                         pml={b: float(pb.md.pmlfrac[i]) for b, i in lab.items()},
                         untrapped=(complex(ku), float(iu), pu)))
    return rows, bool(mac_ok), float(mac_min)


if __name__ == "__main__":
    t0 = time.time()
    Om0, kt = reference()
    P("Temperature pilot, Step 1: flat guide (SAFE), set-B layer (Tang and Cao, corrected Table I) at 20-120 C.")
    P(f"Input table: tang_cao_tableI_full_corrected.csv ({len(TEMPS)} rows, T = {TEMPS[0]}-{TEMPS[-1]} C); units assumed "
      "c 1e10 N/m2, e C/m2, eps^S/eps0 (as the paper-1 set-B table; 20 and 120 C rows identical to it).")
    P("Fixed, no temperature data: substrate CoFe2O4, layer density 7609.2 kg/m3 and permeability, c_L, rho0, lambda0.")
    P(f"Omega0 (x12, set A) {Om0:.6f}, lambda0 {1 / kt:.6f} h; r = {R_B:.10f} (paper 1, set B, M1 -> M2 optimum); "
      f"Omega = {R_B * Om0:.6f}; scan mesh {C.SCAN}")
    rows, mac_ok, mac_min = sweep(R_B * Om0, kt)
    d20 = rows[0]["dk"]
    P("")
    P(" T(C)  n  k_b1 h      k_b2 h      dk h        dk/dk(20)   trapped k h (b0..)                      nearest untrapped mode k h (|Im k|/Re k, PML frac)")
    for r in rows:
        ks = ", ".join(f"{r['k'][f'b{q}']:.6f}" for q in range(r["n"]))
        u = r["untrapped"]
        P(f" {r['T']:4d}  {r['n']}  {r['k']['b1']:.6f}  {r['k'].get('b2', np.nan):.6f}  {r['dk']:.6f}  {r['dk'] / d20:.6f}  "
          f"{ks:40s} {u[0].real:.4f}{u[0].imag:+.4f}i ({u[1]:.1e}, {u[2]:.2f})")
    dks = np.array([r["dk"] for r in rows]); ns = [r["n"] for r in rows]
    rel = dks[-1] / d20 - 1
    c1 = abs(rel) >= 0.02; c2 = len(set(ns)) == 1
    P("")
    P(f"delta_k(120 C)/delta_k(20 C) - 1 = {rel * 100:+.3f} %  (largest |change| over the range {np.abs(dks / d20 - 1).max() * 100:.3f} %)")
    P(f"criterion 1, |change| >= 2 %: {'pass' if c1 else 'FAIL'}")
    P(f"criterion 2, trapped-mode count constant over 20-120 C (counts {sorted(set(ns))}): {'pass' if c2 else 'FAIL'}")
    P(f"MAC check of b1, b2 between neighbouring temperatures (> 0.9, same index): {'ok' if mac_ok else 'NOT ok'} (smallest {mac_min:.6f})")
    P(f"smallest PML fraction margin: trapped modes have PML fraction <= "
      f"{max(max(r['pml'].values()) for r in rows):.2e} (limit 0.05)")
    step1 = bool(c1 and c2 and mac_ok)
    P(f"STEP 1 VERDICT: {'PASS, Step 2 may run' if step1 else 'FAIL, Step 2 not run'}")

    P("")
    P("Context only (no pass mark): the same table at r = 1 (Omega0 of set A), scan mesh")
    rows1, mac1, _ = sweep(Om0, kt)
    for r in rows1:
        P(f" {r['T']:4d}  n {r['n']}  dk h {r['dk']:.6f}  dk/dk(20) {r['dk'] / rows1[0]['dk']:.6f}  "
          f"lowest trapped k h {min(r['k'].values()):.6f}; nearest untrapped {r['untrapped'][0].real:.4f}{r['untrapped'][0].imag:+.4f}i")
    P("")
    P("Mesh context (no pass mark): r = 1.0847, finer WP3 mesh wp4/core.FINE at 20 and 120 C")
    rf, _, _ = sweep(R_B * Om0, kt, C.FINE, temps=[20, 120])
    for r in rf:
        P(f" {r['T']:4d}  n {r['n']}  k_b1 h {r['k']['b1']:.6f}  k_b2 h {r['k']['b2']:.6f}  dk h {r['dk']:.6f}")
    rel_f = rf[1]["dk"] / rf[0]["dk"] - 1
    P(f" fine mesh: delta_k(120)/delta_k(20) - 1 = {rel_f * 100:+.3f} % (scan mesh {rel * 100:+.3f} %)")
    P(f"\nrun time {time.time() - t0:.1f} s")

    open(os.path.join(OUT, "step1_flat.txt"), "w").write("\n".join(LINES) + "\n")
    with open(os.path.join(OUT, "step1_flat.csv"), "w") as fh:
        fh.write("T_C,n_trapped,k_b1_h,k_b2_h,dk_h,dk_over_dk20\n")
        for r in rows:
            fh.write(f"{r['T']},{r['n']},{r['k']['b1']:.10f},{r['k'].get('b2', np.nan):.10f},{r['dk']:.10f},{r['dk'] / d20:.10f}\n")
    json.dump(dict(r=R_B, Omega=R_B * Om0, Omega0=Om0, kt_ref=kt, temps=TEMPS, dk=dks.tolist(), n=ns,
                   rel_change_120=rel, crit_dk=bool(c1), crit_n=bool(c2), mac_ok=mac_ok, mac_min=mac_min,
                   step1_pass=step1, fine_rel_change_120=rel_f),
              open(os.path.join(OUT, "step1_flat.json"), "w"), indent=1)
