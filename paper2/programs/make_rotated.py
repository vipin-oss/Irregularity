"""Rotated layer constants of paper 2 (appendix table table_rot.tex): no new physics, no solve.

The layer constants at T = 20 C and 120 C are built exactly as in the solver: common_t.tang_cao_T(T) (paper-1
function common6.tang_cao on the corrected Tang-Cao table) and materials.tensors(m, gamma) (rotation of the tensors
about x1 by gamma = 45 deg, C_ijkl = R R R R C0, e_kij = R R R e0, eps = R eps0 R^T).  The result is written in Voigt
form (order 11, 22, 33, 23, 13, 12).  As a check the same matrices are formed with the 6x6 Bond matrix
M of the rotation R (C' = M C0 M^T, e' = R e0 M^T); the largest difference is printed.
Writes paper2/manuscript/table_rot.tex.  Run: python3 paper2/programs/make_rotated.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
TP = os.path.abspath(os.path.join(HERE, "..", "..", "code", "thermo_inclined", "temp_pilot"))
sys.path.insert(0, TP); sys.path.insert(0, os.path.dirname(TP))
import common_t as CT                       # noqa: E402  (layer data, unchanged)
import materials as MAT                     # noqa: E402  (rotation, unchanged)

V = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
GAMMA = np.deg2rad(45.0)


def voigt(t):
    C = np.array([[t["C"][i, j, k, l] for (k, l) in V] for (i, j) in V])
    e = np.array([[t["e"][k, i, j] for (i, j) in V] for k in range(3)])
    return C, e, t["eps"]


def bond(R):
    """6x6 Bond matrix for stresses in the Voigt order 11, 22, 33, 23, 13, 12."""
    M = np.zeros((6, 6))
    for I, (i, j) in enumerate(V):
        for J, (k, l) in enumerate(V):
            M[I, J] = R[i, k] * R[j, l] + (R[i, l] * R[j, k] if k != l else 0.0)
    return M


res, chk = {}, 0.0
for T in (20, 120):
    m = CT.tang_cao_T(T)
    C, e, eps = voigt(MAT.tensors(m, GAMMA, thermal=False))
    C0, e0, eps0 = voigt(MAT.tensors(m, 0.0, thermal=False))
    c, s = np.cos(GAMMA), np.sin(GAMMA); R = np.array([[1, 0, 0], [0, c, -s], [0, s, c]]); M = bond(R)
    chk = max(chk, np.abs(M @ C0 @ M.T - C).max() / np.abs(C).max(), np.abs(R @ e0 @ M.T - e).max() / np.abs(e).max(),
              np.abs(R @ eps0 @ R.T - eps).max() / np.abs(eps).max())
    res[T] = (C / 1e9, e, eps / 1e-9)
print(f"Bond-matrix check, largest relative difference: {chk:.1e}")

ent = [("C", (0, 0)), ("C", (0, 1)), ("C", (0, 2)), ("C", (0, 3)), ("C", (1, 1)), ("C", (1, 2)), ("C", (1, 3)),
       ("C", (2, 2)), ("C", (2, 3)), ("C", (3, 3)), ("C", (4, 4)), ("C", (4, 5)), ("C", (5, 5)),
       ("e", (0, 4)), ("e", (0, 5)), ("e", (1, 0)), ("e", (1, 1)), ("e", (1, 2)), ("e", (1, 3)),
       ("e", (2, 0)), ("e", (2, 1)), ("e", (2, 2)), ("e", (2, 3)),
       ("eps", (0, 0)), ("eps", (1, 1)), ("eps", (1, 2)), ("eps", (2, 2))]
sym = {"C": "c'", "e": "e'", "eps": "\\varepsilon'"}
rows = []
for q, (i, j) in ent:
    a, b = (res[T][("C", "e", "eps").index(q)][i, j] for T in (20, 120))
    a = 0.0 if abs(a) < 5e-12 else a; b = 0.0 if abs(b) < 5e-12 else b
    rows.append((f"${sym[q]}_{{{i + 1}{j + 1}}}$", a, b, 3 if q == "C" else 4))
nz = [r for r in rows if abs(r[1]) > 1e-9 or abs(r[2]) > 1e-9]
half = (len(nz) + 1) // 2


def num(x, n):
    return f"{x:.{n}f}".replace("-", "$-$")

L = [r"\begin{table}[tbp]\centering\small",
     r"\caption{Layer constants in the global axes after the rotation \eqref{eq:rot} with $\gamma=45^\circ$, at "
     r"\SIlist{20;120}{\celsius} (Voigt order $11,22,33,23,13,12$; $c'$ in \si{\giga\pascal}, $e'$ in "
     r"\si{\coulomb\per\square\metre}, $\varepsilon'$ in \si{\nano\farad\per\metre}). All entries not listed are zero, "
     r"apart from the symmetric partners $c'_{JI}=c'_{IJ}$ and $\varepsilon'_{ji}=\varepsilon'_{ij}$. Made by "
     r"\texttt{paper2/programs/make\_rotated.py} with the rotation routine of the solver.}\label{tab:rot}",
     r"\begin{tabular}{lrr@{\qquad}lrr}\toprule",
     r" & \SI{20}{\celsius} & \SI{120}{\celsius} & & \SI{20}{\celsius} & \SI{120}{\celsius}\\\midrule"]
for k in range(half):
    a = nz[k]; b = nz[k + half] if k + half < len(nz) else None
    s1 = f"{a[0]} & {num(a[1], a[3])} & {num(a[2], a[3])}"
    s2 = f"{b[0]} & {num(b[1], b[3])} & {num(b[2], b[3])}" if b else " & & "
    L.append(s1 + " & " + s2 + r"\\")
L += [r"\bottomrule\end{tabular}\end{table}"]
open(os.path.join(HERE, "..", "manuscript", "table_rot.tex"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
