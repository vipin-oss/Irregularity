"""Paper 2, array pilot: scattering-matrix tools shared by the plate cascade check and the two-dip array.

Block convention.  A two-port scattering matrix S acts on modal amplitudes at two reference planes, L (left) and
R (right).  Incoming at L are forward modes, incoming at R are backward modes; outgoing at L are backward modes,
outgoing at R are forward modes.  S = [[S_LL, S_LR], [S_RL, S_RR]] with S_XY = outgoing at X per unit incoming at Y.
Columns and rows follow the order of the mode lists of the two planes.

Composition (Redheffer star product).  For two blocks in sequence (A left, B right) the interface amplitudes are
eliminated with one linear solve of (I - A_RR B_LL); this is the Schur complement of the coupled system and contains
no growing exponentials: every propagation factor that enters is exp(i k g) with Im k >= 0.

Flat segment of length g between two planes of the same flat guide: S_LL = S_RR = 0, S_RL = diag(exp(i k_f g)) for the
forward modes, S_LR = diag(exp(-i k_b g)) for the backward modes (Im k_b <= 0, so both factors have modulus <= 1)."""
import numpy as np

def blocks(S, nL):
    return S[:nL, :nL], S[:nL, nL:], S[nL:, :nL], S[nL:, nL:]

def star(A, nAL, B, nBL):
    """A (left planes nAL modes, right planes nAR) star B (left nBL = nAR, right nBR).  Returns (S, nL)."""
    ALL, ALR, ARL, ARR = blocks(A, nAL); BLL, BLR, BRL, BRR = blocks(B, nBL)
    assert ARR.shape[0] == BLL.shape[0], "interface size mismatch"
    I = np.eye(ARR.shape[0])
    M1 = np.linalg.solve(I - ARR @ BLL, np.hstack([ARL, ARR @ BLR]))      # x = M1 [a; b]  (right-going at interface)
    nA, nB = ARL.shape[1], BLR.shape[1]
    X_a, X_b = M1[:, :nA], M1[:, nA:]
    Y_a, Y_b = BLL @ X_a, BLL @ X_b + BLR                                  # y (left-going at interface)
    SLL = ALL + ALR @ Y_a; SLR = ALR @ Y_b
    SRL = BRL @ X_a; SRR = BRR + BRL @ X_b
    return np.block([[SLL, SLR], [SRL, SRR]]), nAL

def flat(kf, kb, g):
    """scattering matrix of a flat segment of length g (forward wavenumbers kf, backward kb, same mode order)."""
    n = len(kf); Z = np.zeros((n, n), complex)
    return np.block([[Z, np.diag(np.exp(-1j * np.asarray(kb) * g))], [np.diag(np.exp(1j * np.asarray(kf) * g)), Z]])

def mirror(S, nL):
    """two-port seen from the other side, for a block whose mirror image x1 -> -x1 maps forward mode j onto
    backward mode j with the same profile (true for the scalar SH basis of plate_cascade.Basis)."""
    LL, LR, RL, RR = blocks(S, nL)
    return np.block([[RR, RL], [LR, LL]]), S.shape[0] - nL

def restrict(S, nL, keepL, keepR):
    """sub-matrix on selected modes of the left and right planes."""
    idx = np.concatenate([np.asarray(keepL, int), nL + np.asarray(keepR, int)])
    return S[np.ix_(idx, idx)], len(keepL)
