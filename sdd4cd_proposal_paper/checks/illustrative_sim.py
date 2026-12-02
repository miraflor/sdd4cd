"""Illustrative simulation: the browser demonstration of the HTML deck (slide 36), run offline.

Same settings as the browser version:
  - 30 x 30 grid, rook neighbours, each row of W scaled to add to one (900 sites);
  - chain A -> B -> C inside every site, beta = 0.8;
  - case 1: strength 0.9 in every column, no field action;
    case 2: strengths 0.95, 0.5, 0.9, no field action;
    case 3: strength 0.9 in every column, the field part of A acts on the local part of C with gamma = 0.8;
  - exact filters: f_j = rho_j W y_j and l_j = y_j - f_j, with the true rho_j;
  - PC with Fisher's z at 5%; conditioning sets of up to 2 columns on Y and L, up to 3 on [L, F];
  - only edges are compared, not directions; on [L, F] only the edges among the local parts.
One difference: the browser solves (I - rho W) y = l by iteration (relative error about 1e-4); here it is solved exactly.

Run: python3 illustrative_sim.py   (about one minute)
"""
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

SIDE, R, SEED, BETA, GAMMA = 30, 1000, 20261202, 0.8, 0.8
N = SIDE * SIDE
ZCRIT = 1.959964


def grid_w(side):
    rows, cols = [], []
    for r in range(side):
        for c in range(side):
            i = r * side + c
            for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                rr, cc = r + dr, c + dc
                if 0 <= rr < side and 0 <= cc < side:
                    rows.append(i); cols.append(rr * side + cc)
    W = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(side * side, side * side))
    deg = np.asarray(W.sum(1)).ravel()
    return sp.diags(1.0 / deg) @ W


W = grid_w(SIDE)
I = sp.identity(N, format="csc")
LU = {}


def sar(l, rho):
    if rho not in LU:
        LU[rho] = spla.splu((I - rho * W).tocsc())
    return LU[rho].solve(l)


def independent(Rm, n, i, j, S):
    idx = [i, j] + list(S)
    P = np.linalg.inv(Rm[np.ix_(idx, idx)])
    r = -P[0, 1] / np.sqrt(P[0, 0] * P[1, 1])
    r = min(max(r, -0.999999), 0.999999)
    z = 0.5 * np.log((1 + r) / (1 - r))
    return abs(np.sqrt(n - len(S) - 3) * z) < ZCRIT


def pc_skeleton(cols, max_k):
    X = np.column_stack(cols)
    Rm = np.corrcoef(X, rowvar=False)
    p, n = X.shape[1], X.shape[0]
    adj = ~np.eye(p, dtype=bool)
    for k in range(0, min(max_k, p - 2) + 1):
        for i in range(p):
            for j in range(i + 1, p):
                if not adj[i, j]:
                    continue
                others = [q for q in range(p) if q not in (i, j) and (adj[i, q] or adj[j, q])]
                if len(others) < k:
                    continue
                for S in itertools.combinations(others, k):
                    if independent(Rm, n, i, j, S):
                        adj[i, j] = adj[j, i] = False
                        break
    return adj


def recovered(adj):
    edges = {(i, j) for i in range(3) for j in range(i + 1, 3) if adj[i, j]}
    return edges == {(0, 1), (1, 2)}


def one(rng, rhos, gamma):
    eA, eB, eC = rng.standard_normal((3, N))
    lA = eA
    yA = sar(lA, rhos[0]); fA = rhos[0] * (W @ yA)
    lB = BETA * lA + eB
    yB = sar(lB, rhos[1]); fB = rhos[1] * (W @ yB)
    lC = BETA * lB + gamma * fA + eC
    yC = sar(lC, rhos[2]); fC = rhos[2] * (W @ yC)
    return (recovered(pc_skeleton([yA, yB, yC], 2)),
            recovered(pc_skeleton([lA, lB, lC], 2)),
            recovered(pc_skeleton([lA, lB, lC, fA, fB, fC], 3)))


CASES = [("case 1: one strength for all columns", (0.9, 0.9, 0.9), 0.0),
         ("case 2: a strength per column", (0.95, 0.5, 0.9), 0.0),
         ("case 3: the field part of A acts on C", (0.9, 0.9, 0.9), GAMMA)]

if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    print(f"{R} data sets per case, seed {SEED}; share returning the true skeleton A - B - C")
    print(f"{'':40s} {'Y':>8s} {'L':>8s} {'[L,F]':>8s}")
    for name, rhos, gamma in CASES:
        hits = np.array([one(rng, rhos, gamma) for _ in range(R)])
        share = hits.mean(0)
        se = np.sqrt(share * (1 - share) / R)
        print(f"{name:40s} " + " ".join(f"{100*s:7.1f}%" for s in share)
              + "   (standard errors " + ", ".join(f"{100*e:.1f}" for e in se) + ")")
