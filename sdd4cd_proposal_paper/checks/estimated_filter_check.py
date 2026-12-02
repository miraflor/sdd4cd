"""Simulation check of Proposition 3(iii): with no field action (Gamma = 0), the first-order error of an estimated
per-column filter only rescales the columns, so partial correlations on L-hat differ from those on L at order 1/n.

Chain A -> B -> C, beta = 0.8 on both edges, unit shock variances, strengths 0.95, 0.5 and 0.9 (case 2),
square grids with rook neighbours (each row of W averages the adjacent sites), 1,000 data sets per grid.
Each rho_j is estimated by maximum likelihood from its own column (spatial autoregressive model, no intercept).
Partial correlations are computed from centred columns, as the learners do.  Needs numpy and scipy.
"""
import numpy as np
from scipy.optimize import minimize_scalar

def grid_W(m):
    n = m * m; W = np.zeros((n, n))
    for r in range(m):
        for c in range(m):
            nb = [(r + dr, c + dc) for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)) if 0 <= r + dr < m and 0 <= c + dc < m]
            for rr, cc in nb: W[r * m + c, rr * m + cc] = 1 / len(nb)
    return W

def pcorr_AC_given_B(T):
    X = T - T.mean(0); S = X.T @ X / len(X); P = np.linalg.inv(S)
    return -P[0, 2] / np.sqrt(P[0, 0] * P[2, 2]), S[0, 2]

def ml_rho(y, Wy, lam):
    n = len(y)
    def nll(r):
        e = y - r * Wy
        return 0.5 * n * np.log(e @ e / n) - np.sum(np.log(1 - r * lam))
    return minimize_scalar(nll, bounds=(-0.999, 0.999), method='bounded', options={'xatol': 1e-9}).x

def run(m, rhos=(0.95, 0.5, 0.9), R=1000, beta=0.8, seed=1):
    W = grid_W(m); n = m * m; I = np.eye(n)
    lam = np.real(np.linalg.eigvals(W))
    Phi = [np.linalg.inv(I - r * W) for r in rhos]
    rng = np.random.default_rng(seed)
    rL, rLh, sL, sLh = [], [], [], []
    for _ in range(R):
        E = rng.standard_normal((n, 3))
        L = np.empty((n, 3)); L[:, 0] = E[:, 0]; L[:, 1] = beta * L[:, 0] + E[:, 1]; L[:, 2] = beta * L[:, 1] + E[:, 2]
        Y = np.column_stack([Phi[j] @ L[:, j] for j in range(3)]); WY = W @ Y
        rh = np.array([ml_rho(Y[:, j], WY[:, j], lam) for j in range(3)])
        a, b = pcorr_AC_given_B(L); c, d = pcorr_AC_given_B(Y - WY * rh)
        rL.append(a); rLh.append(c); sL.append(b); sLh.append(d)
    rL, rLh, sL, sLh = map(np.array, (rL, rLh, sL, sLh))
    z = lambda r: np.sqrt(n - 4) * np.arctanh(r)
    kL, kLh = np.abs(z(rL)) > 1.959964, np.abs(z(rLh)) > 1.959964
    print('%4d sites: sd of sqrt(n)*(r(Lhat)-r(L)) = %.3f ; sd of sqrt(n)*(cov(Lhat)-cov(L)) = %.3f ; '
          'rejections at 0.05: L %.1f%%, Lhat %.1f%% ; same decision %.1f%%'
          % (n, np.sqrt(n) * np.std(rLh - rL), np.sqrt(n) * np.std(sLh - sL), 100 * kL.mean(), 100 * kLh.mean(), 100 * (kL == kLh).mean()))

if __name__ == '__main__':
    for m in (15, 30):
        run(m)
