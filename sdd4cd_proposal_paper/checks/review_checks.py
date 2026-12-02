"""Population values added in the December 2026 revision (no sampling).  Needs numpy and scipy.

1. Example 2 at the value of gamma where the marginal covariance of l_A and l_C is zero.
2. kappa_A with and without centring, on the 30 x 30 grid and on small grids.
3. The first-order variance factor n tr(C1 C2) / (tr C1 tr C2) of a correlation between two independent columns.
4. The chance that the BIC keeps a null edge, n r^2 ~ 8.2 chi2_1 against log n.
"""
import numpy as np
from scipy.stats import chi2

def grid_W(m):
    n = m * m; W = np.zeros((n, n))
    for r in range(m):
        for c in range(m):
            nb = [(r + dr, c + dc) for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)) if 0 <= r + dr < m and 0 <= c + dc < m]
            for rr, cc in nb: W[r * m + c, rr * m + cc] = 1 / len(nb)
    return W

W = grid_W(30); n = 900; I = np.eye(n); Z = np.zeros((n, n))
rho = 0.9; Phi = np.linalg.inv(I - rho * W); H = rho * W @ Phi
kappa = np.trace(H) / n; beta = betap = 0.8

def pooled(cols):
    M = np.zeros((len(cols),) * 2)
    for a, A in enumerate(cols):
        for b, B in enumerate(cols):
            M[a, b] = sum(np.sum(A[s] * B[s]) for s in range(3)) / n
    return M
def pc(M, i, j, S):
    idx = [i, j] + list(S); P = np.linalg.inv(M[np.ix_(idx, idx)]); return -P[0, 1] / np.sqrt(P[0, 0] * P[1, 1])

gstar = -betap * beta / kappa
lA = [I, Z, Z]; lB = [beta * I, I, Z]; fA = [H, Z, Z]; lC = [betap * beta * I + gstar * H, betap * I, I]
ML = pooled([lA, lB, lC]); MY = pooled([[Phi @ x for x in c] for c in (lA, lB, lC)]); MLF = pooled([lA, lB, lC, fA])
print('1. gamma* = %.4f (kappa_A = %.6f)' % (gstar, kappa))
print('   M_L : r(A,C) = %.4f  r(A,C|B) = %.4f  r(A,B) = %.4f  r(B,C) = %.4f  r(A,B|C) = %.4f  r(B,C|A) = %.4f'
      % (pc(ML, 0, 2, []), pc(ML, 0, 2, [1]), pc(ML, 0, 1, []), pc(ML, 1, 2, []), pc(ML, 0, 1, [2]), pc(ML, 1, 2, [0])))
print('   M_Y : r(A,C) = %.4f  r(A,C|B) = %.4f' % (pc(MY, 0, 2, []), pc(MY, 0, 2, [1])))
print('   [L,F]: r(lA,lC | lB,fA) = %.1e' % pc(MLF, 0, 2, [1, 3]))
print('2. kappa_A on the 30x30 grid, rho 0.9: uncentred %.4f, centred %.4f' % (kappa, np.trace((I - np.ones((n, n)) / n) @ H) / n))
for m in (2, 3, 4, 5):
    Wm = grid_W(m); k = m * m; Ik = np.eye(k); Hm = rho * Wm @ np.linalg.inv(Ik - rho * Wm)
    print('   %dx%d grid: uncentred %.4f, centred %.4f' % (m, m, np.trace(Hm) / k, np.trace((Ik - np.ones((k, k)) / k) @ Hm) / k))
def C(r):
    P = np.linalg.inv(I - r * W); return P @ P.T
for r1, r2 in ((0.9, 0.9), (0.9, -0.9)):
    C1, C2 = C(r1), C(r2)
    print('3. strengths %+.1f and %+.1f: factor %.3f' % (r1, r2, n * np.trace(C1 @ C2) / (np.trace(C1) * np.trace(C2))))
for nn in (900, 10_000, 1_000_000):
    print('4. n = %d: P(8.2 chi2_1 > log n) = %.3f' % (nn, chi2.sf(np.log(nn) / 8.2, 1)))
