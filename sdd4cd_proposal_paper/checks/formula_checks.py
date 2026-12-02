"""Check the closed forms used in the thesis proposal against the exact pooled matrices."""
import numpy as np, contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    from population_checks import W, I, n, model, pooled, pcor
beta = .8
# Example 1 (case 2): conditional covariance of A and C given B in M_Y equals Sigma_AC (K_AC - K_AB K_BC / K_BB)
rho = (.95, .5, .9); A = [np.linalg.inv(I - r * W) for r in rho]
K = np.array([[np.trace(A[j].T @ A[k]) / n for k in range(3)] for j in range(3)])
mp = model(rho); MY = pooled(mp, ['yA', 'yB', 'yC']); SG = pooled(model((.9, .9, .9)), ['lA', 'lB', 'lC'])
lhs = MY[0, 2] - MY[0, 1] * MY[1, 2] / MY[1, 1]; rhs = SG[0, 2] * (K[0, 2] - K[0, 1] * K[1, 2] / K[1, 1])
print('case 2: K =\n', np.round(K, 4)); print('  conditional cov A,C | B in M_Y: direct %.6f  formula %.6f' % (lhs, rhs))
print('  M_Y equals Sigma_G o K: max abs diff %.2e' % np.abs(MY - SG * K).max())
# Example 2 (case 3, one strength .9, gamma .8): partial cov of lA, lC given lB equals gamma * kappa * sigmaB^2 / vB
r = .9; H = r * W @ np.linalg.inv(I - r * W); kappa = np.trace(H) / n
mp = model((r, r, r), .8); ML = pooled(mp, ['lA', 'lB', 'lC'])
lhs = ML[0, 2] - ML[0, 1] * ML[1, 2] / ML[1, 1]; vB = beta**2 + 1; rhs = .8 * kappa * 1 / vB
print('case 3: kappa_A = (1/n) tr(rho W (I - rho W)^-1) = %.6f ; rho tr(W^2)/n = %.6f' % (kappa, r * np.trace(W @ W) / n))
print('  partial cov lA,lC | lB in M_L: direct %.6f  formula %.6f ; partial corr %.4f' % (lhs, rhs, pcor(ML, 0, 2, [1])))
for rr in (.95, .9, .7, .5):
    Ar = np.linalg.inv(I - rr * W); C = Ar @ Ar.T; Ct = C / np.sqrt(np.outer(C.diagonal(), C.diagonal()))
    ne = n**2 / np.trace(Ct @ Ct); infl = n / ne
    from math import erf, sqrt
    p = 2 * (1 - 0.5 * (1 + erf(1.959964 / sqrt(infl) / sqrt(2))))
    print('rho %.2f: n_eff %.1f, variance inflation %.2f, rejection rate of a 5%% test about %.2f' % (rr, ne, infl, p))
