"""Exact population checks for the thesis proposal (no sampling).

Grid of the running example: 30 x 30 sites, rook neighbours, each row of W averages the neighbours.
Chain A -> B -> C inside a site, coefficient 0.8 on each edge, unit shock variances.
Model:  l_j = sum_k beta_jk l_k + sum_k gamma_jk f_k + e_j ,  y_j = (I - rho_j W)^{-1} l_j ,  f_j = rho_j W y_j .
For a table T (columns are n-vectors that are linear in the shocks), the learner's population object is the
pooled second-moment matrix M_T[a,b] = (1/n) E[t_a' t_b].  Conditional independence for the oracle = zero partial
correlation of M_T.
"""
import itertools, numpy as np
np.set_printoptions(precision=4, suppress=True)

side = 30; n = side * side
W = np.zeros((n, n))
for r in range(side):
    for c in range(side):
        i = r * side + c; nb = []
        if r > 0: nb.append(i - side)
        if r < side - 1: nb.append(i + side)
        if c > 0: nb.append(i - 1)
        if c < side - 1: nb.append(i + 1)
        for h in nb: W[i, h] = 1.0 / len(nb)
I = np.eye(n)

def model(rho, gamma_CA=0.0, beta=0.8, p=3):
    """return dict of linear maps: column name -> list of n x n matrices, one per shock column (A,B,C)"""
    A = [np.linalg.inv(I - r * W) for r in rho]
    H = [r * W @ a for r, a in zip(rho, A)]          # f_j = H_j l_j
    Z = np.zeros((n, n))
    lA = [I, Z, Z]
    lB = [beta * lA[m] for m in range(3)]; lB[1] = lB[1] + I
    fA = [H[0] @ lA[m] for m in range(3)]
    lC = [beta * lB[m] + gamma_CA * fA[m] for m in range(3)]; lC[2] = lC[2] + I
    L = {'lA': lA, 'lB': lB, 'lC': lC}
    out = dict(L)
    for j, k in zip('ABC', range(3)):
        out['f' + j] = [H[k] @ L['l' + j][m] for m in range(3)]
        out['y' + j] = [A[k] @ L['l' + j][m] for m in range(3)]
    return out

def pooled(maps, names):
    m = len(names); M = np.zeros((m, m))
    for a in range(m):
        for b in range(a, m):
            v = sum(np.sum(maps[names[a]][s] * maps[names[b]][s]) for s in range(3)) / n   # (1/n) tr(T_a T_b')
            M[a, b] = M[b, a] = v
    return M

def pcor(M, i, j, S):
    idx = [i, j] + list(S); K = np.linalg.inv(M[np.ix_(idx, idx)])
    return -K[0, 1] / np.sqrt(K[0, 0] * K[1, 1])

def min_pcor(M, names, a, b):
    i, j = names.index(a), names.index(b); rest = [k for k in range(len(names)) if k not in (i, j)]
    best = (9, None)
    for s in range(len(rest) + 1):
        for S in itertools.combinations(rest, s):
            v = abs(pcor(M, i, j, S))
            if v < best[0]: best = (v, [names[k] for k in S])
    return best

cases = {'case 1 (rho .9 all)': ((.9, .9, .9), 0.0), 'case 2 (rho .95,.5,.9)': ((.95, .5, .9), 0.0),
         'case 3, one strength (rho .9, gamma .8)': ((.9, .9, .9), 0.8),
         'case 3, strength per column (rho .95,.5,.9, gamma .8)': ((.95, .5, .9), 0.8)}
SigmaG = None
for title, (rho, g) in cases.items():
    mp = model(rho, g)
    print('====', title)
    for tname, names in (('Y', ['yA', 'yB', 'yC']), ('L', ['lA', 'lB', 'lC']), ('[L,F]', ['lA', 'lB', 'lC', 'fA', 'fB', 'fC'])):
        M = pooled(mp, names)
        res = {pr: min_pcor(M, names, *pr) for pr in (('lA', 'lC') if tname != 'Y' else ('yA', 'yC'),
                                                      ('lA', 'lB') if tname != 'Y' else ('yA', 'yB'),
                                                      ('lB', 'lC') if tname != 'Y' else ('yB', 'yC'))}
        line = '  '.join('%s-%s: min|pcor| %.4f given %s' % (a[1], b[1], v, S) for (a, b), (v, S) in res.items())
        print('  %-6s %s' % (tname, line))
        if tname == 'Y':
            print('         pcor(A,C | B) in Y = %.4f ; pcor(A,C | none) = %.4f' % (pcor(M, 0, 2, [1]), pcor(M, 0, 2, [])))
        if tname == 'L':
            print('         pcor(A,C | B) in L = %.4f' % pcor(M, 0, 2, [1]))
            if g == 0 and SigmaG is None: SigmaG = M.copy()
        if tname == '[L,F]':
            print('         pcor(lA,lC | lB,fA) in [L,F] = %.6f' % pcor(M, 0, 2, [1, 3]))
            ev = np.linalg.eigvalsh(M); print('         smallest eigenvalue of M_[L,F] = %.4g, condition number = %.1f' % (ev[0], ev[-1] / ev[0]))

print('==== Sigma_G (covariance the graph implies)'); print(SigmaG)
# case 1: proportionality of pooled Y covariance, and the factor
mp = model((.9, .9, .9)); MY = pooled(mp, ['yA', 'yB', 'yC'])
print('case 1: M_Y / Sigma_G =\n', MY / SigmaG)
A9 = np.linalg.inv(I - .9 * W); C = A9 @ A9.T
print('mean c_i = tr(C)/n = %.4f ; min c_i %.4f ; max c_i %.4f' % (np.trace(C) / n, C.diagonal().min(), C.diagonal().max()))
print('n_eff = tr(C)^2/tr(C^2) = %.1f' % (np.trace(C) ** 2 / np.trace(C @ C)))
Ct = C / np.sqrt(np.outer(C.diagonal(), C.diagonal()))
print('n_eff (correlation form) = n^2/tr(Ct^2) = %.1f' % (n ** 2 / np.trace(Ct @ Ct)))
# BIC invariance: population Gaussian log-likelihood term over all DAGs on 3 nodes
def resvar(M, j, pa):
    if not pa: return M[j, j]
    pa = list(pa); return M[j, j] - M[j, pa] @ np.linalg.solve(M[np.ix_(pa, pa)], M[pa, j])
def dags3():
    pairs = [(0, 1), (0, 2), (1, 2)]
    for states in itertools.product([0, 1, 2], repeat=3):   # 0 none, 1 a->b, 2 b->a
        E = [];
        for (a, b), s in zip(pairs, states):
            if s == 1: E.append((a, b))
            if s == 2: E.append((b, a))
        # acyclic check
        ok = True
        for perm in [None]:
            import itertools as it
            ok = any(all(o.index(a) < o.index(b) for a, b in E) for o in it.permutations(range(3)))
        if ok: yield E
diffs = []
for E in dags3():
    pa = {j: [a for a, b in E if b == j] for j in range(3)}
    f1 = -0.5 * sum(np.log(resvar(MY, j, pa[j])) for j in range(3))
    f0 = -0.5 * sum(np.log(resvar(SigmaG, j, pa[j])) for j in range(3))
    diffs.append(f1 - f0)
print('case 1: per-row fit difference (Y minus Sigma_G) over all %d DAGs: min %.6f max %.6f ; -(p/2) log cbar = %.6f'
      % (len(diffs), min(diffs), max(diffs), -1.5 * np.log(np.trace(C) / n)))
