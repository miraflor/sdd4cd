"""Exact pooled partial correlations for the ring example of the draft derivations.
Chain 1 -> 2 -> 3, beta = 1, unit shock variances, rho_j = 0.6, each site gives weight 1/2 to each of its two neighbours.
gamma_21, gamma_32: field part of the parent acting on the local part of the child (0 = condition holds on that edge;
1 = theta = 0, the parent acts only at the same site)."""
import itertools, numpy as np
m = 400
W = np.zeros((m, m))
for i in range(m):
    W[i, (i - 1) % m] = W[i, (i + 1) % m] = 0.5
I = np.eye(m)
def parts(g21, g32, rho=(.6, .6, .6), beta=1.0):
    Phi = [np.linalg.inv(I - r * W) for r in rho]; H = [r * W @ P for r, P in zip(rho, Phi)]
    Z = np.zeros((m, m))
    l1 = [I, Z, Z]; f1 = [H[0] @ x for x in l1]
    l2 = [beta * a + g21 * b for a, b in zip(l1, f1)]; l2[1] = l2[1] + I; f2 = [H[1] @ x for x in l2]
    l3 = [beta * a + g32 * b for a, b in zip(l2, f2)]; l3[2] = l3[2] + I
    y = [[Phi[k] @ x for x in lk] for k, lk in enumerate((l1, l2, l3))]
    return {'l': (l1, l2, l3), 'y': y}
def pooled(cols):
    p = len(cols); M = np.zeros((p, p))
    for a in range(p):
        for b in range(p):
            M[a, b] = sum(np.sum(cols[a][s] * cols[b][s]) for s in range(3)) / m
    return M
def pcor13(M):
    K = np.linalg.inv(M); return -K[0, 2] / np.sqrt(K[0, 0] * K[2, 2])
for name, g in (('condition holds', (0, 0)), ('fails on 2->3 only', (0, 1)), ('fails on 1->2 only', (1, 0)), ('fails on both edges', (1, 1))):
    P = parts(*g)
    print('%-22s pcor(1,3 | 2): local parts %+.3f   original columns %+.3f' % (name, pcor13(pooled(list(P['l']))), pcor13(pooled(P['y']))))
