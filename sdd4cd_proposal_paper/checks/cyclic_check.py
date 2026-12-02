"""A field-to-local action that closes a cycle across sites: chain A -> B -> C inside a site, and the field part of C
acts on the local part of A (gamma_AC).  Does the joint table [L,F] still separate the local parts of A and C?"""
import itertools, numpy as np
from population_checks import W, I, n, pooled, min_pcor, pcor   # reuses the grid and helpers (prints the main checks first)
def model_cyclic(rho, g, beta=0.8):
    A = [np.linalg.inv(I - r * W) for r in rho]; H = [r * W @ a for r, a in zip(rho, A)]
    # l_A = g H_C l_C + e_A ; l_B = beta l_A + e_B ; l_C = beta l_B + e_C   =>  (I - g beta^2 H_C) l_A = e_A + g H_C (beta e_B + e_C)
    S = I - g * beta**2 * H[2]
    rad = max(abs(np.linalg.eigvals(g * beta**2 * H[2])))
    Si = np.linalg.inv(S)
    lA = [Si, Si @ (g * beta * H[2]), Si @ (g * H[2])]
    lB = [beta * lA[0], beta * lA[1] + I, beta * lA[2]]
    lC = [beta * lB[0], beta * lB[1], beta * lB[2] + I]
    L = {'lA': lA, 'lB': lB, 'lC': lC}; out = dict(L)
    for j, k in zip('ABC', range(3)):
        out['f' + j] = [H[k] @ L['l' + j][m] for m in range(3)]
    return out, rad
for rho, g in (((.5, .5, .5), .8), ((.5, .5, .5), .4), ((.7, .7, .7), .3)):
    mp, rad = model_cyclic(rho, g)
    names = ['lA', 'lB', 'lC', 'fA', 'fB', 'fC']
    M = pooled(mp, names)
    print('rho', rho, 'gamma_AC', g, '| spectral radius of the feedback', round(float(rad), 3))
    for pr in (('lA', 'lC'), ('lA', 'lB'), ('lB', 'lC')):
        v, S = min_pcor(M, names, *pr); print('   [L,F] %s-%s: min|pcor| %.4f given %s' % (pr[0], pr[1], v, S))
    ML = pooled(mp, ['lA', 'lB', 'lC']); v, S = min_pcor(ML, ['lA', 'lB', 'lC'], 'lA', 'lC'); print('   L     lA-lC: min|pcor| %.4f given %s' % (v, S))
