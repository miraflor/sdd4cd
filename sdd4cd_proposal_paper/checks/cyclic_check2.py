import itertools, numpy as np, contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    from population_checks import W, I, n, pooled, pcor
    from cyclic_check import model_cyclic
names = ['lA', 'lB', 'lC', 'fA', 'fB', 'fC']
for rho, g in (((.5, .5, .5), .8), ((.7, .7, .7), .3), ((.9, .9, .9), .1)):
    mp, rad = model_cyclic(rho, g); M = pooled(mp, names)
    rest = [1, 3, 4, 5]
    vals = sorted((abs(pcor(M, 0, 2, list(S))), [names[k] for k in S]) for s in range(5) for S in itertools.combinations(rest, s))
    print(rho, g, 'radius %.3f' % rad, ['%.2e %s' % (v, S) for v, S in vals[:4]])
