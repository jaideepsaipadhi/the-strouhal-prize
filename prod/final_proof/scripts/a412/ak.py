import os, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s2m.py')}
exec(open(os.path.join(here, 'w_s2m.py')).read().split('# probes: interpolate')[0], g)
xf, ef, ns, ne, a, KW, nu, Om = g['xf'], g['ef'], g['ns'], g['ne'], g['a'], g['KW'], g['nu'], g['Om']
X = xf.reshape(ns, ne)[:, 0]; etaW = ef.reshape(ns, ne)[0]; o = np.argsort(etaW)
lam = lambda k: (1 - np.sqrt(1 + 4j * nu * k * Om)) / (2 * nu)
print('kappa_k:', ['%.3e' % (-lam(k).real) for k in range(1, KW + 1)])
for xt in (100, 150, 200, 250):
    i = np.argmin(abs(np.where(np.isfinite(X), X, 1e30) - xt)); x = X[i]
    A = [x * np.sqrt(nu) * np.sqrt(np.trapezoid(abs((a[k] * np.exp(1j * g['Phi'][k])).reshape(ns, ne)[i][o]) ** 2 * np.exp(etaW[o] ** 2 / 8), etaW[o])) for k in range(1, KW + 1)]
    print('x=%6.1f  A_k:' % x, ' '.join('%.3e' % v for v in A))
