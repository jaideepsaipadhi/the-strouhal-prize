"""c_J at Re 50 from the W street: k=2 self-forcing J = u_1.grad_1 omega_1 vs modulus sup|u_1| * |grad omega_1|, per x-column."""
import os, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s2m.py')}
exec(open(os.path.join(here, 'w_s2m.py')).read().split('# probes: interpolate')[0], g)
f = g['street_fields'](g['a'], g['ps'], {k: g['sysk'][k][2] for k in g['sysk']})
xf, ef, ns, ne = g['xf'], g['ef'], g['ns'], g['ne']
a1, u1, v1, ax1, ay1 = f[1]
J = u1 * ax1 + v1 * ay1
X = xf.reshape(ns, ne)[:, 0]; eta = ef.reshape(ns, ne)[0]
rho = np.exp(eta ** 2 / 8)
for xt in (100, 130, 150, 170, 200, 250, 300):
    i = np.argmin(abs(np.where(np.isfinite(X), X, 1e30) - xt)); sl = slice(i * ne, (i + 1) * ne)
    um = np.sqrt(abs(u1[sl]) ** 2 + abs(v1[sl]) ** 2).max(); gw = np.sqrt(abs(ax1[sl]) ** 2 + abs(ay1[sl]) ** 2)
    Hn = lambda q: np.sqrt(np.sum(abs(q) ** 2 * rho))
    print('x=%6.1f  sup|J|/(sup|u1| sup|grad w1|) = %.3f   ||J||_H/(sup|u1| ||grad w1||_H) = %.3f' % (X[i], abs(J[sl]).max() / (um * gw.max()), Hn(J[sl]) / (um * Hn(gw))))
