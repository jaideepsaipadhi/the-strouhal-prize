"""(S-a) energy lemma check: weighted-L2 inverse norm of the local street operator L1 = ikOm + u.grad_k - nu Lap_k (Dirichlet inflow/lateral)
about the computed mean, vs the energy bound 1/c(sigma), c = sigma*u_min/2 - nu*sigma^2/2."""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s2m.py')}
exec(open(os.path.join(here, 'w_s2m.py')).read().split('# probes: interpolate')[0], g)
exec(open(os.path.join(here, 'ga_from_w.py')).read().split('D = np.load')[0], g)
n, dg, Dx, Dy, B, eps, ix, phi, Wv, nu, Om = [g[k] for k in ('n', 'dg', 'Dx', 'Dy', 'B', 'eps', 'ix', 'phi', 'Wv', 'nu', 'Om')]
street, inS, xf, ef = g['street'], g['inS'], g['xf'], g['ef']
u0 = 1 + eps * (B @ phi); v0 = -(Dx @ phi)
XT = float(os.environ.get('XT', 100)); act = inS & (xf >= XT)
print('u_min over street interior x >= %g: %.4f' % (XT, u0[act].min()))
# quadrature weights dA (as couple.py)
ccw = g['ccw']; s1, first, last, XE, LL, NE, EM = g['s1'], g['first'], g['last'], g['XE'], g['LL'], g['NE'], g['EM']
ns, ne = len(s1), NE + 1; ws = np.zeros(ns)
for d in range(len(XE) - 1):
    idx = np.arange(first[d], last[d] + 1); ws[idx] += ccw(len(idx) - 1) * (s1[idx[-1]] - s1[idx[0]]) / 2
we = ccw(NE) * EM; Xs = np.where(np.isfinite(xf), xf, 1.0).reshape(ns, ne)
dA = ((ws[:, None] * Xs) * (we[None, :] * np.sqrt(nu * Xs))).ravel()
k = 1
om0 = ix * Wv; w0x, w0y = Dx @ om0, Dy @ om0
lu, scl, _, rowsk = g['street_system'](k, u0, v0, w0x, w0y)
iLs, iRs = g['iLs'], g['iRs']
act = act & ~np.isin(np.arange(n), np.r_[iLs, iRs])
class LUa:
    def solve(self, z, trans='N'):
        r = np.zeros(2 * n, complex); r[n:] = z
        if trans == 'N': return lu.solve(scl * r)[n:]
        y = lu.solve(r, trans='H'); return (scl * y)[n:]
ai = np.where(act & (dA > 0))[0]
for sigma in (0.0, 0.01, 0.02, 0.04, 0.08):
    w = np.sqrt(dA[ai] * np.exp(-sigma * (xf[ai] - XT)))
    def mv(v):
        z = np.zeros(n, complex); z[ai] = v / w; return (LUa().solve(z)[ai]) * w
    def rmv(v):
        z = np.zeros(n, complex); z[ai] = v * w; return (LUa().solve(z, trans='H')[ai]) / w
    Op = spl.LinearOperator((len(ai), len(ai)), matvec=mv, rmatvec=rmv, dtype=complex)
    v = np.random.default_rng(1).standard_normal(len(ai)) + 0j
    for it in range(200):
        v2 = rmv(mv(v)); s = np.sqrt(np.linalg.norm(v2) / np.linalg.norm(v)); v = v2 / np.linalg.norm(v2)
    c = sigma * u0[act].min() / 2 - nu * sigma ** 2 / 2
    print('sigma %.3f: ||L1^-1||_w = %.3f   energy bound 1/c = %s' % (sigma, s, ('%.1f' % (1 / c)) if c > 0 else 'none'))
