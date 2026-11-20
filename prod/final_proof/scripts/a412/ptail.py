"""Per-element spectral tail of psi_{k,m}(r): Legendre coefficients of degree p-1, p (relative to element max)."""
import os, sys, numpy as np
orb, size = sys.argv[1], sys.argv[2]; os.environ['GAL_R'] = '100'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../gal')
import gal_core as gc
from numpy.polynomial import legendre as L
z = np.load(orb); x = z['x']; c, Om = gc.unpack_x(x, size); C = gc._core_for(size); b = C.basis
p = int(gc.parse_size(size)['p']); K, M = C.K, C.M; c = np.asarray(c)
print('c shape', c.shape, 'p', p, 'Omega', Om)
xg, wg = L.leggauss(3 * p)
for e, (a, bb) in enumerate(b.elems):
    r = (a + bb) / 2 + (bb - a) / 2 * xg; B = b.eval(r, 0)            # (nr, n)
    row = []
    for k in (0, 1, 2, 4):
        f = np.einsum('mj,rj->mr', c[K + k], B)                       # (2M+1, nr)
        A = np.array([L.legfit(xg, f[i].real, 2 * p) + 1j * L.legfit(xg, f[i].imag, 2 * p) for i in range(f.shape[0])])
        top = np.abs(A[:, p - 1:p + 1]).max(); tot = 1.0
        row.append('k%d %.1e' % (k, top / tot))
    print('el %2d [%6.2f,%6.2f]  ' % (e, a, bb) + '  '.join(row))
