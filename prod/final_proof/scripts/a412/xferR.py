import os, sys, numpy as np
G = os.environ['GALDIR']; sys.path.insert(0, G); sys.path.insert(0, os.path.join(G, '..', 'a412'))
import gal_newton as gn, gal_core as gc
from liftlib import Lift
S1 = '6,10,128,10,G8:2:24:3:48:4,Z8.0:96'; S2 = '6,10,128,10,G8:2:24:3:48:4,Z8:96'
gc.RDOM = 100.0; x, meta = gn.load_checkpoint('/tmp/Ls5/orbit.npz'); C1 = gc._core_for(S1); c1, Om = gc.unpack_x(x, S1); K, M = C1.K, C1.M
C1basis = C1.basis; gc.RDOM = float(sys.argv[1]); gc._CACHE.clear(); C2 = gc._core_for(S2); b2 = C2.basis
print('dst elems', len(b2.elems), b2.elems[-1], 'n', b2.n, flush=True)
xg, wg = np.polynomial.legendre.leggauss(16); rs = []; ws = []
for a, b in b2.elems:
    rs.append(a + (xg + 1) / 2 * (b - a)); ws.append(wg * (b - a) / 2)
rs = np.concatenate(rs); ws = np.concatenate(ws)
Lf = Lift('/tmp/lift12p_fine_m128.npz').fields(rs)            # (4, 2KW+1, 2ML+1, nr)
KW, ML = (Lf.shape[1] - 1) // 2, (Lf.shape[2] - 1) // 2
rows = []; rhs = []
for d in range(3):
    P = np.tensordot(c1, C1basis.eval(rs, d), axes=([2], [1]))     # (2K+1, 2M+1, nr)
    P[K - KW:K + KW + 1, M - ML:M + ML + 1] += Lf[d]
    B = b2.eval(rs, d)                                              # (nr, n)
    sw = np.sqrt(ws * rs)[:, None] * (1.0 if d == 0 else 0.3 ** d)
    rows.append(sw * B); rhs.append(sw[:, 0][None, None, :] * P)
A = np.vstack(rows); Rhs = np.concatenate(rhs, axis=2)              # (2K+1,2M+1, 3nr)
sol, *_ = np.linalg.lstsq(A, Rhs.reshape(-1, Rhs.shape[2]).T, rcond=None)
c2 = sol.T.reshape(2 * K + 1, 2 * M + 1, b2.n)
fit = A @ sol; print('rel fit residual %.2e' % (np.linalg.norm(fit - Rhs.reshape(-1, Rhs.shape[2]).T) / np.linalg.norm(Rhs)), flush=True)
y = gc.pack_x(c2, Om, S2)
m2 = dict(meta); m2['R'] = float(sys.argv[1]); sz = gc.parse_size(S2, _env_default=False); sz['spec'] = S2; m2['size'] = sz
gn.save_checkpoint(sys.argv[2], np.asarray(y), m2); print('saved', len(y))
