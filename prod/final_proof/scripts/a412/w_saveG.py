"""423b: explicit G on a coarse W grid; rho(G), rho(|G|) (= best weighted-sup one-step gain, Perron vector weights)."""
import os, sys, numpy as np, scipy.sparse.linalg as spl
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, 'w_lin.py')).read().split("Gop = spl.LinearOperator")[0]
g = {'__file__': os.path.join(here, 'w_lin.py')}; exec(src, g)
Ntot, apply_G = g['Ntot'], g['apply_G']
print('Ntot', Ntot, flush=True)
Gm = np.zeros((Ntot, Ntot), np.float32)
e = np.zeros(Ntot)
for j in range(Ntot):
    e[j] = 1.0; Gm[:, j] = apply_G(e); e[j] = 0.0
np.save('/tmp/Gm.npy', Gm); np.save('/tmp/Gm_meta.npy', np.array([g['n'], g['KW']]))
nz = np.abs(Gm).sum(0) > 0
print('nonzero columns', nz.sum(), flush=True)
from scipy.sparse.linalg import eigs
ev = [0] if True else np.linalg.eigvals(Gm[np.ix_(nz, nz)].astype(np.float64)) if nz.sum() < 9000 else eigs(Gm.astype(np.float64), k=3, return_eigenvectors=False)
print('rho(G) = %.4f' % abs(ev).max())
import sys; sys.exit(0)
Ab = np.abs(Gm[np.ix_(nz, nz)]).astype(np.float64)
v = np.ones(Ab.shape[0])
for it in range(3000):
    w = Ab @ v; lam = w.max() / v.max(); v = w / w.max()
w = Ab @ v; print('rho(|G|) (power) ~ %.4f   bracket [%.4f, %.4f]' % (lam, (w / v)[v > 1e-12].min(), (w / v)[v > 1e-12].max()))
np.save('/tmp/perron_v.npy', v)
