import numpy as np, gc
from scipy.sparse.linalg import svds
Gm = np.load('/tmp/Gm.npy', mmap_mode='r'); n, KW = [int(v) for v in np.load('/tmp/Gm_meta.npy')]
xf = np.load('/tmp/gridc.npz')['xf']; xs = np.concatenate([xf, xf] + [np.tile(xf, 4)] * KW)
nz = (np.abs(Gm).sum(0) + np.abs(Gm).sum(1)) > 0
m0 = np.zeros(len(xs), bool); m0[:2 * n] = True; S = ~m0 & nz; Mn = m0 & nz
R = np.asarray(Gm[np.ix_(S, S)], np.float64) + np.asarray(Gm[np.ix_(S, Mn)], np.float64) @ np.asarray(Gm[np.ix_(Mn, S)], np.float64)
del Gm; gc.collect()
np.save('/tmp/Rred.npy', R.astype(np.float32)); np.save('/tmp/Rred_x.npy', xs[S])
Ab = np.abs(R); v = np.ones(R.shape[0])
for it in range(2000):
    w = Ab @ v; lam = w.max() / v.max(); v = w / w.max()
print('rho(|R|) = %.4f  (Perron majorant of the mean-eliminated street map)' % lam)
ev = np.linalg.eigvals(R); print('rho(R) = %.4f' % abs(ev).max())
