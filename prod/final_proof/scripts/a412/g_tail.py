import numpy as np
from scipy.sparse.linalg import svds
Gm = np.load('/tmp/Gm.npy').astype(np.float64); n, KW = np.load('/tmp/Gm_meta.npy'); n = int(n); KW = int(KW)
xf = np.load('/tmp/gridc.npz')['xf']; assert len(xf) == n
xs = np.concatenate([xf, xf] + [np.tile(xf, 4)] * KW)
nz = np.abs(Gm).sum(0) + np.abs(Gm).sum(1) > 0
def n2(M): return svds(M, k=1, return_singular_vectors=False, tol=1e-4)[0]
def balance(G, its=40):
    d = np.ones(G.shape[0])
    for _ in range(its):
        M = G * d[:, None] / d[None, :]; r = np.linalg.norm(M, axis=1); c = np.linalg.norm(M, axis=0)
        d = d * (np.maximum(c, 1e-300) / np.maximum(r, 1e-300)) ** 0.25
    return G * d[:, None] / d[None, :]
m0 = np.zeros(len(xs), bool); m0[:2 * n] = True
S = ~m0 & nz; Mn = m0 & nz
for Xt in (150, 250, 450, 900):
    T = nz & (np.where(np.isfinite(xs), xs, 1e30) >= Xt)
    T0 = T & m0; TS = T & ~m0
    RT = Gm[np.ix_(TS, TS)] + Gm[np.ix_(TS, T0)] @ Gm[np.ix_(T0, TS)]
    print('tail x >= %4d: street dim %5d  reduced map balanced ||R_T|| %.4f' % (Xt, TS.sum(), n2(balance(RT))))
