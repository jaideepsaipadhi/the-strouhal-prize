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
GSS = Gm[np.ix_(S, S)]; GS0 = Gm[np.ix_(S, Mn)]; G0S = Gm[np.ix_(Mn, S)]
R = GSS + GS0 @ G0S
print('reduced street map R = GSS + GS0 G0S: rho %.4f' % max(abs(np.linalg.eigvals(R))) if R.shape[0] < 9000 else '')
Rb = balance(R); r1 = n2(Rb); r2 = n2(Rb @ Rb); print('balanced ||R|| %.4f  ||R^2||^(1/2) %.4f' % (r1, np.sqrt(r2)))
print('GSS alone: balanced ||GSS|| %.4f ; mean-loop alone ||GS0 G0S|| %.4f' % (n2(balance(GSS)), n2(balance(GS0 @ G0S))))
for Xt in (150, 250, 450, 900):
    T = nz & (np.where(np.isfinite(xs), xs, 1e30) >= Xt)
    GT = Gm[np.ix_(T, T)]
    print('tail x >= %4d: dim %5d  balanced one-step ||G_T|| %.4f' % (Xt, T.sum(), n2(balance(GT))))
