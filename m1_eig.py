"""Diagnose the smallest singular value of the coupled Jacobian: nearest eigenvalues of DF (shift-invert at 0 and at
±iΩ... ) and where the corresponding eigenvector lives (radius / harmonic). Reuses the m1_coupled.py construction."""
import numpy as np, sys, scipy.sparse.linalg as spla
src = open('/root/cyl/m1_coupled.py').read().split("Dfull = DF(2 * K)")[0]
sys.argv = ['x'] + sys.argv[1:4]
exec(src)
D = DF(2 * K); lu = spla.splu(D); dim = D.shape[0]
op = spla.LinearOperator((dim, dim), matvec=lambda y: lu.solve(np.ravel(y).astype(complex)), dtype=complex)
vals, vecs = spla.eigs(op, k=8, which='LM', tol=1e-6)
lam = 1 / vals; o = np.argsort(abs(lam)); lam, vecs = lam[o], vecs[:, o]
print('smallest |eigenvalues| of bordered DF:', np.round(lam, 7))
per = 2 * M
for i in range(4):
    v = vecs[:-1, i].reshape(nk, 2, nr, nt); wpart = np.abs(v[:, 0])        # (k, r, θ)
    ek = np.sqrt((wpart ** 2).sum(axis=(1, 2))); er = np.sqrt((wpart ** 2).sum(axis=(0, 2)))
    rpk = d.r[np.argmax(er)]; rmean = (d.r * er ** 2).sum() / (er ** 2).sum()
    print(f'eig {lam[i]:.3e}: harmonic weights {np.round(ek / ek.max(), 3)}; r_peak {rpk:.1f}, r_mean {rmean:.1f}, '
          f'fraction in sponge r>24: {((er[d.r > 24]) ** 2).sum() / (er ** 2).sum():.3f}, Ω-component {abs(vecs[-1, i]):.2e}')
