import os, sys, numpy as np
sys.path.insert(0, os.environ['GALDIR'])
import gal_newton as gn, gal_core as gc, gal_fourier as gf
S = '6,10,128,10,G8:2:24:3:48:4,Z8:96'
x, meta = gn.load_checkpoint(sys.argv[1]); C = gc._core_for(S); K, M = C.K, C.M
c, Om = gc.unpack_x(x, S)
L = np.load(sys.argv[2]); P = L['P']; rq = L['rq']; KL, ML = int(L['K']), int(L['ML'])
B = [C.basis.eval(rq, d) for d in range(2)]            # (nq, n)
# lift psi and psi' at rq, cut to |k|<=K, |m|<=M
Pk = np.zeros((2 * K + 1, 2 * M + 1, len(rq), 2), complex)
for d in range(2):
    a = P[d][:, ML - M:ML + M + 1, :]; Pk[K - KL:K + KL + 1, :, :, d] = a
w = np.sqrt(rq)[:, None]
A = np.vstack([w * B[0], 0.5 * w * B[1]]); rhs = np.concatenate([w[:, 0][None, None, :] * Pk[..., 0], 0.5 * w[:, 0][None, None, :] * Pk[..., 1]], axis=2)
sol, *_ = np.linalg.lstsq(A, rhs.reshape(-1, rhs.shape[2]).T, rcond=None)
cl = sol.T.reshape(2 * K + 1, 2 * M + 1, C.basis.n)
print('fit rel resid %.2e' % (np.linalg.norm(A @ sol - rhs.reshape(-1, rhs.shape[2]).T) / np.linalg.norm(rhs)))
y = gc.pack_x(c - cl, Om, S); gn.save_checkpoint(sys.argv[3], np.asarray(y), meta); print('saved')
