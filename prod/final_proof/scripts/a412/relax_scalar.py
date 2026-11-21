"""Vector relaxation u = grad psi in H1_0^2: lambda_k(biharm form) >= lambda_k of (-nu Lap - s) on H1_0(annulus)^2 = scalar spectrum doubled."""
import os, sys, numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
B_, J, M = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); DELTA = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05
nu = 0.04; NT = 4 * M + 8; Q = 2 * J + 20 - 20 + 20
zq, wq = Lg.leggauss(2 * 50 + 20); Q = len(zq); r = 1 + (B_ - 1) * (zq + 1) / 2; jac = (B_ - 1) / 2
P = np.array([Lg.legval(zq, np.eye(J)[j]) for j in range(J)]); dP = np.array([Lg.legval(zq, Lg.legder(np.eye(J)[j])) for j in range(J)])
phi = (1 - zq**2) * P; phr = (-2 * zq * P + (1 - zq**2) * dP) / jac; W = wq * jac * r
S = np.load(os.environ.get('CACHEDIR', '/tmp') + '/sgal_%g_%d_%d.npy' % (B_, Q, NT))
sh = np.fft.fft(S, axis=1) / NT; ms = np.arange(-M, M + 1); n = len(ms) * J
A = np.zeros((n, n), complex); Bm = np.zeros((n, n), complex)
for a, m in enumerate(ms):
    bl = slice(a * J, (a + 1) * J); Bm[bl, bl] = 2 * np.pi * (phi * W) @ phi.T
    A[bl, bl] = nu * 2 * np.pi * ((phr * W) @ phr.T + m * m * ((phi / r**2) * W) @ phi.T)
    for c, mp in enumerate(ms):
        A[bl, c * J:(c + 1) * J] -= 2 * np.pi * ((phi * W * sh[:, (mp - m) % NT]) @ phi.T)
w = eigh(0.5 * (A + A.conj().T), Bm, eigvals_only=True)
print('scalar relax: #<%g = %d  -> vector-relaxed count %d ; lowest %.4f' % (DELTA, np.sum(w < DELTA), 2 * np.sum(w < DELTA), w[0]))
