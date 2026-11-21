"""Feasibility of the monotone s-homotopy s_tau = sbar - tau (sbar - s) for -nu Lap - s_tau (Dirichlet annulus),
sbar(r) = max_theta s (separable base, exact per-m Sturm counts).  Step k->k+1 at index N is OK iff
lambda_{N+1}(tau_k) > Ritz_N(tau_{k+1}) with a rho in between; we track the largest usable N and the final rho."""
import os, sys, numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
B_, J, M = 14., 40, 36; DELTA = 0.05; nu = 0.04; NT = 4 * M + 8
zq, wq = Lg.leggauss(120); r = 1 + (B_ - 1) * (zq + 1) / 2; jac = (B_ - 1) / 2
P = np.array([Lg.legval(zq, np.eye(J)[j]) for j in range(J)]); dP = np.array([Lg.legval(zq, Lg.legder(np.eye(J)[j])) for j in range(J)])
phi = (1 - zq**2) * P; phr = (-2 * zq * P + (1 - zq**2) * dP) / jac; W = wq * jac * r
S = np.load('/tmp/certrun/sgal_14_120_152.npy'); Sb = np.repeat(S.max(1, keepdims=True), NT, 1)
ms = np.arange(-M, M + 1); n = len(ms) * J
def spec(Sf, NE=400):
    sh = np.fft.fft(Sf, axis=1) / NT; A = np.zeros((n, n), complex); Bm = np.zeros((n, n), complex)
    for a, m in enumerate(ms):
        bl = slice(a * J, (a + 1) * J); Bm[bl, bl] = 2 * np.pi * (phi * W) @ phi.T
        A[bl, bl] = nu * 2 * np.pi * ((phr * W) @ phr.T + m * m * ((phi / r**2) * W) @ phi.T)
        for c, mp in enumerate(ms): A[bl, c * J:(c + 1) * J] -= 2 * np.pi * ((phi * W * sh[:, (mp - m) % NT]) @ phi.T)
    return eigh(0.5 * (A + A.conj().T), Bm, eigvals_only=True, subset_by_index=[0, 1199])
taus = [float(x) for x in sys.argv[1:]] if len(sys.argv) > 1 else list(np.linspace(0, 1, 11))
L = [spec(Sb - t * (Sb - S)) for t in taus]
for k, t in enumerate(taus): print('tau=%.3f  #<delta=%d' % (t, np.sum(L[k] < DELTA)))

Nk = 1199
for k in range(len(taus) - 1):
    lo, hi = L[k], L[k + 1]
    ok = [N for N in range(1, Nk) if lo[N] > hi[N - 1] + 1e-3]
    if not ok: print('step %d: FAIL' % k); break
    Nk = max(ok); print('step %.3f->%.3f: N=%d rho in (%.4f, %.4f]' % (taus[k], taus[k+1], Nk, hi[Nk-1], lo[Nk]))
fin = L[-1]; okf = [N for N in range(1, Nk + 1) if fin[N] >= DELTA]
print('final usable: lower bounds on first %d; count bound = #<delta among them = %d' % (Nk, np.sum(fin[:Nk] < DELTA)))
