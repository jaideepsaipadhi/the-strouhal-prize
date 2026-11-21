"""C_emb for the wall shear: |d_r u_theta(1)|_{L2(wall)} <= C_emb |A_S^{s} f|, s = 7/8 (3/4 is borderline: the sum diverges).
Proxy domain 1 < r < RB (Dirichlet both ends).  Per angular mode m: C_m^2 = 2 pi sum_j tau_j^2 / lam_j^{2s}, with e_j
normalised in the velocity L2 norm, tau_j = wall shear of e_j.  Stream function psi: u_theta = -psi_r, wall shear = -psi_rr(1)."""
import sys, numpy as np
from scipy.linalg import eig
RB, N, s = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 0.875
def cheb(n):
    x = np.cos(np.pi * np.arange(n + 1) / n); c = np.r_[2, np.ones(n - 1), 2] * (-1) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; dX = X - X.T; D = np.outer(c, 1 / c) / (dX + np.eye(n + 1)); D -= np.diag(D.sum(1)); return D, x
Dc, x = cheb(N)
# map r in [1, RB] clustered at the wall: r = 1 + (RB-1) (1 - cos(pi (t+1)/4))... use algebraic map r = 1 + a (1+x)/(1-x+2a/(RB-1)) is messy; use simple affine + high N
r = 1 + (RB - 1) * (x + 1) / 2; D = Dc * 2 / (RB - 1); D2 = D @ D
w = np.zeros(N + 1)            # Clenshaw-Curtis-ish weights via integrating Chebyshev: use trapezoid on cos grid
th = np.pi * np.arange(N + 1) / N; wq = np.zeros(N + 1)
for k in range(N + 1):
    v = np.cos(k * th) * (2 - (k in (0, N))) / N
    wq += 0 if False else 0
from numpy.polynomial import chebyshev as C
# exact CC weights
V = np.cos(np.outer(np.arange(N + 1), th)); mom = np.array([0 if k % 2 else 2 / (1 - k * k) for k in range(N + 1)])
wq = np.linalg.solve(V, mom) * (RB - 1) / 2
for m in range(0, 6):
    Ri = np.diag(1 / r); L = D2 + Ri @ D - m * m * Ri @ Ri
    A = L @ L; B = -L.copy()
    for i, row in ((0, np.eye(N + 1)[0]), (N, np.eye(N + 1)[N]), (1, D[0]), (N - 1, D[N])):
        A[i] = row; B[i] = 0
    lam, V_ = eig(A, B); ok = np.isfinite(lam) & (lam.real > 1e-8); lam, V_ = lam[ok].real, V_[:, ok].real
    acc = 0.0
    for j in np.argsort(lam):
        p = V_[:, j]; pr = D @ p; pt = m * p / r
        n2 = 2 * np.pi * np.sum(wq * r * (pr ** 2 + (pt ** 2 if m else 0)))      # velocity L2 norm^2 (mode m, one sign)
        tau = (D2 @ p)[N] if r[N] < r[0] else (D2 @ p)[np.argmin(r)]
        acc += 2 * np.pi * tau ** 2 / n2 / lam[j] ** (2 * s)
    print('m=%d  C_m = %.4f   (modes %d, lam_max %.1f)' % (m, np.sqrt(acc), len(lam), lam.max()))
