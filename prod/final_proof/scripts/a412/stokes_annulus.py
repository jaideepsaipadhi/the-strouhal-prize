"""Count Dirichlet Stokes eigenvalues below LAM on the annulus 1 < r < b (stream function: Delta^2 psi = -lam Delta psi,
psi = psi_r = 0 on both circles), per angular mode m, Chebyshev collocation in r."""
import sys, numpy as np
from scipy.linalg import eig
b, LAM, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 60
def cheb(n):
    x = np.cos(np.pi * np.arange(n + 1) / n); c = np.r_[2, np.ones(n - 1), 2] * (-1) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; dX = X - X.T; D = np.outer(c, 1 / c) / (dX + np.eye(n + 1)); D -= np.diag(D.sum(1)); return D, x
D, x = cheb(N); r = 1 + (b - 1) * (x + 1) / 2; D = D * 2 / (b - 1); D2 = D @ D
tot = 0; per = []
for m in range(0, 400):
    R = np.diag(1 / r); L = D2 + R @ D - m * m * R @ R                       # Laplacian on mode m
    A = L @ L; B = -L
    # clamp: psi = 0 and psi_r = 0 at both ends -> replace rows 0, N (psi) and 1, N-1 (psi_r)
    for i, row in ((0, np.eye(N + 1)[0]), (N, np.eye(N + 1)[N]), (1, D[0]), (N - 1, D[N])):
        A[i] = row; B[i] = 0
    w = eig(A, B, right=False); w = w[np.isfinite(w)].real; w = w[(w > 0)]
    k = int(np.sum(w < LAM)); c = k * (1 if m == 0 else 2); per.append(c); tot += c
    if m > 5 and k == 0: break
print('b=%g LAM=%g: count = %d (modes up to m=%d); Weyl %.0f; lowest eig m=0 %.4f' % (b, LAM, tot, m, LAM * np.pi * (b * b - 1) / (4 * np.pi), 0))
