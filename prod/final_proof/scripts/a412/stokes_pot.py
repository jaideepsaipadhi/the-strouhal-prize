"""Count eigenvalues mu < DELTA of nu*Stokes - s_rad(r) on the annulus 1<r<b (Dirichlet, divergence-free), via the stream
function: nu int|Lap psi|^2 - int s |grad psi|^2 = mu int |grad psi|^2.  s_rad = time/angle sup of strain (radial majorant).
Collocation strong form: nu L^2 psi + div(s grad psi) = -mu L psi... (sign: -div(s grad) is the potential's form)."""
import sys, numpy as np
from scipy.linalg import eig
b, DELTA, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); nu = 0.04
tab = np.load('/tmp/srad.npy'); margin = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
def cheb(n):
    x = np.cos(np.pi * np.arange(n + 1) / n); c = np.r_[2, np.ones(n - 1), 2] * (-1) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; dX = X - X.T; D = np.outer(c, 1 / c) / (dX + np.eye(n + 1)); D -= np.diag(D.sum(1)); return D, x
D, x = cheb(N); r = 1 + (b - 1) * (x + 1) / 2; D = D * 2 / (b - 1); D2 = D @ D
s = margin * np.interp(r, tab[:, 0], tab[:, 1]); sr = D @ s
tot = 0
for m in range(0, 300):
    Ri = np.diag(1 / r); L = D2 + Ri @ D - m * m * Ri @ Ri
    # div(s grad psi) for mode m: (1/r)(r s psi_r)_r - s m^2/r^2 psi = s L psi + s_r psi_r
    G = np.diag(s) @ L + np.diag(sr) @ D
    A = nu * (L @ L) + G; B = -L             # nu L^2 psi + div(s grad psi) = mu (-L psi)
    for i, row in ((0, np.eye(N + 1)[0]), (N, np.eye(N + 1)[N]), (1, D[0]), (N - 1, D[N])):
        A[i] = row; B[i] = 0
    w = eig(A, B, right=False); w = w[np.isfinite(w)].real
    k = int(np.sum(w < DELTA)); tot += k * (1 if m == 0 else 2)
    if m > 3 and k == 0: break
print('b=%g delta=%g margin=%g: #eig(nu Stokes - s) < delta = %d (m up to %d)' % (b, DELTA, margin, tot, m))
