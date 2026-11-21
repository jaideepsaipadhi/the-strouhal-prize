"""461: symmetric Galerkin count of eigenvalues < DELTA of the form
      a(psi) = nu int |Lap psi|^2 - int s(r,th) |grad psi|^2,   b(psi) = int |grad psi|^2
on 1 < r < B (clamped: psi = psi_r = 0 at both circles), s = time-sup of the strain eigenvalue on the converged orbit.
Basis psi = sum_m e^{i m th} sum_j c_{mj} (1-z^2)^2 P_j(z), z in [-1,1] affine to r.  Hermitian generalized eigh.
usage: stokes_gal2d.py B J M [DELTA] [MARGIN]"""
import os, sys, numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
B_, J, M = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
DELTA = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05; MARGIN = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
nu = 0.04; NT = 4 * M + 8; Q = 2 * J + 20
zq, wq = Lg.leggauss(Q); r = 1 + (B_ - 1) * (zq + 1) / 2; jac = (B_ - 1) / 2
# radial basis and derivatives w.r.t. r
P = np.array([Lg.legval(zq, np.eye(J)[j]) for j in range(J)])
dP = np.array([Lg.legval(zq, Lg.legder(np.eye(J)[j])) for j in range(J)])
d2P = np.array([Lg.legval(zq, Lg.legder(np.eye(J)[j], 2)) for j in range(J)])
w2 = (1 - zq ** 2) ** 2; dw2 = -4 * zq * (1 - zq ** 2); d2w2 = -4 + 12 * zq ** 2
phi = w2 * P; phiz = dw2 * P + w2 * dP; phizz = d2w2 * P + 2 * dw2 * dP + w2 * d2P
phr, phrr = phiz / jac, phizz / jac ** 2
W = wq * jac * r                                    # radial measure r dr
# strain field on (r_q, theta)
cache = os.environ.get('CACHEDIR', '/tmp') + '/sgal_%g_%d_%d.npy' % (B_, Q, NT)
th = 2 * np.pi * np.arange(NT) / NT
if os.path.exists(cache): S = np.load(cache)
else:
    os.environ.setdefault('ORB', '/tmp/Lg6/orbit.npz'); os.environ.setdefault('SIZE', '6,10,128,10,G12:7,Z~40:48'); os.environ.setdefault('GAL_WAKELIFT_FINE', '/tmp/lift12p_fine.npz'); os.environ['GAL_R'] = '100'
    g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g); Smp = g['sample_chunked']
    R, T = np.meshgrid(r, th, indexing='ij'); X = (R * np.cos(T)).ravel(); Y = (R * np.sin(T)).ravel(); h = 1e-4
    o = Smp(X, Y, 500); ox = Smp(X + h, Y, 500); oy = Smp(X, Y + h, 500); S = np.zeros(X.size)
    for tt in np.linspace(0, 2 * np.pi, 16, endpoint=False):
        f = lambda oo, i: sum((oo[kk][i] * np.exp(1j * kk * tt)).real for kk in oo)
        u, v = f(o, 2), f(o, 3); ux, vx = (f(ox, 2) - u) / h, (f(ox, 3) - v) / h; uy, vy = (f(oy, 2) - u) / h, (f(oy, 3) - v) / h
        S = np.maximum(S, np.sqrt(ux ** 2 + 0.25 * (uy + vx) ** 2))
    S = S.reshape(len(r), NT); np.save(cache, S)
S = S * MARGIN
if os.environ.get("CONST"): S = np.full_like(S, S.max())
if os.environ.get("RADIAL"): S = np.repeat(S.max(axis=1, keepdims=True), S.shape[1], axis=1)
sh = np.fft.fft(S, axis=1) / NT                     # s_hat[q, n]: s(r_q, th) = sum_n sh[q,n] e^{i n th}
ms = np.arange(-M, M + 1); n = len(ms) * J
Amat = np.zeros((n, n), complex); Bmat = np.zeros((n, n), complex)
for a, m in enumerate(ms):
    Lm = phrr + phr / r - m * m * phi / r ** 2
    blk = slice(a * J, (a + 1) * J)
    Bm = 2 * np.pi * ((phr * W) @ phr.T + m * m * ((phi / r ** 2) * W) @ phi.T)
    Bmat[blk, blk] = Bm; Amat[blk, blk] = nu * 2 * np.pi * (Lm * W) @ Lm.T
for a, m in enumerate(ms):
    for c, mp in enumerate(ms):
        sn = sh[:, (mp - m) % NT]                    # coefficient of e^{i (m'-m) th}: <e^{i m th}, s e^{i m' th}>
        K = 2 * np.pi * ((phr * W * sn) @ phr.T + m * mp * ((phi / r ** 2) * W * sn) @ phi.T)
        Amat[a * J:(a + 1) * J, c * J:(c + 1) * J] -= K
Amat = 0.5 * (Amat + Amat.conj().T)
w = eigh(Amat, Bmat, eigvals_only=True)
for d_ in [float(x) for x in os.environ.get("DLIST","").split()]: print("delta=%g count=%d" % (d_, int(np.sum(w < d_))))
print('B=%g J=%d M=%d margin=%g: #eig < %g = %d   lowest %.4f  (bound -sup s = %.3f)' % (B_, J, M, MARGIN, DELTA, int(np.sum(w < DELTA)), w[0], -S.max()))
