"""Count eigenvalues < DELTA of nu*Stokes - s(r,theta) on 1<r<b (clamped stream function), s = time-sup of the strain
eigenvalue at each point (ANGLE-DEPENDENT majorant).  Collocation: Chebyshev in r x Fourier in theta.
Strong form: nu Lap^2 psi + div(s grad psi) = mu (-Lap psi)."""
import os, sys, numpy as np
from scipy.linalg import eig
b, NR, NT, DELTA = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); nu = 0.04
def cheb(n):
    x = np.cos(np.pi * np.arange(n + 1) / n); c = np.r_[2, np.ones(n - 1), 2] * (-1) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; dX = X - X.T; D = np.outer(c, 1 / c) / (dX + np.eye(n + 1)); D -= np.diag(D.sum(1)); return D, x
Dc, x = cheb(NR)
# wall-clustered map r = 1 + (b-1) * (1 - cos)/... : use r = 1 + (b-1) * ((x+1)/2)^2  (clusters at r = 1)
z = (x + 1) / 2; r = 1 + (b - 1) * z ** 2; dz = 1 / (2 * (b - 1) * np.maximum(z, 1e-12)); 
# avoid singular map at z=0 by using affine-quadratic blend
r = 1 + (b - 1) * (0.3 * z + 0.7 * z ** 2); drdz = (b - 1) * (0.3 + 1.4 * z)
Dr = np.diag(1 / drdz) @ (2 * Dc)
th = 2 * np.pi * np.arange(NT) / NT; k = np.fft.fftfreq(NT, 1 / NT)
Dt = np.real(np.fft.ifft(1j * k[:, None] * np.fft.fft(np.eye(NT), axis=0), axis=0))
Ir, It = np.eye(NR + 1), np.eye(NT)
DR = np.kron(Dr, It); DT = np.kron(Ir, Dt); Rinv = np.kron(np.diag(1 / r), It)
LAP = DR @ DR + Rinv @ DR + Rinv @ Rinv @ (DT @ DT)
# strain field s(r,theta): sample the orbit (env ORB etc.) or load cache
cache = '/tmp/s2d_%g_%d_%d.npy' % (b, NR, NT)
if os.path.exists(cache): S = np.load(cache)
else:
    os.environ.update(GAL_R='100', ORB='/tmp/Lg6/orbit.npz', SIZE='6,10,128,10,G12:7,Z~40:48', GAL_WAKELIFT_FINE='/tmp/lift12p_fine.npz')
    g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g); Smp = g['sample_chunked']
    R, T = np.meshgrid(r, th, indexing='ij'); X = (R * np.cos(T)).ravel(); Y = (R * np.sin(T)).ravel(); h = 1e-4
    o = Smp(X, Y, 500); ox = Smp(X + h, Y, 500); oy = Smp(X, Y + h, 500); S = np.zeros(X.size)
    for tt in np.linspace(0, 2 * np.pi, 16, endpoint=False):
        f = lambda oo, i: sum((oo[kk][i] * np.exp(1j * kk * tt)).real for kk in oo)
        u, v = f(o, 2), f(o, 3); ux, vx = (f(ox, 2) - u) / h, (f(ox, 3) - v) / h; uy, vy = (f(oy, 2) - u) / h, (f(oy, 3) - v) / h
        S = np.maximum(S, np.sqrt(ux ** 2 + 0.25 * (uy + vx) ** 2))
    np.save(cache, S)
s = S.ravel() * float(os.environ.get('MARGIN', 1.0))
G = np.diag(s) @ LAP + np.diag(DR @ s) @ DR + np.diag(Rinv @ Rinv @ (DT @ s)) @ DT      # div(s grad psi)
A = nu * LAP @ LAP + G; B = -LAP.copy()
n = NT
for rows, op in ((range(0, n), None), (range(NR * n, (NR + 1) * n), None), (range(n, 2 * n), 'd0'), (range((NR - 1) * n, NR * n), 'dN')):
    for jj, i in enumerate(rows):
        A[i] = 0; B[i] = 0
        if op is None: A[i, i] = 1
        elif op == 'd0': A[i] = DR[jj]
        else: A[i] = DR[NR * n + jj]
w = eig(A, B, right=False); w = w[np.isfinite(w)]
wr = w.real[(np.abs(w.imag) < 1e-6 * (1 + abs(w.real))) & (np.abs(w.real) < 1e4)]
print('b=%g NR=%d NT=%d margin=%s: #eig < %g = %d ; lowest %s' % (b, NR, NT, os.environ.get('MARGIN', '1'), DELTA, np.sum(wr < DELTA), np.round(np.sort(wr)[:3], 4)))
