"""Rigorous-route near-field count (doc 463).  Split psi = psi_H + psi_T, H = {|m|<=M, buckling index k<=K_m}.
Young: a - delta b >= [nu|Lap|^2 - (1+eps)<s grad,grad> - delta|grad|^2](psi_H) + [same with (1+1/eps) sbar(r)](psi_T).
Tail: per-m 1D checks (K_m chosen here so tail form >= 0, incl. all |m|>M).  Head: 2D dense, count eig < delta.
usage: head_buck.py EPS [J1]"""
import os, numpy as np, sys
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
EPS = float(sys.argv[1]); J1 = int(sys.argv[2]) if len(sys.argv) > 2 else 160
B_, nu, DELTA = 14., 0.04, 0.05; c = 1 + 1 / EPS
zq, wq = Lg.leggauss(J1 + 60); Q = len(zq); r = 1 + (B_ - 1) * (zq + 1) / 2; jac = (B_ - 1) / 2
V = Lg.legvander(zq, J1 - 1).T; D1 = np.array([Lg.legval(zq, Lg.legder(np.eye(J1)[j])) for j in range(J1)]); D2 = np.array([Lg.legval(zq, Lg.legder(np.eye(J1)[j], 2)) for j in range(J1)])
w2 = (1 - zq**2)**2; dw2 = -4*zq*(1 - zq**2); d2w2 = -4 + 12*zq**2
phi = w2*V; phr = (dw2*V + w2*D1)/jac; phrr = (d2w2*V + 2*dw2*D1 + w2*D2)/jac**2; W = wq*jac*r
# strain on (zq, theta) grid
MMAX = int(os.environ.get("MMAX", 80)); NT = 4 * MMAX + 8; cache = os.environ.get('CACHEDIR', '/tmp') + '/sgal_%g_%d_%d.npy' % (B_, Q, NT)
if not os.path.exists(cache):
    os.environ.setdefault('ORB', '/tmp/Lg6/orbit.npz'); os.environ.setdefault('SIZE', '6,10,128,10,G12:7,Z~40:48'); os.environ.setdefault('GAL_WAKELIFT_FINE', '/tmp/lift12p_fine.npz'); os.environ['GAL_R'] = '100'
    g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g); Smp = g['sample_chunked']
    th = 2*np.pi*np.arange(NT)/NT; R, T = np.meshgrid(r, th, indexing='ij'); X = (R*np.cos(T)).ravel(); Y = (R*np.sin(T)).ravel(); h = 1e-4
    o = Smp(X, Y, 500); ox = Smp(X + h, Y, 500); oy = Smp(X, Y + h, 500); S = np.zeros(X.size)
    for tt in np.linspace(0, 2*np.pi, 16, endpoint=False):
        f = lambda oo, i: sum((oo[kk][i]*np.exp(1j*kk*tt)).real for kk in oo)
        u, v = f(o, 2), f(o, 3); ux, vx = (f(ox, 2) - u)/h, (f(ox, 3) - v)/h; uy, vy = (f(oy, 2) - u)/h, (f(oy, 3) - v)/h
        S = np.maximum(S, np.sqrt(ux**2 + 0.25*(uy + vx)**2))
    S = S.reshape(Q, NT); np.save(cache, S)
S = np.load(cache); sb = S.max(1) * 1.02
heads = {}; m = 0
while True:
    L = phrr + phr/r - m*m*phi/r**2
    G = (phr*W)@phr.T + m*m*((phi/r**2)*W)@phi.T; H = (L*W)@L.T; Gs = (phr*W*sb)@phr.T + m*m*((phi/r**2)*W*sb)@phi.T
    mu, U = eigh(H, G); T = U.T @ (nu*H - c*Gs - DELTA*G) @ U
    K = next(K for K in range(J1) if np.linalg.eigvalsh(T[K:, K:])[0] >= 0)
    if K == 0: break
    heads[m] = U[:, :K]; m += 1
M = m - 1; print('eps=%g: tail coercive for |m| > %d ; head dims K_m (m=0..M): %s' % (EPS, M, [heads[k].shape[1] for k in range(0, M + 1, 5)]), flush=True)
ms = list(range(-M, M + 1)); sizes = [heads[abs(k)].shape[1] for k in ms]; off = np.concatenate([[0], np.cumsum(sizes)]); n = off[-1]
sh = np.fft.fft(S * (1 + EPS), axis=1) / NT
A = np.zeros((n, n), complex); Bm = np.zeros((n, n))
gr = {k: phr.T @ heads[abs(k)] for k in ms}; gt = {k: (phi.T / r[:, None]) @ heads[abs(k)] for k in ms}
for a, mm in enumerate(ms):
    U = heads[abs(mm)]; L = phrr + phr/r - mm*mm*phi/r**2; Lu = L.T @ U
    sl = slice(off[a], off[a + 1]); Bm[sl, sl] = 2*np.pi*(gr[mm].T*W)@gr[mm] + 2*np.pi*mm*mm*(gt[mm].T*W)@gt[mm]
    A[sl, sl] += 2*np.pi*nu*(Lu.T*W)@Lu
    for c2, mp in enumerate(ms):
        sn = sh[:, (mp - mm) % NT]
        A[sl, off[c2]:off[c2 + 1]] -= 2*np.pi*((gr[mm].T*W*sn)@gr[mp] + mm*mp*(gt[mm].T*W*sn)@gt[mp])
A = 0.5*(A + A.conj().T)
w = eigh(A, Bm, eigvals_only=True)
print('head dim %d: #eig < %g = %d  (lowest %.4f, next above delta %.4f)' % (n, DELTA, np.sum(w < DELTA), w[0], w[np.sum(w < DELTA)]))
