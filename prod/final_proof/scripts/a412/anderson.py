"""Anderson mixing for the coupled-loop g. usage: anderson.py OUT.npz THETA MHIST (gu_1 gx_1) (gu_2 gx_2) ... (oldest first)
gu_j = g used by gal in round j, gx_j = g_ext computed from that round's orbit. Residual f_j = taper(gx_j - gu_j)."""
import os, sys, numpy as np
out, th, mh = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]); pairs = sys.argv[4:]
H = [(dict(np.load(pairs[i])), dict(np.load(pairs[i + 1]))) for i in range(0, len(pairs), 2)][-(mh + 1):]
M = H[0][0]['gA'].shape[1] // 2; m = np.arange(-M, M + 1); TAP = float(os.environ.get('TAP', 40)); tap = np.clip((TAP - abs(m)) / 8, 0, 1)
def vec(d): return np.concatenate([np.r_[d['gA'].ravel().real, d['gA'].ravel().imag], np.r_[d['gB'].ravel().real, d['gB'].ravel().imag]])
def unvec(v, like):
    n = like['gA'].size; a = v[:n] + 1j * v[n:2 * n]; b = v[2 * n:3 * n] + 1j * v[3 * n:]
    o = dict(like); o['gA'] = a.reshape(like['gA'].shape); o['gB'] = b.reshape(like['gB'].shape); return o
tapA = tap.copy(); tapA[M] = 0.0   # gA at m = 0 is not a gal row (never enforced) -> exclude
T = np.concatenate([np.tile(np.tile(tapA, H[0][0]['gA'].shape[0]), 2), np.tile(np.tile(tap, H[0][0]['gB'].shape[0]), 2)])
X = [vec(gu) for gu, gx in H]; F = [T * (vec(gx) - vec(gu)) for gu, gx in H]
xk, fk = X[-1], F[-1]
if len(H) > 1:
    dX = np.array([X[i + 1] - X[i] for i in range(len(H) - 1)]).T; dF = np.array([F[i + 1] - F[i] for i in range(len(H) - 1)]).T
    gam, *_ = np.linalg.lstsq(dF, fk, rcond=1e-10)
    xn = xk + th * fk - (dX + th * dF) @ gam
    print('anderson m=%d gamma=%s |f|=%.3e' % (len(H) - 1, np.round(gam, 3), abs(fk).max()))
else:
    xn = xk + th * fk; print('plain step |f|=%.3e' % abs(fk).max())
np.savez(out, **unvec(xn, H[-1][0]))
