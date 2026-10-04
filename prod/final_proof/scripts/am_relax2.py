"""am_relax2.py (137): late-time check on ck_s2 (t in [736,1305]): A_inf re-fitted jointly with the rate,
A_n = A_inf + c exp(lam t) (+ optional second mode), nonlinear least squares. IND."""
import numpy as np
from scipy.optimize import least_squares
import importlib.util, sys
spec = importlib.util.spec_from_file_location('r', __file__.replace('am_relax2', 'am_relax'))
L2 = np.load('/root/cyl/dnsval/ck_s2.npz')['lift']; L1 = np.load('/root/cyl/dnsval/ck_s1.npz')['lift']
def peaks(L):
    t, fy = L[:, 0], np.abs(L[:, 2])
    i = np.where((fy[1:-1] > fy[:-2]) & (fy[1:-1] >= fy[2:]))[0] + 1
    y0, y1, y2 = fy[i - 1], fy[i], fy[i + 1]; d = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
    P = np.c_[t[i] + d * (t[1] - t[0]), y1 - 0.25 * (y0 - y2) * d]; return P[P[:, 1] > 1e-3]
P = np.vstack([peaks(L1), peaks(L2)])
for a, b, nm in [(736, 1305, 1), (300, 1305, 1), (300, 1305, 2), (330, 1305, 2), (260, 1305, 3)]:
    s = (P[:, 0] >= a) & (P[:, 0] <= b); t, y = P[s, 0], P[s, 1]
    def f(p):
        r = p[0] - y
        for j in range(nm):
            r = r + p[1 + 2 * j] * np.exp(p[2 + 2 * j] * (t - a))
        return r * 1e4
    p0 = [0.15163] + sum(([1e-3 * (-1) ** j, -0.01 * (j + 1) ** 2] for j in range(nm)), [])
    sol = least_squares(f, p0)
    J = sol.jac; cov = np.linalg.pinv(J.T @ J) * (sol.fun ** 2).sum() / max(1, len(t) - len(p0))
    se = np.sqrt(np.diag(cov))
    print('[%d,%d] %d-exp: A_inf=%.7f  ' % (a, b, nm, sol.x[0]) + '  '.join('lam%d=%.5f±%.5f (c=%.1e)' % (j + 1, sol.x[2 + 2 * j], se[2 + 2 * j], sol.x[1 + 2 * j]) for j in range(nm)) + '  rms %.1e' % (np.sqrt(np.mean(sol.fun ** 2)) * 1e-4))
