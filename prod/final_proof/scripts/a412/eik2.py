"""428 corner fix: w = 1 - e^{-phi/nu} + kappa (r - R0) e^{-phi/nu} (eikonal phi). L*w = e^{-t}[ -Lap phi + kappa(-d_x - nu Lap d + 2 grad d.grad phi + d Lap phi) ],
d = r - R0. On Gamma: nu d_n w = n_x + kappa nu. Find least kappa with L*w >= 0 on the lens (all |y| < R0), sampled; w >= 0 automatically."""
import numpy as np
exec(open('eik.py').read().split('h = 1e-3')[0])
h = 1e-3; nu = 0.04; req = []; nanpts = 0
for y in np.r_[0.5, 2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 85, 90, 93, 95, 97, 98, 99, 99.5, 99.8, 99.9, 99.95, 99.99]:
    a = np.sqrt(R * R - y * y)
    for x in a + np.r_[np.geomspace(1e-3, 1, 8), np.linspace(1, R + 1 - a, 25)[1:]]:
        if x > R + 1: continue
        P = [phi(x, y), phi(x + h, y), phi(x - h, y), phi(x, y + h), phi(x, y - h)]
        if not np.all(np.isfinite(P)): nanpts += 1; continue
        lap = (sum(P[1:]) - 4 * P[0]) / h ** 2; px = (P[1] - P[2]) / (2 * h); py = (P[3] - P[4]) / (2 * h)
        r = np.hypot(x, y); d = r - R; dx, dy = x / r, y / r
        A = -lap; Bk = -dx - nu / r + 2 * (dx * px + dy * py) + d * lap
        if A < 0:
            req.append((y, x - a, (-A / Bk) if Bk > 0 else np.inf, Bk))
Q = np.array(req); print('skipped (nan) points:', nanpts)
print('least kappa = %.4e  -> m <= n_x + kappa*nu = n_x + %.2e' % (Q[:, 2].max(), Q[:, 2].max() * nu))
i = np.argmax(Q[:, 2]); print('worst at y=%.2f x-a=%.3g Bk=%.3g' % (Q[i, 0], Q[i, 1], Q[i, 3]))
for ycap in (95, 99, 99.9, 99.99):
    s = Q[:, 0] <= ycap; print('  |y| <= %g : kappa %.4e' % (ycap, Q[s, 2].max()))
