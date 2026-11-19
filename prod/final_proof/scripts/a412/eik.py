"""428 corner attack: eikonal profile. Adjoint L* = -d_x - nu Lap. w = 1 - e^{-phi/nu} with |grad phi|^2 = phi_x, phi = 0 on Gamma
gives L*w = -e^{-phi/nu} Lap(phi) and nu d_n w = n_x on Gamma exactly. Rays: from b(th) = R(cos th, sin th), direction (cos 2th, sin 2th),
phi = cos^2(th) * s. Check the sign of Lap(phi) on the lens a(y) < x < R0+1, 0 <= y < R0 (symmetric in y)."""
import numpy as np
from scipy.optimize import brentq
R = 100.0
def ray(x, y):
    f = lambda th: (x - R * np.cos(th)) * np.sin(2 * th) - (y - R * np.sin(th)) * np.cos(2 * th)
    ths = np.linspace(1e-9, np.pi / 2 - 1e-9, 2001); v = f(ths); out = []
    for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        th = brentq(f, ths[i], ths[i + 1], xtol=1e-15)
        s = (x - R * np.cos(th)) * np.cos(2 * th) + (y - R * np.sin(th)) * np.sin(2 * th)
        if s >= -1e-12: out.append((th, s))
    return out
def phi(x, y):
    o = ray(x, abs(y))
    if not o: return np.nan
    if len(o) > 1:   # several rays: take the minimal-phi branch (viscosity solution); flag
        return min(np.cos(th) ** 2 * s for th, s in o)
    th, s = o[0]; return np.cos(th) ** 2 * s
h = 1e-3; worst = []; multi = 0
for y in np.r_[0.5, 5, 20, 40, 60, 80, 90, 95, 98, 99, 99.5, 99.9]:
    a = np.sqrt(R * R - y * y)
    for x in a + np.r_[np.geomspace(5e-3, 1, 6), np.linspace(1, R + 1 - a, 12)[1:]]:
        if x > R + 1: continue
        if len(ray(x, y)) > 1: multi += 1
        p = phi(x, y); lap = (phi(x + h, y) + phi(x - h, y) + phi(x, y + h) + phi(x, y - h) - 4 * p) / h ** 2
        px = (phi(x + h, y) - phi(x - h, y)) / (2 * h); py = (phi(x, y + h) - phi(x, y - h)) / (2 * h)
        worst.append((y, x - a, lap, px * px + py * py - px))
W = np.array(worst)
print('points with >1 ray (caustic/overlap):', multi)
print('max Lap(phi) = %.4e  (need <= 0 for c = 0) ; eikonal residual max %.2e' % (W[:, 2].max(), abs(W[:, 3]).max()))
for y in (0.5, 40, 90, 95, 99, 99.9):
    sel = W[:, 0] == y; print('y=%5.1f  Lap(phi) range [%.3e, %.3e]' % (y, W[sel, 2].min(), W[sel, 2].max()))
# required constant c for w = 1 - e^{-t} + c t e^{-t}, t = phi/nu:  c >= Lap / (phi_x/nu - (1-t) Lap)  where Lap > 0
nu = 0.04; need = []; uncovered = 0
for y in np.r_[0.5, 2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 85, 90, 93, 95, 97, 98, 99, 99.5]:
    a = np.sqrt(R * R - y * y)
    for x in a + np.r_[np.geomspace(1e-3, 1, 8), np.linspace(1, R + 1 - a, 25)[1:]]:
        if x > R + 1: continue
        p = phi(x, y)
        if not np.isfinite(p): uncovered += 1; continue
        vals = [phi(x + h, y), phi(x - h, y), phi(x, y + h), phi(x, y - h)]
        if not np.all(np.isfinite(vals)): continue
        lap = (sum(vals) - 4 * p) / h ** 2; px = (vals[0] - vals[1]) / (2 * h); t = p / nu
        den = px / nu - (1 - t) * lap
        if lap > 0: need.append((y, x - a, lap / den if den > 0 else np.inf, px))
N = np.array(need); print('uncovered sample points:', uncovered)
for ycap in (90, 95, 98, 99, 99.5):
    sel = N[:, 0] <= ycap; i = np.argmax(N[sel, 2]); print('y <= %5.1f: least c = %.4e  (at y=%.1f, x-a=%.3g, phi_x=%.3g)' % (ycap, N[sel, 2].max(), N[sel][i, 0], N[sel][i, 1], N[sel][i, 3]))
