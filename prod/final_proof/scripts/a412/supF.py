"""428: y-dependent c(y) = c0 + c1 (y/R)^p over the full line |y| < R0, gap G = 1. Least feasible c1 for given c0, p (sampled)."""
import sympy as s, numpy as np, sys
x, y, nu, R, c0, c1, p = s.symbols('x y nu R c0 c1 p', positive=True)
r = s.sqrt(x**2 + y**2); t = (r - R) * x / (r * nu); cy = c0 + c1 * (y / R) ** p
w = 1 - s.exp(-t) + cy * t * s.exp(-t)
L = -s.diff(w, x) - nu * (s.diff(w, x, 2) + s.diff(w, y, 2))
E = s.lambdify((x, y, nu, R, c0, c1, p), L * s.exp(t))
nv, Rv, G = 0.04, 100.0, 1.0
pts = []
for yv in np.r_[np.linspace(0, 99, 300), 99.5, 99.8, 99.9, 99.95, 99.99, 99.999]:
    a = np.sqrt(Rv**2 - yv**2); d = np.r_[np.geomspace(1e-9, 1, 300), np.linspace(1, Rv + G - a, 1500)]; xs = a + d[d <= Rv + G - a]
    pts.append((np.full_like(xs, yv), xs))
Y = np.concatenate([q[0] for q in pts]); X = np.concatenate([q[1] for q in pts])
def ok(c0v, c1v, pv): return np.nanmin(E(X, Y, nv, Rv, c0v, c1v, pv)) >= 0
for pv in (4, 8, 16, 32):
    for c0v in (0.03, 0.05):
        lo, hi = 0.0, 5.0
        if not ok(c0v, hi, pv): print('p=%d c0=%.2f: infeasible up to c1=5' % (pv, c0v)); continue
        for _ in range(30):
            mid = (lo + hi) / 2; lo, hi = (lo, mid) if ok(c0v, mid, pv) else (mid, hi)
        cy = lambda yy: c0v + hi * (yy / Rv) ** pv
        # transfer factor weighted by n_x: worst over arcs (1 + c(y)); report at y = 50, 90, 95, 99
        print('p=%2d c0=%.2f: c1=%.4f  c(y) at y=50,90,95,99: %s' % (pv, c0v, hi, ' '.join('%.3f' % cy(v) for v in (50, 90, 95, 99))))
