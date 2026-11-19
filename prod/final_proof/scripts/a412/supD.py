"""428: jump condition across l and continuation beyond l for w = 1 - e^{-t} + c t e^{-t} (x <= R0), B(y) e^{-(x-R0)/nu} (x > R0)."""
import sympy as s, numpy as np
x, y, nu, R, c = s.symbols('x y nu R c', positive=True)
r = s.sqrt(x**2 + y**2); t = (r - R) * x / (r * nu); f = 1 - s.exp(-t) + c * t * s.exp(-t)
fx = s.lambdify((x, y, nu, R, c), s.diff(f, x)); fl = s.lambdify((x, y, nu, R, c), f)
nv, Rv, cv = 0.04, 100.0, 0.05
ys = np.linspace(0, 95, 95001)
h = fl(Rv, ys, nv, Rv, cv) + nv * fx(Rv, ys, nv, Rv, cv)
print('jump: min_y [w(R0) + nu w_x(R0-)] = %.6f (need >= 1) at y = %.3f' % (h.min(), ys[np.argmin(h)]))
B = fl(Rv, ys, nv, Rv, cv); dy = ys[1] - ys[0]; B2 = np.gradient(np.gradient(B, dy), dy)
print('continuation: max B\'\' = %.4e at y = %.3f ; region B\'\'>0: y in [%.3f, %.3f]' % (B2.max(), ys[np.argmax(B2)], ys[B2 > 0].min() if (B2 > 0).any() else np.nan, ys[B2 > 0].max() if (B2 > 0).any() else np.nan))
