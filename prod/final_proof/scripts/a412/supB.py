"""428 candidate (B): w = 1 - exp(-(r-R0) x/(r nu)) ; check L*w = -w_x - nu Lap w >= 0 in the lens (sympy exact expression, sampled)."""
import sympy as s, numpy as np
x, y, nu, R = s.symbols('x y nu R', positive=True)
r = s.sqrt(x**2 + y**2); w = 1 - s.exp(-(r - R) * x / (r * nu))
Ls = -s.diff(w, x) - nu * (s.diff(w, x, 2) + s.diff(w, y, 2))
F = s.lambdify((x, y, nu, R), s.simplify(Ls * s.exp((r - R) * x / (r * nu))), 'numpy')   # divide out the positive exponential
nv, Rv = 0.04, 100.0
worst = []
for yv in np.r_[0.0, 0.5, 1, 2, 3, 5, 10, 20, 40, 60, 80, 90, 95, 98, 99, 99.5, 99.9]:
    a = np.sqrt(Rv**2 - yv**2); xs = np.linspace(max(a, 1e-6), Rv, 4001)[1:]
    vals = F(xs, yv, nv, Rv); i = np.argmin(vals)
    worst.append((yv, vals.min(), xs[i] - a))
for yv, m, d in worst: print('y=%6.1f  min e^{t}L*w = %+.3e  at x-a = %.3g' % (yv, m, d))
