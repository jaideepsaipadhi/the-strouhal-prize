"""428 (B'): w = 1 - e^{-t} + c t e^{-t}, t = (r-R0) x/(r nu). Find the least c with L*w >= 0 on the lens (dense sampling), report delta = c."""
import sympy as s, numpy as np
x, y, nu, R, c = s.symbols('x y nu R c', positive=True)
r = s.sqrt(x**2 + y**2); t = (r - R) * x / (r * nu)
w0 = 1 - s.exp(-t); w1 = t * s.exp(-t)
Lst = lambda f: -s.diff(f, x) - nu * (s.diff(f, x, 2) + s.diff(f, y, 2))
F0 = s.lambdify((x, y, nu, R), s.simplify(Lst(w0) * s.exp(t)), 'numpy'); F1 = s.lambdify((x, y, nu, R), s.simplify(Lst(w1) * s.exp(t)), 'numpy')
nv, Rv = 0.04, 100.0
need = 0.0; rows = []
for yv in np.r_[np.linspace(0, 99, 199), 99.5, 99.8, 99.9, 99.95, 99.99]:
    a = np.sqrt(Rv**2 - yv**2); xs = a + np.r_[np.geomspace(1e-7, 1, 300), np.linspace(1, Rv - a + 1e-9, 1500)][np.r_[np.geomspace(1e-7, 1, 300), np.linspace(1, Rv - a + 1e-9, 1500)] <= Rv - a + 1e-9]
    f0, f1 = F0(xs, yv, nv, Rv), F1(xs, yv, nv, Rv)
    bad = f0 < 0
    if bad.any():
        okpos = f1[bad] > 0
        if not okpos.all(): rows.append((yv, 'F1<=0 where F0<0', xs[bad][~okpos][:3] - a))
        cn = np.max(-f0[bad][okpos] / f1[bad][okpos]) if okpos.any() else 0
        need = max(need, cn)
print('least c (sampled):', need, ' => delta = c (relative m increase) ; c*R0/nu =', need * Rv / nv)
for rr in rows[:8]: print(rr)
# variant: psi = -eps (r - R0)/R0  (L* psi = eps (x + nu)/(r R0) > 0 on x > 0; lowers m by eps*nu/R0)
need2 = 0.0; where = None
for yv in np.r_[np.linspace(0, 99, 199), 99.5, 99.8, 99.9]:
    a = np.sqrt(Rv**2 - yv**2); d = np.r_[np.geomspace(1e-7, 1, 300), np.linspace(1, Rv - a + 1e-9, 1500)]; xs = a + d[d <= Rv - a + 1e-9]
    rr = np.hypot(xs, yv); tt = (rr - Rv) * xs / (rr * nv)
    val = F0(xs, yv, nv, Rv) * np.exp(-tt)               # L* w0
    lpsi = (xs + nv) / (rr * Rv)                            # L* psi per unit eps
    req = np.max(-val / lpsi)
    if req > need2: need2, where = req, (yv, xs[np.argmax(-val / lpsi)] - a)
print('least eps for psi = -eps (r-R0)/R0:', need2, ' at (y, x-a) =', where)
