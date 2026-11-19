"""428 with the trace line moved to x = R0 + G (G = 1): (i) L*f >= 0 on the lens a(y) < x < R0+G, |y| <= YC (least c);
(ii) jump h = f + nu f_x >= 1 on the line; (iii) continuation B(y) e^{-(x-XL)/nu}: max nu B''."""
import sympy as s, numpy as np, sys
x, y, nu, R, c = s.symbols('x y nu R c', positive=True)
r = s.sqrt(x**2 + y**2); t = (r - R) * x / (r * nu)
w0 = 1 - s.exp(-t); w1 = t * s.exp(-t)
Lst = lambda f: -s.diff(f, x) - nu * (s.diff(f, x, 2) + s.diff(f, y, 2))
F0 = s.lambdify((x, y, nu, R), s.simplify(Lst(w0) * s.exp(t))); F1 = s.lambdify((x, y, nu, R), s.simplify(Lst(w1) * s.exp(t)))
f = w0 + c * w1; fx = s.lambdify((x, y, nu, R, c), s.diff(f, x)); fl = s.lambdify((x, y, nu, R, c), f)
nv, Rv = 0.04, 100.0; G = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0; XL = Rv + G
for YC in (90, 95, 98):
    need = 0.0
    for yv in np.linspace(0, YC, 400):
        a = np.sqrt(Rv**2 - yv**2); d = np.r_[np.geomspace(1e-8, 1, 300), np.linspace(1, XL - a, 1500)]; xs = a + d[d <= XL - a]
        f0, f1 = F0(xs, yv, nv, Rv), F1(xs, yv, nv, Rv); b = f0 < 0
        if b.any(): need = max(need, np.max(-f0[b] / f1[b]))
    cv = need * 1.05 + 1e-4
    ys = np.linspace(0, YC, 20001); h = fl(XL, ys, nv, Rv, cv) + nv * fx(XL, ys, nv, Rv, cv)
    B = fl(XL, ys, nv, Rv, cv); B2 = np.gradient(np.gradient(B, ys[1] - ys[0]), ys[1] - ys[0])
    print('G=%g |y|<=%g: c=%.4f (transfer factor %.4f) | jump min %.8f (>=1?) | max nu*B\'\' %.3e  min B %.6f' % (G, YC, cv, 1 + cv, h.min(), nv * B2.max(), B.min()))
