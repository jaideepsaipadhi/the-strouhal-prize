"""921: test of the whole chain (loads of the angular modes on the graded mesh, radial problems, tail) with functionals whose norm is known.

For a stream function Z* with Z* = grad Z* = 0 on the cylinder and the right symmetry, the functional  zeta -> < z*, z >_Z  has the density  eta nu Lap^2 Z* - C0 Lap Z* , and its norm is |z*|_Z.
The nodal values of g = r^2 Theta_x (density) on the mesh of the orbit go through upper.run;  the result is compared with |z*|_Z from a Gauss sum.
usage: test_full.py [N]"""
import os, sys, time
import numpy as np, sympy as sp
import modal as M, upper

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
x, y = sp.symbols('x y', real=True)
lap = lambda f: sp.diff(f, x, 2) + sp.diff(f, y, 2)
kn0 = np.load('/tmp/w921/F_aux3.npz')['kn']
nx, m = 104, 16
s = np.polynomial.legendre.leggauss(m)[0]
X = ((np.arange(nx)[:, None] + (1 + s) / 2) / nx).ravel()
worst = 0
for k, x0, y0, w, q, R in ((3, 15., 0., 3., 12., 60.), (2, 12., 2., 2.5, 9., 60.), (5, 30., 6., 4., 14., 90.), (1, 300., 5., 60., 1.5, 690.), (0, 20., 3., 4., 8., 90.), (0, 250., 8., 40., .7, 690.), (0, 6., 1., 1.1, 0., 60.)):
    env = lambda yy: sp.exp(-((x - x0) ** 2 + (y - yy) ** 2) / sp.Float(w) ** 2)
    wave = lambda sg: sp.cos(q * (x - x0) * sp.Rational(4, 5) + sg * q * (y - y0) * sp.Rational(3, 5))
    Z = env(y0) * wave(1)
    Z = Z + (1 if k % 2 else -1) * Z.subs(y, -y)
    L = lap(Z)
    dens = sp.lambdify((x, y), M.EN * lap(L) - (M.C0 * L if k else 0), 'numpy')
    en = sp.lambdify((x, y), M.EN * L ** 2 + (M.C0 * (sp.diff(Z, x) ** 2 + sp.diff(Z, y) ** 2) if k else 0), 'numpy')
    E = int(np.searchsorted(kn0, np.log(R)))
    kn = kn0[:E + 1]
    rho = (kn[:-1, None] + np.diff(kn)[:, None] * (1 + s) / 2).ravel()
    cg = M.angular_map(rho)
    th, tx = M.theta(cg, X), M.theta_x(cg, X)
    r = np.exp(rho)[:, None]
    g = dens(r * np.cos(th), r * np.sin(th)) * r ** 2 * tx
    # exact norm on the half plane by a Gauss sum in Cartesian coordinates
    gx, gw = np.polynomial.legendre.leggauss(24)
    a, b = max(-R, x0 - 9 * w), min(R, x0 + 9 * w)
    ex, ey = np.linspace(a, b, 260), np.linspace(0, y0 + 9 * w, 180)
    px, py = [((e[:-1, None] + e[1:, None]) / 2 + np.diff(e)[:, None] / 2 * gx).ravel() for e in (ex, ey)]
    wx, wy = [(np.diff(e)[:, None] / 2 * gw).ravel() for e in (ex, ey)]
    exact = 0.
    for c in range(0, len(px), 400):
        exact += (wx[c:c + 400, None] * wy * en(px[c:c + 400, None], py)).sum()
    exact *= 4 if k else 2
    ax = np.zeros((E * m, 2))
    res = upper.run(g.astype(complex) if k else g, kn, ax, k, m, N, nx=nx, verbose=False)
    got = res['A2'] + res['C2']
    worst = max(worst, abs((got / exact) ** .5 - 1))
    print('k = %d, wave number %4.1f at x = %3g (n up to about %d): exact norm %.6e , computed %.6e , ratio %.7f   (modes > N: %.1e)' % (k, q, x0, q * x0, exact ** .5, got ** .5, (got / exact) ** .5, res['tail2'] ** .5), flush=True)
print('largest relative difference %.1e' % worst)
