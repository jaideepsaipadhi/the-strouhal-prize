"""921, check of modal.mode_bounds: functionals  < z*, . >_Z  with a known field z* ; the norm is |z*|_Z (exact value by quadrature)."""
import numpy as np, sympy as sp
import modal as M

R = sp.symbols('R', real=True)
def make(f, n, unsteady):
    en, c0 = sp.Rational(3, 250), sp.Rational(1, 500)
    P = sp.diff(f, R, 2) - n ** 2 * f
    W = en * sp.exp(-2 * R) * P
    G = sp.diff(W, R, 2) - n ** 2 * W - (c0 * P if unsteady else 0)
    N = lambda e: sp.lambdify(R, e, 'numpy')
    return N(G), N(sp.exp(-2 * R) * en * P * P), N(c0 * (sp.diff(f, R) ** 2 + n ** 2 * f ** 2)), N(f)

kn = np.concatenate([np.linspace(0, .5, 41), np.arange(.51, np.log(330.), .01)])
for m in (16, 12):
    Q = M.Radial(kn, m)
    fine = M.Radial(kn, 24)
    for uns in (True, False):
        for n in ((0, 1, 2, 7, 40, 300) if uns else (1, 2, 7, 40, 300)):
            for name, a, b, beta in (('smooth', 3., 1.2, 0.), ('waves', 4.4, .12, sp.Rational(38, 100))):
                g = sp.exp(-((R - a) / b) ** 2) * sp.cos(beta * sp.exp(R)) if n else sp.exp(-((R - a) / b) ** 2) * sp.cos(beta * sp.exp(R))
                f = R ** 2 * g if n else sp.Integral(0, (R, 0, 1)).doit() + (1 + R ** 2) * sp.exp(-(R / 2) ** 2) - 0 * R + R ** 2 * g
                G, d2, d1, F = make(f, n, uns)
                val = lambda q, h: np.asarray(h(q.rho), float) * np.ones(q.rho.shape)
                exact = (fine.dr * val(fine, d2)).sum(), (fine.dr * val(fine, d1)).sum() if uns else 0.
                A, C, info = M.mode_bounds(Q, val(Q, G)[:, :, None].astype(complex), np.array([n]), uns)
                got = A.sum() + C.sum()
                print('m=%d %s n=%3d %-6s: exact %.10e , computed %.10e , rel. error %.1e   (parts: %.4e|%.4e exact %.4e|%.4e)' % (m, 'k>0' if uns else 'k=0', n, name, sum(exact), got, got / sum(exact) - 1, A.sum(), C.sum(), *exact))
