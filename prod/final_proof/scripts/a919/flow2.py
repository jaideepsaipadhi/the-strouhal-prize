"""919, second program for condition (A), part 1: VALUES of the stream functions (orbit and functionals).

Written from the definition of the flow in 914 section 2.  Nothing is imported from the first program.  Only values are
computed here, no derivatives.  The other parts differentiate polynomials that interpolate these values.

  psi(r,theta,tau) = sum_c psi_c(r,theta) T_c(tau),   T = 1, sqrt2 cos tau, sqrt2 sin tau, sqrt2 cos 2 tau, sqrt2 sin 2 tau, ...
  velocity u = (psi_y, -psi_x)

The part of the uniform stream, r sin(theta), is left out:  Flow.values returns  Psi - r sin(theta)  for c = 0.
"""
import os

import numpy as np

D, M0 = .02, 2.2
PI = np.longdouble('3.14159265358979323846264338327950288')
# All functions work in double precision, and in extended precision (numpy longdouble) if r and theta are given like that.


def number(x):
    x = np.asarray(x)
    return x if x.dtype == np.longdouble else x.astype(float)


def pi_like(x):
    return PI if x.dtype == np.longdouble else np.pi


def erfc(x):
    from scipy.special import erfc as f
    if x.dtype != np.longdouble:
        return f(x)
    import mpmath
    mpmath.mp.dps = 30
    split = lambda v: mpmath.mpf(float(v)) + mpmath.mpf(float(v - np.longdouble(float(v))))
    return np.array([np.longdouble(mpmath.nstr(mpmath.erfc(split(v)), 25)) for v in x.ravel()], np.longdouble).reshape(x.shape)


def bspline(knots, p, x):
    """indices of the knot intervals and the p+1 nonzero B-splines at the points x (recursion of Cox and de Boor).
    knots: increasing break points; the end knots are repeated p more times.  B-spline number l+m belongs to value m."""
    x = number(x)
    t = np.r_[[knots[0]] * p, knots, [knots[-1]] * p].astype(x.dtype)
    l = np.clip(np.searchsorted(knots, x, side='right') - 1, 0, len(knots) - 2)
    i = l + p
    N = np.zeros(x.shape + (p + 1,), x.dtype)
    N[..., 0] = 1.
    for d in range(1, p + 1):
        saved = np.zeros(x.shape, x.dtype)
        for m in range(d):
            right, left = t[i + m + 1], t[i + m + 1 - d]
            q = N[..., m] / (right - left)
            N[..., m] = saved + (right - x) * q
            saved = (x - left) * q
        N[..., d] = saved
    return l, N


def angle_scale(r):
    return (1 / M0 ** 2 + r * r / (4 * (r + 100.))) ** -.5


def to_x(r, theta):
    """solve  theta = C(r) [ (1-d) x + d sinh(g x)/g ],  where g(r) is fixed by theta = pi at x = 1.   r: (n,), theta: (m,)  -> (n,m)"""
    C = angle_scale(r)
    K = (pi_like(C) / C - (1 - D)) / D                  # sinh(g)/g = K
    g = np.maximum(np.log(2 * K) + np.log(np.maximum(np.log(2 * K), 1.)), .5)
    for _ in range(100):                                # Newton for ln sinh g - ln g = ln K
        f = g + np.log1p(-np.exp(-2 * g)) - np.log(2.) - np.log(g) - np.log(K)
        step = f / (1 / np.tanh(g) - 1 / g)
        g = np.maximum(g - step, g / 3)
        if abs(step).max() < 1e-14 * g.max():
            break
    y = theta[None] / C[:, None]
    G = g[:, None]
    lo, hi = np.zeros(y.shape), np.ones(y.shape)
    x = np.minimum(np.minimum(y / (1 - D), 1.), np.arcsinh(np.minimum(G * y / D, 1e300)) / G)
    for _ in range(200):                                # Newton, kept inside a bracket
        s = (1 - D) * x + D * np.sinh(G * x) / G - y
        lo, hi = np.where(s <= 0, x, lo), np.where(s >= 0, x, hi)
        new = x - s / ((1 - D) + D * np.cosh(G * x))
        new = np.where((new < lo) | (new > hi), (lo + hi) / 2, new)
        change = abs(new - x).max()
        x = new
        if change < 3e-16:
            break
    return np.clip(x, 0, 1)


class Spline:
    """one file of the orbit or of the functionals.  c[field, radial index, angular index, component]; harmonic of the component
    in kof.  Even harmonics are odd in theta: their first and last angular coefficient is zero and not stored.  Odd harmonics
    are even in theta: the first two coefficients are equal, and so are the last two; only one of each pair is stored."""

    def __init__(self, c, rk, nxi, p, kof):
        self.p, self.top = p, float(rk[-1])
        self.kr, self.kx = np.log(np.asarray(rk, float)), np.arange(nxi + 1) / nxi
        nf, nr, nx, nc = c.shape
        full = np.zeros((nr, nx + 2, nf, nc), c.dtype)
        c = np.moveaxis(c, 0, 2)                        # radial, angular, field, component
        full[:, 1:-1] = c
        for a, k in enumerate(kof):
            if k % 2:
                full[:, 0, :, a], full[:, -1, :, a] = c[:, 0, :, a], c[:, -1, :, a]
        self.full, self.exact = full.astype(float), full  # one file of the orbit has coefficients in extended precision
        assert nr == len(rk) - 1 + p and nx + 2 == nxi + p

    def values(self, r, theta, x):
        """(field, component, len(r), len(theta))"""
        out = np.zeros((len(r), len(theta)) + self.full.shape[2:], x.dtype)
        ok = np.where(r <= self.top * (1 + 1e-13))[0]
        if len(ok) == 0:
            return np.moveaxis(out, (0, 1), (2, 3))
        full = self.exact if x.dtype == np.longdouble else self.full
        l, N = bspline(self.kr, self.p, np.minimum(np.log(r[ok]), self.kr[-1]))
        n = len(self.kx) - 1                              # in extended precision the knots j/n are not good enough as numbers: use the integers j and the variable n x
        m, X = bspline(np.arange(n + 1.), self.p, n * x[ok]) if x.dtype == np.longdouble else bspline(self.kx, self.p, x[ok])
        for a, i in enumerate(ok):
            row = np.tensordot(N[a], full[l[a]:l[a] + self.p + 1], 1)       # angular, field, component
            for b in range(self.p + 1):
                out[i] += X[a, :, b][:, None, None] * row[m[a] + b]
        return np.moveaxis(out, (0, 1), (2, 3))


class Flow:
    def __init__(self, files, wake, harmonics=17):
        self.K = harmonics
        self.parts = []
        for f in files:
            z = np.load(f)
            c = z['c'][:1]
            n = min(c.shape[3], 2 * harmonics + 1)
            self.parts.append(Spline(c[..., :n], z['rk'], int(z['nxi']), int(z['PD']), [(a + 1) // 2 for a in range(n)]))
        self.w = dict(np.load(wake))

    def potential(self, r, theta, low):
        """P_1 (low) or P_2 of 914:  sum of  co Re or Im [ r^(-n/2) exp(-i n theta/2) (ln(r)/2 + i theta/2 - i pi/2)^j ]"""
        w = self.w
        L = .5 * np.log(r)[:, None] + .5j * (theta - pi_like(theta))[None]
        out = np.zeros(L.shape, r.dtype)
        for kind, n, j, co in zip(w['kind'], w['n'], w['j'], w['co']):
            if (n <= w['nlow']) == low:
                v = r[:, None] ** (-n / 2) * np.exp(-.5j * n * theta)[None] * L ** int(j)
                out += co * (v.imag if kind else v.real)
        return out

    def explicit(self, r, theta, x):
        """explicit part of the steady harmonic, without r sin(theta)"""
        out = (-3 * r ** -3. + 2 * r ** -5.)[:, None] * np.sin(theta)[None]
        for low, rm, be in ((True, self.w['rm'][0], self.w['be'][0]), (False, self.w['rm'][1], self.w['be'][1])):
            kappa = .5 * erfc(-be * np.log(r / rm))
            kappa = np.where(kappa < 1e-30, 0., kappa)[:, None]
            P, axis = self.potential(r, theta, low), self.potential(r, np.zeros(1, theta.dtype), low)
            out += kappa * (P - axis * (1 - x))
        return out

    def values(self, r, theta):
        """(component, len(r), len(theta));  component 0 without r sin(theta)"""
        r, theta = number(r), number(theta)
        x = to_x(r, theta)
        out = np.zeros((2 * self.K + 1, len(r), len(theta)), x.dtype)
        for s in self.parts:
            v = s.values(r, theta, x)[0]
            out[:len(v)] += v
        out[0] += self.explicit(r, theta, x)
        return out


class Functionals:
    """stream functions mu_i of the modes m_i, components 0..10 (harmonics 0-2 from the first file, 3-5 from the second)"""

    def __init__(self, fileA, fileF, n=35):
        self.n, self.parts = n, []
        for f, first in ((fileA, 0), (fileF, 5)):
            z = np.load(f)
            ks = [int(k) for k in z['ks']]
            kof = [k for k in ks for _ in range(1 if k == 0 else 2)]
            self.parts.append((first, Spline(z['c'][:n].astype(float), z['rk'], int(z['nxi']), int(z['PD']), kof)))
        self.chi = [float(v) for v in np.load(fileA)['chi']]

    def cut(self, r):
        s = np.clip(np.log(r / self.chi[0]) / np.log(self.chi[1] / self.chi[0]), 0, 1)
        return 1 - s ** 3 * (10 - 15 * s + 6 * s * s)

    def values(self, r, theta):
        """(functional, component, len(r), len(theta))"""
        x = to_x(r, theta)
        out = np.zeros((self.n, 11, len(r), len(theta)), x.dtype)
        for first, s in self.parts:
            v = s.values(r, theta, x)
            out[:, first:first + v.shape[1]] += v
        return out


# data: packed in data/re50/run915 (orbit914b.tar.xz, inputs.tar.xz, mA, mF) and data/re50/final (tA, tF, tD, tE, tZ)
Y, X = os.environ.get('ORBIT919', '/tmp/w914/'), os.environ.get('MODES919', '/tmp/w915/')
FILES = [os.environ.get('WAKE919', X + 'y_wake0.npz')] + [Y + f + '.npz' for f in ('y6f', 'i_b4', 'i_f5', 'd4', 'e4', 't4', 'u4', 'c3', 'g1')]


def orbit(harmonics=17):
    return Flow(FILES, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wakepot.npz'), harmonics)


def functionals(n=35):
    return Functionals(X + 'mA.npz', X + 'mF.npz', n)


# ---- derivatives by polynomial interpolation on a rectangle
def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def interp_matrices(nodes, x, orders):
    """matrices that map the values at the nodes in [-1,1] to the derivatives of the given orders of the interpolating polynomial at x"""
    P = np.polynomial.legendre
    n = len(nodes)
    inv = np.linalg.inv(P.legvander(nodes, n - 1))
    return [np.array([P.legval(x, P.legder(np.eye(n)[j], d) if d else np.eye(n)[j]) * np.ones(len(x)) for j in range(n)]).T @ inv for d in orders]
