"""920: test of the cell bound of cellM.py: for random smooth fields the integral of the form N - Q/s over a cell must be above the bound (quadratic form in the data on the boundary)."""
import numpy as np
from above1 import *
import cell2nd as c2
import aboveV

F = flow2.orbit()
import dual2
Sol = dual2.Solutions()
rng = np.random.default_rng(11)
NF, NS_ = 20, 20


def fields(nl, h1, h2, x, size):
    """values of the six derivatives at the points and the boundary data of a random field with nl components"""
    U, D = [], []
    for c in range(nl):
        am, k, p = rng.standard_normal(3), rng.standard_normal((3, 2)) * size, rng.uniform(0, 6.3, 3)
        g = lambda X, Y, i=0, j=0: sum(A * (np.cos if (i + j) % 2 == 0 else np.sin)(k_[0] * X + k_[1] * Y + q) * [1, -1, -1][i + j] * (k_[0] * 2 / h1) ** i * (k_[1] * 2 / h2) ** j for A, k_, q in zip(am, k, p))
        U.append(np.stack([g(*x, i, j) for i, j in ((2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0))], 1))
        D.append(c2.data_of(g, lambda X, Y: g(X, Y, 1, 0), lambda X, Y: g(X, Y, 0, 1), h1, h2)[c2.IN:])
    return np.stack(U, 2), np.concatenate(D)                # (point, derivative, component), data


def compare(name, C, w, M, nl, h1, h2, x):
    n = len(C)
    out = []
    for size in (.3, 1., 3., 8.):
        for _ in range(5):
            U, D = fields(nl, h1, h2, x, size)
            u = U.reshape(n, -1)
            I = np.einsum('q,qi,qij,qj->', w, u, C, u, optimize=True)
            P = np.einsum('q,qi,qii,qi->', w, u, abs(C), u, optimize=True)
            out.append((size, (I - D @ M @ D) / P))
    out = np.array(out)
    print('%s: (integral - bound)/diagonal part: ' % name + '  '.join('waves %g: %.1e .. %.1e' % (s, out[out[:, 0] == s, 1].min(), out[out[:, 0] == s, 1].max()) for s in (.3, 1, 3, 8)), flush=True)
    return out[:, 1].min()


low = []
one = lambda q0, q1: np.array([q0, q1])
for g, f, r0, h, q0, q1 in (('near', 1., 9., .1, .13, .2), ('near', .5, 280., .06, .03, .066), ('near', .5, 1500., .1, .004, .008), ('boxa', .52, 180., .06, .1, .16), ('boxa', 1., 250., .06, 1.1, 1.3), ('boxb', .65, 160., .06, .13, .2), ('far', 1., 1800., .06, .008, .016), ('far', 1., 3e5, .1, .0005, .001),
                            ('far', 1., 5e8, .1, .13, .2), ('xy', 1.6, 300., .06, .03, .066), ('xy', 1.6, 5000., .1, .004, .008), ('xy', 1.6, 1e6, .1, .13, .2), ('xy', 1.6, 5e8, .1, .13, .2)):
    a = np.log(r0)
    mk = lambda nq: Strip(F, a, a + h, one(q0, q1), nq=nq, ns=20, Sol=Sol if g == 'near' and r0 < LAST else None)
    s = mk(8)
    st = steady_xy if g == 'xy' else (lambda s: steady(s, g))
    N, Q_, Phi = st(s)
    Ms, d = cells(s, N - Q_ / f, Phi, eta=ETA * (ETAXY if g == 'xy' else 1))
    t = mk(NF)
    N, Q_, _ = st(t)
    xi = t.gq
    x = np.repeat(xi, NF), np.tile(xi, NF)
    low.append(compare('%-4s s = %g r = %g quality %.2f' % (g, f, r0, d[0]['quality']), (N - Q_ / f)[0], t.w[0], Ms[0], 1, h, q1 - q0, x))
# the form V
for f, r0, h, q0, q1, K1 in ((1., 1.3, .094, .52, .785, 5), (.7, 6., .1, .26, .39, 5), (1., 60., .08, .033, .066, 5), (1., 150., .06, .016, .033, 2), (.7, 500., .06, .03, .06, 1), (1., 3000., .08, .004, .008, 0), (1., 5e6, .1, .0002, .0005, 0)):
    grid = aboveV.grid
    grid.rho, grid.K1, grid.MESH = np.log(r0) + np.array([0, h]), [K1], [one(q0, q1)]
    Ms, d = aboveV.strip_cells(F, 0, [f], False)[f]
    t = Strip(F, np.log(r0), np.log(r0) + h, one(q0, q1), nq=14, ns=18)
    N, Q_, _ = coupled(t, 5)
    nl = 2 * K1 + 1
    C = (N - Q_ / f)[0][:, :, :nl][..., :nl].reshape(14 * 14, 6 * nl, 6 * nl)          # the higher harmonics are zero in the test fields
    x = np.repeat(t.gq, 14), np.tile(t.gq, 14)
    low.append(compare('V    s = %g r = %g K1 = %d quality %.2f' % (f, r0, K1, d[0]['quality']), C, t.w[0], Ms[0], nl, h, q1 - q0, x))
print('smallest value %.1e (must not be negative beyond rounding)' % min(low))
