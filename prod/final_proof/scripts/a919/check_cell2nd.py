"""919: test of the cell bound: for random smooth fields the integral of the form over a cell must be above the bound, and close to it for slowly varying fields.
   (all harmonics <= KM may be present in the field)"""
import numpy as np
import flow2, point2, cell2nd as c2
from form2 import harmonic
from cells2nd import FARPF

F = flow2.orbit()
rng = np.random.default_rng(5)
for r0, r1, q0, q1, K1, KM in ((1.42, 1.6, .52, .785, 15, 25), (4.3, 5., .26, .39, 8, 17), (10., 11., .07, .13, 6, 14), (35., 37.9, .033, .066, 5, 13), (100., 104.7, .03, .065, 5, 13), (160., 165., .016, .033, 2, 13), (600., 617., .008, .016, 1, 9), (3000., 3250., .004, .008, 0, 8), (8e8, 8.4e8, .131, .164, 0, 8), (8e8, 8.4e8, np.pi / 2, np.pi / 2 + .0164, 0, 8)):
    a, b = np.log(r0), np.log(r1)
    M, d = c2.cell_matrix(F, None, a, b, q0, q1, K1, KM, **(dict(pfs=FARPF) if r0 > 6.5e7 and q0 < 1.5 else {}))
    cell = point2.Cell(F, a, b, q0, q1, nq=20, ns=20)
    C, _ = point2.matrix(cell, KM)
    h1, h2, nq = b - a, q1 - q0, cell.nq
    x = np.repeat(cell.xi, nq), np.tile(cell.xi, nq)
    out = []
    for size, high in ((.3, 0), (1., 0), (3., 0), (1., 1), (8., 1)):
        for _ in range(4):
            U, D = [], []
            nl = 2 * K1 + 1
            for c in range(2 * KM + 1):
                am = rng.standard_normal(3) * (1 if c < nl else .3 * high)
                k = rng.standard_normal((3, 2)) * size
                p = rng.uniform(0, 6.3, 3)
                g = lambda X, Y, i=0, j=0: sum(A * (np.cos if (i + j) % 2 == 0 else np.sin)(k_[0] * X + k_[1] * Y + q) * [1, -1, -1][i + j] * (k_[0] * 2 / h1) ** i * (k_[1] * 2 / h2) ** j for A, k_, q in zip(am, k, p))
                U.append(np.stack([g(*x, i, j) for i, j in ((2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0))], 1))
                if c < nl:
                    D.append(c2.data_of(g, lambda X, Y: g(X, Y, 1, 0), lambda X, Y: g(X, Y, 0, 1), h1, h2)[c2.IN:])
            U = np.stack(U, 2)
            Q = np.einsum('q,qgc,qgchd,qhd->', cell.w, U, C, U, optimize=True)
            D = np.concatenate(D)
            B = D @ M @ D
            P = np.einsum('q,qgc,qgcgc,qgc->', cell.w, U, C, U, optimize=True)
            out.append((size, high, Q, B, (Q - B) / abs(P)))
    out = np.array(out)
    print('r %g..%g theta %g..%g K1 %d: integral - bound (relative to the diagonal part): ' % (r0, r1, q0, q1, K1) + '  '.join('waves %g%s: %.1e .. %.1e' % (s, '+high' if h else '', out[(out[:, 0] == s) & (out[:, 1] == h), 4].min(), out[(out[:, 0] == s) & (out[:, 1] == h), 4].max()) for s, h in ((.3, 0), (1, 0), (3, 0), (1, 1), (8, 1))), flush=True)
