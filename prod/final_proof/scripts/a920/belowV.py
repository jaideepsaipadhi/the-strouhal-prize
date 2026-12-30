"""920, part 7: the form V on test fields (quintic splines, harmonics 0-5 coupled): number of negative directions of  s N - Q ,  so lambda = max Q/N is larger than s if there is one.
The matrices of the strips are written in the format of strips.py (919) and eliminated by count2.py (919).
usage: belowV.py DIR s [s ...]        env RMAX"""
import os, sys, time, runpy
import numpy as np
from formM import *
import mesh2
from form2 import P, all_bsplines, angular_knots, radial_knots

mesh2.PARTS = [(1., 1.5, .06, .07, 5), (1.5, 3., .07, .09, 5), (3., 14., .09, .08, 5), (14., 48., .08, .06, 5), (48., XS, .06, .05, 5), (XS, 250., .05, .05, 3), (250., 1050., .05, .05, 1), (1050., 1e4, .08, .2, 0)]


def strip(F, rk, i, tk, K, nq=7):
    m = len(tk) - 1
    s = Strip(F, rk[i], rk[i + 1], tk, nq=nq, ns=14)
    gq = s.gq
    BR = all_bsplines(radial_knots(rk), i + P, (rk[i] + rk[i + 1]) / 2 + (rk[i + 1] - rk[i]) / 2 * gq, (0, 1, 2))
    tt = angular_knots(tk)
    BT = np.array([all_bsplines(tt, n + P, (tk[n] + tk[n + 1]) / 2 + (tk[n + 1] - tk[n]) / 2 * gq, (0, 1, 2)) for n in range(m)])
    U = np.stack([np.einsum('xl,nyj->nxylj', BR[a], BT[:, b]).reshape(m, nq * nq, -1) for a, b in ((2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0))], 2)          # cell, point, 6, basis (l, j)
    Nc, nb = 2 * K + 1, (P + 1) ** 2
    pairs = [(a, b) for a in range(P + 1) for b in range(a, P + 1)]
    out = np.zeros((2, len(pairs), m + P, 2 * P + 1, Nc, Nc))
    for a in range(0, m, 8):                              # a few cells at a time
        t = Strip(F, rk[i], rk[i + 1], tk[a:a + 9], nq=nq, ns=14)
        N, Q_, _ = coupled(t, 5)
        for q, X in enumerate((N - Q_, N)):
            X = X[:, :, :, :Nc][..., :Nc] * t.w[:, :, None, None, None, None]
            for n in range(t.m):
                Y = np.zeros((nb, Nc, nb, Nc))
                u = U[a + n]                              # point, 6, basis
                Z = np.einsum('pgchd,phk->pgckd', X[n], u, optimize=True)
                Y = np.einsum('pgi,pgckd->ickd', u, Z, optimize=True)
                Y = Y.reshape(P + 1, P + 1, Nc, P + 1, P + 1, Nc)
                for k, (la, lb) in enumerate(pairs):
                    for ja in range(P + 1):
                        for jb in range(P + 1):
                            out[q, k, a + n + ja, jb - ja + P] += Y[la, ja, :, lb, jb, :]
    return out


if __name__ == '__main__':
    D, vals = sys.argv[1], [float(v) for v in sys.argv[2:]]
    os.makedirs(D, exist_ok=True)
    F = flow2.orbit()
    rk, K = mesh2.radial()
    n = len(K) if not os.environ.get('RMAX') else int(np.searchsorted(rk, np.log(float(os.environ['RMAX'])) + 1e-9)) - 1
    t0 = time.time()
    print(n, 'radial intervals, angular intervals', [len(a) - 1 for a in mesh2.ANG], flush=True)
    for i in range(n):
        name = '%s/s%04d.npz' % (D, i)
        if not os.path.exists(name):
            A = strip(F, rk, i, mesh2.ANG[mesh2.angular(rk[i])], int(K[i]))
            np.savez(name + '.tmp.npz', A=A[0], N=A[1], f=np.zeros((35, P + 1, A.shape[2], A.shape[-1])))          # no functionals
            os.replace(name + '.tmp.npz', name)
        if i % 20 == 0:
            print('strip %d  r = %.5g   %.0f s' % (i, np.exp(rk[i]), time.time() - t0), flush=True)
    sys.argv = ['count2.py', D] + ['%g' % -v for v in vals]          # A - (1 + mu) N = s N - Q  for mu = -s
    runpy.run_path(os.path.join(A919, 'count2.py'), run_name='__main__')
