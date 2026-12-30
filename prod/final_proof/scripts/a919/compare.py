"""919, section 4: first program (916), second cell program and test fields side by side.
   compare.py CELLS.npz TEST.npz     (outputs of cells2nd.py elim and of count2.py) ; run/first.npz: the 35 x 35 matrices W of the first program for zero data at r = R, and for all fields
   Lemma 1 of 919:  W(cells) <= W(test fields) as matrices, if the numbers of negative directions agree and the test fields vanish for r > R."""
import os, sys
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
beta = np.load(here + '/../a909/beta916.npz')['beta'][:35]
q = np.sqrt(2 * beta)
sc = lambda W: (W + W.T) / 2 * q * q[:, None]


def factor(W, n):
    """smallest s such that (A) holds with the weights s beta"""
    f = lambda s: n + int((np.linalg.eigvalsh(sc(W) * s - np.eye(35)) < 0).sum()) - 35
    if f(9.) > 0:
        return np.inf
    lo, hi = 0., 9.
    for _ in range(45):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if f(mid) <= 0 else (mid, hi)
    return hi


F = np.load(here + '/run/first.npz')
C, T = np.load(sys.argv[1]), np.load(sys.argv[2])
rc, nc = C['profile'][:, 0], C['profile'][:, 1].astype(int)
rt, nt = T['profile'][:, 0], T['profile'][:, 1].astype(int)
print('%-12s | %-22s | %-22s | %-22s' % ('fields in r <', 'first program', 'second, cells', 'second, test fields'))
for R in (14., 48.01, 120.23, 400.1, 1050.1, 1e4, 1e6, 1e10):
    i, j = np.where(rc <= R)[0][-1], np.where(rt <= R)[0][-1]
    a = np.where(abs(F["r"] / R - 1) < 5e-3)[0]
    first = '%d  %.3f' % (F['n'][a[0]], factor(F['W'][a[0]], F['n'][a[0]])) if len(a) else '%d  %.3f (all)' % (F['n'][-1], factor(F['W'][-1], F['n'][-1])) if R > 1e9 else ''
    print('%-12.5g | %-22s | %2d  %.3f  (r < %.4g) | %2d  %.3f  (r < %.4g)' % (R, first, nc[i], factor(C['hist'][i], nc[i]), rc[i], nt[j], factor(T['hist'][j], nt[j]), rt[j]))
print('\nmatrix inequality (all numbers scaled with the weights):')
i = len(rc) - 1
for name, W, n, R in (('first program, all fields', F['W'][-1], int(F['n'][-1]), 1e99), ('second, cells', C['hist'][i], nc[i], rc[i])):
    j = np.where(rt <= R)[0][-1]
    w = np.linalg.eigvalsh(sc(T['hist'][j]) - sc(W))
    print('  test fields (r < %.4g, %d) - %s (%d): smallest eigenvalues %s, median %.3f, largest %.2f' % (rt[j], nt[j], name, n, ' '.join('%.4f' % v for v in w[:4]), np.median(w), w[-1]))
bad = 0
lines = 0
for i in range(len(rc)):                                  # every radius where the counts agree
    j = np.where(rt <= rc[i] * (1 + 1e-9))[0]
    if len(j) and nt[j[-1]] > 0:
        j = j[-1]
        lines += 1
        assert nt[j] <= nc[i]
        if nt[j] == nc[i]:
            bad = min(bad, np.linalg.eigvalsh(sc(T['hist'][j]) - sc(C['hist'][i]))[0])
print('  over all %d radii of the cell mesh: the counts never cross; smallest eigenvalue where they are equal, below zero by at most %.1e' % (lines, -bad))
