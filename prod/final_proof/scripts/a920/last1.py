"""920: the last step for the matrices on the line r = R that above1.py and aboveV.py have stored (env SAVE):  free data at R plus the two terms of Lemma 6 of 909 for the outer region.
The two angles get the weights 0.7 and 0.3, because the outer form may be used only once.  Also printed: the smallest part of these terms that would be enough.
usage: last1.py V:FILE GROUP:FILE ...        GROUP: near, boxa, boxb, far, xy"""
import sys, ast
import numpy as np
from above1 import outside, outside_constants, ETA, DEL

def constants(g, s, R):
    if g == 'V':                                          # strainfar.py: kappa_S times the strain on r > R is at most 0.0249 a^2 + 0.0237 b^2
        return ETA - .0249 / s, DEL - .0237 / s
    return outside_constants(g, s, R)


def last(g, s, S, line, keys, R=1048576000.):
    ca, cb = constants(g, s, R)
    add = []
    for th, w in ((173 / R ** .5, .7), (np.pi / 3, .3)):
        j = int(abs(line - th).argmin())
        a = next(i for i, k in enumerate(keys) if k[0] == 'c' and k[1] == j)
        add.append((a, w * outside(R, line[j], ca, cb), line[j]))
    d0 = 1 / np.sqrt(np.abs(np.diag(S)))
    free = int((np.linalg.eigvalsh(S * d0 * d0[:, None]) < 0).sum())

    def smallest(t):
        A = S.copy()
        for a, c, _ in add:
            A[a, a] += t * c
        d = 1 / np.sqrt(np.abs(np.diag(A)))
        return np.linalg.eigvalsh((A + A.T) / 2 * d * d[:, None])
    w = smallest(1.)
    need = None
    if w[0] > 0:
        lo, hi = 0., 1.
        for _ in range(12):
            m = (lo + hi) / 2
            lo, hi = (lo, m) if smallest(m)[0] > 0 else (m, hi)
        need = hi
    print('%-4s s = %-5g  outer form >= %.4f a^2 + %.4f b^2 ;  free data: %d negative directions ; with the outer terms at theta = %.4g, %.4g: %d , smallest eigenvalue %.1e%s' % (
        g, s, ca, cb, free, add[0][2], add[1][2], int((w < 0).sum()), w[0], '' if need is None else ' ; %.0f per cent of the outer terms are enough' % (100 * need)), flush=True)


if __name__ == '__main__':
    for p in sys.argv[1:]:
        g, f = p.split(':')
        z = np.load(f, allow_pickle=True)
        keys = [ast.literal_eval(str(k)) for k in z['keys']]
        if g == 'V':
            assert int(z['i']) == 228, 'the run has not reached R'
            for a, s in enumerate(z['s']):
                last(g, float(s), z['S%d' % a], z['line'], keys)
        else:
            last(g, float(z['s']), z['S'], z['line'], keys, float(z['R']) if 'R' in z.files else 1048576000.)
