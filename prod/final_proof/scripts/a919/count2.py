"""919, part 4: number of negative directions of   A - (1+mu) N   and of   A - (1+mu) N + s sum beta_i e_i^2   on the test space.
   The radial functions are eliminated from the wall outwards.  After each step the number of negative pivots so far is the number of
   negative directions among the test fields with support in r < R.   count2.py DIR mu [mu ...]      (env OUT: file for the results)"""
import os, sys, time
import numpy as np
from scipy.linalg import cho_factor, cho_solve, eigh
import form2, mesh2
from form2 import P, harmonic, fold

DIR = sys.argv[1]
MUS = [float(v) for v in sys.argv[2:]] or [0.]
BETA = np.load(os.environ.get('BETA', os.path.join(os.path.dirname(os.path.abspath(__file__)), '../a909/beta916.npz')))['beta'][:35]
rk, K = mesh2.radial()
n = len(K)
if os.environ.get('RMAX'):                                # stop earlier
    n = int(np.searchsorted(rk, np.log(float(os.environ['RMAX'])) + 1e-9)) - 1
    rk, K = rk[:n + 1], K[:n]
ang = [mesh2.angular(rk[i]) for i in range(n)]


# ---- angular functions
def values(tk, th):
    m = len(tk) - 1
    tt = form2.angular_knots(tk)
    out = np.zeros((len(th), m + P))
    j = np.clip(np.searchsorted(tk, th, side='right') - 1, 0, m - 1)
    for i in range(m):
        q = np.where(j == i)[0]
        if len(q):
            out[q, i:i + P + 1] = form2.all_bsplines(tt, i + P, th[q], (0,))[0]
    return out


FOLD = [fold(len(t) - 1) for t in mesh2.ANG]


def prolong(a, b):
    """extended coefficients on mesh b of the functions of mesh a (a coarser or equal), for both parities"""
    if a == b:
        return FOLD[b]
    tb = mesh2.ANG[b]
    th = np.concatenate([tb[:-1] + (tb[1:] - tb[:-1]) * s for s in (.05, .2, .35, .5, .65, .8, .95)])
    Va, Vb = values(mesh2.ANG[a], th), values(tb, th)
    out = []
    for p in (0, 1):
        X, *_ = np.linalg.lstsq(Vb @ FOLD[b][p], Va @ FOLD[a][p], rcond=None)
        assert abs(Vb @ FOLD[b][p] @ X - Va @ FOLD[a][p]).max() < 1e-11
        out.append(FOLD[b][p] @ X)
    return out


PRO = {(a, b): prolong(a, b) for a in range(3) for b in range(a, 3)}

# ---- nodes:  ('r', a) radial function a ;  ('s', k) net swirl of the odd harmonic k ;  'F' functionals (never eliminated)
nr = n + P
first, last = 2, nr - 4                                   # psi = psi_r = 0 on the wall ; psi = psi_r = psi_rr = 0 at the outer end
Ka = np.array([K[min(a, n - 1)] for a in range(nr)])
Aa = np.array([ang[max(0, a - P)] for a in range(nr)])
end = {k: int(np.argmax(K < k)) if (K < k).any() else None for k in range(1, K.max() + 1, 2)}


def comps(kmax, par):
    return np.array([c for c in range(2 * kmax + 1) if harmonic(c) % 2 == par], int)


def maps(i):
    """for the strip i: list of (node, local radial index, parity, components, matrix extended index x dofs)"""
    L = []
    for l in range(P + 1):
        a = i + l
        if first <= a <= last:
            for par in (0, 1):
                C = comps(Ka[a], par)
                if len(C):
                    L.append((('r', a), l, par, C, PRO[Aa[a], ang[i]][par]))
        for k, e in end.items():
            if k <= K[i] and (e is not None and a >= e or e is None and a > last):
                L.append((('s', k), l, 1, np.array([2 * k - 1, 2 * k]), np.ones((len(mesh2.ANG[ang[i]]) - 1 + P, 1))))
    return L


def size(node):
    if node == 'F':
        return len(BETA)
    if node[0] == 's':
        return 2
    a = node[1]
    return sum(len(comps(Ka[a], p)) * PRO[Aa[a], Aa[a]][p].shape[1] for p in (0, 1))


def position(node, par):
    if node[0] == 's' or par == 0:
        return 0
    a = node[1]
    return len(comps(Ka[a], 0)) * PRO[Aa[a], Aa[a]][0].shape[1]


class Front:
    def __init__(s, mu):
        s.mu, s.W, s.neg, s.small = mu, {('F', 'F'): np.zeros((35, 35))}, 0, 1.
        s.order = []

    def block(s, a, b):
        """the block (a, b) with a before b in the order of the nodes; creates it if necessary"""
        if (a, b) not in s.W:
            s.W[a, b] = np.zeros((size(a), size(b)))
        return s.W[a, b]

    def add(s, a, b, r, c, M):
        if a not in s.order and a != 'F':
            s.order.append(a)
        if b not in s.order and b != 'F':
            s.order.append(b)
        ia, ib = s.order.index(a), s.order.index(b) if b != 'F' else 10 ** 9
        if ia > ib:
            a, b, r, c, M = b, a, c, r, M.T
        B = s.block(a, b)
        B[r:r + M.shape[0], c:c + M.shape[1]] += M

    def eliminate(s, a):
        D = s.W.pop((a, a))
        d = 1 / np.sqrt(np.maximum(abs(np.diag(D)), 1e-300))
        D = (D + D.T) / 2 * d * d[:, None]
        s.order.remove(a)
        rest = {}
        for key in [k for k in s.W if a in k]:
            M = s.W.pop(key)
            rest[key[1] if key[0] == a else key[0]] = d[:, None] * (M if key[0] == a else M.T)
        keys = [k for k in s.order + ['F'] if k in rest]
        R = np.concatenate([rest[k] for k in keys], 1)
        try:
            cf = cho_factor(D, lower=True)
            X = cho_solve(cf, R)
        except np.linalg.LinAlgError:
            w, V = eigh(D)
            s.neg += int((w < 0).sum())
            s.small = min(s.small, abs(w).min() / abs(w).max())
            X = V @ ((V.T @ R) / w[:, None])
        o = np.r_[0, np.cumsum([rest[k].shape[1] for k in keys])]
        for i, p in enumerate(keys):
            Y = R[:, o[i]:o[i + 1]].T
            for j in range(i, len(keys)):
                s.block(p, keys[j])[...] -= Y @ X[:, o[j]:o[j + 1]]

    def functional_count(s, scale=1.):
        """negative directions of the form with scale*beta"""
        B = s.W['F', 'F'] - np.diag(1 / (2 * scale * BETA))
        q = np.sqrt(2 * scale * BETA)
        return s.neg + int((np.linalg.eigvalsh((B + B.T) / 2 * q * q[:, None]) < 0).sum()) - len(BETA)


def run(mus):
    fronts = [Front(mu) for mu in mus]
    t0, prof, hist = time.time(), [], []
    for i in range(n):
        name = '%s/s%04d.npz' % (DIR, i)
        while not os.path.exists(name):
            time.sleep(2)
        z = np.load(name)
        A, N, f = z['A'], z['N'], z['f']
        L = maps(i)
        m = A.shape[1] - P
        pair = {(a, b): q for q, (a, b) in enumerate((a, b) for a in range(P + 1) for b in range(a, P + 1))}
        J, d = np.meshgrid(np.arange(m + P), np.arange(-P, P + 1), indexing='ij')
        ok = (J + d >= 0) & (J + d < m + P)
        before = []
        for fr in fronts:
            M = A - (1 + fr.mu) * N
            for x, (na, la, pa, ca, Ta) in enumerate(L):
                for y, (nb, lb, pb, cb, Tb) in enumerate(L):
                    if y < x:
                        continue
                    sw = lb < la
                    B = M[pair[min(la, lb), max(la, lb)]]
                    c1, c2 = (cb, ca) if sw else (ca, cb)
                    X = np.zeros((m + P, m + P, len(c1), len(c2)))
                    X[J[ok], (J + d)[ok]] = B[J[ok], (d + P)[ok]][:, c1[:, None], c2]
                    if sw:
                        X = X.transpose(1, 0, 3, 2)
                    X = np.tensordot(Ta.T, X, 1)          # dof a, ext b, ca, cb
                    X = np.tensordot(X, Tb, (1, 0))       # dof a, ca, cb, dof b
                    X = X.transpose(1, 0, 2, 3).reshape(len(ca) * Ta.shape[1], len(cb) * Tb.shape[1])
                    fr.add(na, nb, position(na, pa), position(nb, pb), X)
                    if na == nb and x != y:
                        fr.add(na, nb, position(nb, pb), position(na, pa), X.T)
                if f.size:
                    g = np.einsum('ijc,jd->cdi', f[:, la][:, :, ca], Ta).reshape(-1, len(BETA))
                    fr.add(na, 'F', position(na, pa), 0, g)
            done = [('r', i)] if first <= i <= last else []
            if i == n - 1:
                done = [q for q in fr.order if q[0] == 'r']
            for q in done:
                fr.eliminate(q)
            hist.append(fr.W['F', 'F'].copy())            # fields that vanish for r > rk[i+1] (before the net swirl of a harmonic that ends here is added)
            before.append(fr.neg)
            done = [('s', k) for k, e in end.items() if (e == i + 1 or (e is None and i == n - 1)) and ('s', k) in fr.order]
            for q in done:
                fr.eliminate(q)
        prof.append([np.exp(rk[i + 1])] + [v for fr, u in zip(fronts, before) for v in (u, fr.neg, fr.functional_count())])
        if i % 20 == 0 or i == n - 1 or prof[-1][1:] != (prof[-2][1:] if i else None):
            print('r < %-12.6g  %s   %.0f s' % (prof[-1][0], '  '.join('mu %g: %d negative, with functionals %d' % (fr.mu, fr.neg, fr.functional_count()) for fr in fronts), time.time() - t0), flush=True)
    return fronts, np.array(prof), np.array(hist)


if __name__ == '__main__':
    fronts, prof, hist = run(MUS)
    for fr in fronts:
        S = fr.W['F', 'F']
        lo, hi = 0., 4.
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if fr.functional_count(mid) == 0 else (mid, hi)
        q = np.sqrt(2 * BETA)
        w = np.linalg.eigvalsh((S + S.T) / 2 * q * q[:, None] - np.eye(len(BETA)))
        print('mu = %g:  %d negative directions ; with beta: %d ; smallest admissible factor of beta %.5f ; smallest relative pivot %.1e ; last matrix: number < 0: %d, next to zero %s'
              % (fr.mu, fr.neg, fr.functional_count(), hi, fr.small, (w < 0).sum(), np.sort(w)[np.argsort(abs(np.sort(w)))[:4]]))
    if os.environ.get('OUT'):
        np.savez(os.environ['OUT'], mu=MUS, neg=[fr.neg for fr in fronts], S=np.array([fr.W['F', 'F'] for fr in fronts]), profile=prof, hist=hist, beta=BETA)
