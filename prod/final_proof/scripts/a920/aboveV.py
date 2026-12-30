"""920, part 6: the form V (harmonics 0-5 and the strain, kappa_S = 0.028), upper bounds of  lambda = max Q/N  for ALL fields.  The elimination of above1.py with coupled harmonics.
usage: aboveV.py s[,s..]        env FINE, MESHTEST=1, RSTOP (stop there: only a check), SAVE=file (matrices on the line)"""
import os, sys, time
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from formM import *
import cells2nd as grid
import cellM
from cellM import cell, Failed, DATA, IN
from above1 import need, outside

FN = float(os.environ.get('FINE', '1'))
#        r_end, width in ln r, coupled harmonics, angular level
PLAN = [(1.6, .12, 5, 0), (5., .14, 5, 1), (14., .115, 5, 1), (48., .1, 5, 2), (XS, .08, 5, 2), (250., .06, 2, 3), (400., .06, 1, 4), (1050., .06, 1, 4), (4200., .08, 0, 6), (16000., .1, 0, 7), (64000., .1, 0, 8), (256000., .1, 0, 9), (1024000., .1, 0, 10),
        (4096000., .1, 0, 11), (16384000., .1, 0, 12), (65536000., .1, 0, 13), (262144000., .1, 0, 14), (1048576000., .1, 0, 15)]
KFAR = 16000.                                             # beyond: the steady harmonic alone; the others are positive at every point (tested on fewer points)
RES = np.array([C0 * (harmonic(c) > 0) + CH * gam(harmonic(c)) * harmonic(c) * Om for c in range(11)])


def setmesh():
    rho, K1, lev = [0.], [], []
    for r, h, k, l in PLAN:
        a, b = rho[-1], np.log(r)
        n = max(1, int(np.ceil((b - a) / h * FN - 1e-9)))
        rho += list(a + (b - a) * np.arange(1, n + 1) / n)
        K1 += [k] * n
        lev += [l] * n
    grid.rho, grid.K1, grid.NS = np.array(rho), K1, len(lev)
    A = {}
    for l in set(lev):
        t = grid.angular(l)
        k = int(round(FN)) if FN >= 1.5 else 1
        A[l] = np.unique(np.concatenate([t[:-1] + np.diff(t) * j / k for j in range(k)] + [t[-1:]])) if k > 1 else t
    grid.MESH = [A[l] for l in lev]
    grid.LINE = [grid.MESH[0]] + [grid.union(grid.MESH[i - 1], grid.MESH[i]) for i in range(1, grid.NS)] + [grid.MESH[-1]]


def reduce_high(C, K1, K):
    """minimum at the points over the harmonics above K1;  C (.., 6, Nc, 6, Nc).  psi itself must not occur for them.  Returns the reduced form (.., 6 nl, 6 nl) and the smallest scaled eigenvalue of the eliminated block"""
    Nc, nl = 2 * K + 1, 2 * K1 + 1
    lo = np.array([g * Nc + c for g in range(6) for c in range(nl)])
    M = C.reshape(C.shape[:-4] + (6 * Nc, 6 * Nc))
    if nl == Nc:
        return M, 1.
    hi = np.array([g * Nc + c for g in range(5) for c in range(nl, Nc)])
    vv = np.array([V * Nc + c for c in range(nl, Nc)])
    assert abs(M[..., vv, :]).max() < 1e-13 * abs(M).max()
    H, X = M[..., hi[:, None], hi], M[..., hi[:, None], lo]
    d = np.sqrt(np.maximum(np.einsum('...ii->...i', H), 1e-300))
    w = np.linalg.eigvalsh(H / d[..., None] / d[..., None, :])[..., 0].min()
    if w <= 0:
        raise Failed('high harmonics not positive at a point: %.3g' % w)
    S = M[..., lo[:, None], lo] - np.swapaxes(X, -1, -2) @ np.linalg.solve(H, X)
    return (S + np.swapaxes(S, -1, -2)) / 2, w


def strip_cells(F, i, svals, check, nq=8, ns=16, info=None):
    """for every s: list of the cell matrices of strip i"""
    K1, tk = grid.K1[i], grid.MESH[i]
    r0, r1 = grid.rho[i], grid.rho[i + 1]
    out = {f: ([], []) for f in svals}
    h1 = r1 - r0
    step = 30 if K1 < 5 else 12
    single = np.exp(r0) > KFAR * (1 - 1e-9)
    for a in range(0, len(tk) - 1, step):
        s = Strip(F, r0, r1, tk[a:a + step + 1], nq=nq, ns=ns)
        K = 5
        if single:                                        # harmonics 1..5 at a few points, then the steady one alone
            q = Strip(F, r0, r1, tk[a:a + step + 1], nq=3, ns=ns)
            N, Qm, _ = coupled(q)
            for f in svals:
                reduce_high(N - Qm / f, 0, 5)
            K = 0
        N, Qm, Ph = coupled(s, K)
        n, Nc, nl = nq * nq, 2 * K + 1, 2 * K1 + 1
        visc = ETA * nu * s.r ** -2.
        fields = []
        for ph, phr, phq, e, E in Ph:
            if np.any(E[1]):
                fl = []
                for d in (ph, phr, phq):
                    kc = min(11, next(iter(d.values())).shape[-2])
                    Z = np.zeros((s.m, n, kc, 6 * nl))
                    for g, x in d.items():
                        x = np.broadcast_to(x, s.r.shape + x.shape[-2:])
                        m = min(nl, x.shape[-1])
                        assert not np.any(x[..., nl:] if K1 < 5 and E is s.E else 0)
                        Z[..., g * nl:g * nl + m] += x[..., :kc, :m]
                    fl.append(Z)
                fields.append(fl + [e])
        for f in svals:
            C, w = reduce_high(N - Qm / f, K1, K)
            base = need(C, nl)
            k = np.array([0, 2, nq - 3, nq - 1])
            sub = (k[:, None] * nq + k).ravel()
            for j in range(s.m):
                fj = [(p[j], pr[j], pq[j], e[j].min()) for p, pr, pq, e in fields]
                M, d = cell(C[j], s.w[j], s.gq, h1, np.diff(s.tk)[j], visc[j], base[j], RES[:nl], fj, (0., 1.2, 1.7, 2.5, 4., 8., 16., 40.), (0., 1e-3, .01, .05, .2), (0., .1, 1.), sub=sub, check=check)
                d['high'] = w
                out[f][0].append(M)
                out[f][1].append(d)
    return out


if __name__ == '__main__':
    svals = [float(v) for v in sys.argv[1].split(',')]
    check = bool(int(os.environ.get('MESHTEST', '0')))
    setmesh()
    F = flow2.orbit()
    print(grid.NS, 'strips,', sum(len(m) - 1 for m in grid.MESH), 'cells; s =', svals, flush=True)
    t0 = time.time()
    st = {f: dict(S=np.zeros((0, 0)), neg=0, q=9.) for f in svals}
    keys = []
    for i in range(grid.NS):
        r0, r1 = np.exp(grid.rho[i]), np.exp(grid.rho[i + 1])
        live = [f for f in svals if not st[f]['neg']]
        if not live or r0 > float(os.environ.get('RSTOP', '1e99')):
            break
        try:
            Z = strip_cells(F, i, live, check)
        except Failed as err:
            print('   r = %.5g: %s' % (r0, err), flush=True)
            if check:
                continue
            raise
        for f in live:
            q = min(d['quality'] for d in Z[f][1])
            st[f]['q'] = min(st[f]['q'], q)
        line = ' '.join('%.2f' % min(d['quality'] for d in Z[f][1]) for f in live)
        if check:
            for f in live:
                for j, d in enumerate(Z[f][1]):
                    if d['quality'] < .2:
                        print('   s = %g r = %.5g .. %.5g theta %.4g .. %.4g  %s' % (f, r0, r1, grid.MESH[i][j], grid.MESH[i][j + 1], {a: float('%.3g' % b) for a, b in d.items()}), flush=True)
            print('r < %-9.5g cells %d K1 = %d  quality %s   %.0f s' % (r1, len(grid.MESH[i]) - 1, grid.K1[i], line, time.time() - t0), flush=True)
            continue
        K1 = grid.K1[i]
        old = [(0,) + k for k in keys]
        low = [(0,) + k for k in (grid.line_unknowns(i, K1) if i else {})]
        extra = [k for k in low if k not in set(old)]
        kn = grid.K1[i + 1] if i + 1 < grid.NS else K1
        stay = list(grid.line_unknowns(i + 1, kn))
        free = list(grid.line_unknowns(i + 1, K1, kn, grid.MESH[i], 'EC'))
        side = list(grid.side_unknowns(i))
        allk = side + old + extra + [(1,) + k for k in free] + [(1,) + k for k in stay]
        index = {k: a for a, k in enumerate(allk)}
        T = []
        for j in range(len(grid.MESH[i]) - 1):
            R_, C_, X_ = grid.cell_map(i, j, index, kn)
            cols = np.unique(C_)
            t = np.zeros(((DATA - IN) * (2 * K1 + 1), len(cols)))
            t[R_, np.searchsorted(cols, C_)] = X_
            T.append((cols, t))
        log = dict(small=1.)
        for f in live:
            Ms, D = Z[f]
            n = len(allk)
            A = np.zeros((n, n))
            o = len(side) + np.arange(len(old))
            A[np.ix_(o, o)] = st[f]['S']
            for (cols, t), M in zip(T, Ms):
                A[np.ix_(cols, cols)] += t.T @ M @ t
            neg = sum(d['neg'] for d in D)
            A, k = grid.eliminate(A, len(side) + len(old) + len(extra), log)
            neg += k
            if free:
                A, k = grid.eliminate(A, len(free), log)
                neg += k
            st[f]['S'] = A
            if neg:
                st[f]['neg'] = neg
                print('   s = %g: %d negative pivots at r = %.5g .. %.5g' % (f, neg, r0, r1), flush=True)
        keys = stay
        if os.environ.get('SAVE') and (i == grid.NS - 1 or i % 20 == 0):          # the matrices on the line, for the last step (last1.py) or a restart
            np.savez(os.environ['SAVE'], i=i, line=grid.LINE[i + 1], keys=np.array([str(k) for k in keys]), s=np.array(live), **{'S%d' % a: st[f]['S'] for a, f in enumerate(live)})
        if i % 5 == 0 or i == grid.NS - 1:
            print('r < %-9.5g cells %d K1 = %d unknowns %d quality %s   %.0f s' % (r1, len(grid.MESH[i]) - 1, K1, len(allk), line, time.time() - t0), flush=True)
    if not check and i == grid.NS - 1:
        R = np.exp(grid.rho[-1])
        ca, cb = [float(v) for v in os.environ.get('OUTSIDE', '.28,.18').split(',')]          # the reserve beyond R minus the strain there (see strainfar.py)
        for f in svals:
            if st[f]['neg']:
                print('V s = %g: NOT positive' % f)
                continue
            A = st[f]['S'].copy()
            free = int((np.linalg.eigvalsh(A) < 0).sum())
            for th, w in ((173 / R ** .5, .7), (np.pi / 3, .3)):
                j = int(abs(grid.LINE[-1] - th).argmin())
                a = keys.index(('c', j, 0))
                A[a, a] += w * outside(R, grid.LINE[-1][j], ca, cb)
            d = 1 / np.sqrt(np.diag(A))
            w = np.linalg.eigvalsh(A * d * d[:, None])
            print('V s = %g: all pivots positive up to r = %.4g ; free data there: %d negative directions, with the terms of Lemma 6 %d (smallest eigenvalue %.1e) -> %s   [smallest quality %.3f]' % (
                f, R, free, int((w < 0).sum()), w[0], 'M IS POSITIVE: lambda <= %g' % f if w[0] > 0 else 'not positive', st[f]['q']), flush=True)
