"""919, second program for condition (A), part 7: mesh of the cells, all cell matrices, and the elimination strip by strip.

   cells2nd.py mesh            : prints the mesh
   cells2nd.py check DIR p/P   : smallest eigenvalue of the form with penalties on every cell (quick test of the mesh)
   cells2nd.py cells DIR p/P   : cell matrices
   cells2nd.py elim DIR        : elimination, number of negative directions, matrix of the functionals"""
import os, sys, time
import numpy as np
from scipy.linalg import cho_factor, cho_solve
import flow2, cell2nd
from cell2nd import SD, n1, IN, DATA, ortho, Failed
from form2 import harmonic, eps0, XS

RF = float(np.load(flow2.X + 'mF.npz')['rk'][-1])            # here the harmonics 3-5 of the functionals end (their vorticity is zero beyond): must be a line
# radial lines:  (r_end, width in ln r, harmonics coupled K1, harmonics kept at the points KM, angular level)
PLAN = [(1.25, .112, 21, 30, 0), (1.6, .124, 15, 25, 0), (2.2, .16, 12, 21, 0), (3.2, .19, 10, 18, 1), (5., .15, 8, 17, 1), (7., .17, 7, 15, 1), (9., .13, 7, 15, 2), (14., .11, 6, 14, 2),
        (30., .096, 5, 13, 2), (48., .08, 5, 13, 3), (XS, .046, 5, 13, 3), (250., .035, 2, 13, 4), (400., .035, 1, 13, 4), (RF, .028, 1, 9, 5), (1050., .02, 1, 9, 5), (4000., .08, 0, 8, 6), (16000., .1, 0, 8, 7),
        (64000., .1, 0, 8, 8), (256000., .1, 0, 8, 9), (1024000., .1, 0, 8, 10), (4096000., .1, 0, 8, 11), (16384000., .1, 0, 8, 12), (65536000., .1, 0, 8, 13), (262144000., .06, 0, 8, 14), (1048576000., .05, 0, 8, 15)]
if os.environ.get('PLAN'):                                # another mesh: file with a list of the same form
    PLAN = eval(open(os.environ["PLAN"]).read())
FN = float(os.environ.get('FINE', '1'))
# far out eps0/nu is so large that the smallest possible penalty for phi has to be taken (it must exceed the term (Laplacian of eps0)/2 phi^2, that is 0.32 gamma_3^2 h^2 = 1.0e-5 for h = 0.05).
# Not at theta = pi/2: there the penalty is needed for psi_rr, which eps0 |grad phi|^2 does not see.
FARPF = (.05, 1.2e-5, 1.6e-5, 2.5e-5, 5e-5, 1e-4, .0002, .0006, .002, .005, .01, .02)


def radial():
    rho, K1, KM, lev = [0.], [], [], []
    for r, h, k, m, l in PLAN:
        a, b = rho[-1], np.log(r)
        n = max(1, int(np.ceil((b - a) / h * FN - 1e-9)))
        rho += list(a + (b - a) * np.arange(1, n + 1) / n)
        K1 += [k] * n
        KM += [m] * n
        lev += [l] * n
    return np.array(rho), K1, KM, lev


def angular(j):
    """dyadic mesh of level j: six cells of width d_j = (pi/12)/2^j at theta = 0, then three of each size 2 d_j, 4 d_j, ... up to pi/12.
    Far out eps0/nu is very large.  Fields that are carried by the stream, psi = f(y), have to be represented well relative to eps0:
    smaller cells everywhere from level 12 on, and near theta = pi/2, where eps0 |grad phi|^2 does not see psi_rr, from level 10 on.
    But cells must not be too small: the rounding errors of a cell matrix grow like eps0/h^3 and must stay below the viscous terms.  So no cells below 0.016 at theta = pi/2 from level 14 on."""
    base = 12 if j < 12 else 24 if j == 12 else 48 if j == 13 else 96
    d = np.pi / base
    j -= {12: 0, 24: 1, 48: 2, 96: 3}[base]
    if j == 0:
        return d * np.arange(13)
    t = [0.]
    for n, w in [(6, j)] + [(3, i) for i in range(j - 1, 0, -1)]:
        for _ in range(n):
            t.append(t[-1] + d / 2 ** w)
    k = int(round(t[-1] / d))
    t[-1] = k * d
    t = t + [d * i for i in range(k + 1, base + 1)]
    if base == 96:
        t += [(a + b) / 2 for a, b in zip(t[:-1], t[1:]) if abs((a + b) / 2 - np.pi / 2) < .33]
    elif j >= 10:
        t += [np.pi / 2 + s * d / 2 ** i for i in range(1, j - 6) for s in (-1, 1)]
    return np.sort(np.array(t))


rho, K1, KM, LEV = radial()
NS = len(K1)
MESH = [angular(l) for l in LEV]


def union(a, b):
    t = np.sort(np.r_[a, b])
    return t[np.r_[True, np.diff(t) > 1e-12]]


LINE = [MESH[0]] + [union(MESH[i - 1], MESH[i]) for i in range(1, NS)] + [MESH[-1]]


# ---- unknowns:  on a line:  (interval j, 0/1 = psi / psi_r, degree k, component c)  and  corners (j, c)
def line_unknowns(i, kmax, kmin=-1, mesh=None, names='ec'):
    """components with kmin < harmonic <= kmax;  names 'EC': harmonics that end on this line, their data belong to the mesh of the strip below"""
    m = len(LINE[i] if mesh is None else mesh) - 1
    L = {}
    for c in range(2 * kmax + 1):
        if harmonic(c) <= kmin:
            continue
        for j in range(m):
            for d in (0, 1):
                for k in range(n1):
                    L[names[0], j, d, k, c] = 0
        for j in range(m + 1):
            if 0 < j < m or harmonic(c) % 2:              # even harmonics are odd functions of theta: psi = 0 on the axis
                L[names[1], j, c] = 0
    return L


def side_unknowns(i):
    m = len(MESH[i]) - 1
    L = {}
    for j in range(m + 1):
        for c in range(2 * K1[i] + 1):
            for d in (0, 1):
                if 0 < j < m or (d == 0) == bool(harmonic(c) % 2):      # on the axis: psi_q = 0 (odd harmonics) or psi = 0 (even harmonics)
                    for k in range(n1):
                        L['s', j, d, k, c] = 0
    return L


_X, _W = np.polynomial.legendre.leggauss(8)


def transfer(a, b, u, v):
    """r[n,m]: moment n on [a,b] = sum over the parts [u,v] of  r[n,m] x (moment m on [u,v])"""
    x = (u + v) / 2 + (v - u) / 2 * _X
    return (ortho(SD, b - a, (2 * x - a - b) / (b - a)) * (_W * (v - u) / 2)[:, None]).T @ ortho(SD, v - u, _X)


def cell_map(i, j, index, kn):
    """matrix (local data x unknowns):  local data of the components one after the other, in the order of cell2nd (without the inside)"""
    nl = 2 * K1[i] + 1
    q0, q1 = MESH[i][j], MESH[i][j + 1]
    R, C, X = [], [], []

    def put(r, key, x):
        if key in index:
            R.append(r)
            C.append(index[key])
            X.append(x)
    parts = {}
    for t, line in ((0, i), (1, i + 1)):
        T = LINE[line]
        a = [p for p in range(len(T) - 1) if T[p] > q0 - 1e-12 and T[p + 1] < q1 + 1e-12]
        parts[t] = [(p, transfer(q0, q1, T[p], T[p + 1])) for p in a], int(abs(T - q0).argmin()), int(abs(T - q1).argmin())
    for c in range(nl):
        o = c * (DATA - IN)
        ends = harmonic(c) > kn                           # this harmonic ends on the upper line
        for t in (0, 1):
            for d in (0, 1):
                if ends and t:
                    for k in range(n1):
                        put(o + (2 * t + d) * n1 + k, (1, 'E', j, d, k, c), 1.)
                    continue
                for p, M in parts[t][0]:
                    for k in range(n1):
                        for l in range(n1):
                            if abs(M[k, l]) > 1e-15:
                                put(o + (2 * t + d) * n1 + k, (t, 'e', p, d, l, c), M[k, l])
        for t in (0, 1):
            for d in (0, 1):
                for k in range(n1):
                    put(o + (4 + 2 * t + d) * n1 + k, ('s', j + t, d, k, c), 1.)
        for t in (0, 1):
            for s in (0, 1):
                put(o + 8 * n1 + 2 * t + s, (1, 'C', j + s, c) if ends and t else (t, 'c', parts[t][1 + s], c), 1.)
    return np.array(R), np.array(C), np.array(X)


def eliminate(A, n, log):
    """eliminates the first n unknowns of the symmetric matrix A in blocks; returns the rest and the number of negative pivots"""
    neg = 0
    N = len(A)
    s = 1 / np.sqrt(np.maximum(abs(np.diag(A)), 1e-300))
    s[n:] = 1.
    A *= s
    A *= s[:, None]
    b = 384
    for p in range(0, n, b):
        e = min(n, p + b)
        D, B = A[p:e, p:e], A[p:e, e:]
        try:
            X = cho_solve(cho_factor(D, lower=True), B)
        except np.linalg.LinAlgError:
            w, U = np.linalg.eigh((D + D.T) / 2)
            neg += int((w < 0).sum())
            log['small'] = min(log['small'], abs(w).min() / abs(w).max())
            X = U @ ((U.T @ B) / w[:, None])
        for q in range(e, N, 2048):
            r = min(N, q + 2048)
            A[q:r, q:] -= B[:, q - e:r - e].T @ X[:, q - e:]
            A[r:, q:r] = A[q:r, r:].T
    S = A[n:, n:]
    return (S + S.T) / 2, neg


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'mesh':
        i = 0
        while i < NS:
            j = i
            while j < NS and (K1[j], KM[j], LEV[j]) == (K1[i], KM[i], LEV[i]):
                j += 1
            print('%10.6g .. %-10.6g %3d strips of width %.3f, %2d cells each, K1 = %d, KM = %d, finest cell %.4g' % (np.exp(rho[i]), np.exp(rho[j]), j - i, rho[i + 1] - rho[i], len(MESH[i]) - 1, K1[i], KM[i], MESH[i][1]))
            i = j
        print(NS, 'strips,', sum(len(m) - 1 for m in MESH), 'cells')
    if mode in ('check', 'cells'):
        out = sys.argv[2]
        part, parts = map(int, sys.argv[3].split('/'))
        sel = eval(sys.argv[4]) if len(sys.argv) > 4 else (0, 1e99)
        os.makedirs(out, exist_ok=True)
        F, Fun = flow2.orbit(), flow2.functionals()
        t0 = time.time()
        for i in range(NS):
            name = '%s/c%04d.npz' % (out, i)
            if i % parts != part or not sel[0] <= np.exp(rho[i]) + 1e-9 < sel[1] or os.path.exists(name):
                continue
            Ms, D = [], []
            for j in range(len(MESH[i]) - 1):
                kw = dict(pfs=FARPF) if rho[i] > np.log(6.5e7) and abs((MESH[i][j] + MESH[i][j + 1]) / 2 - np.pi / 2) > .05 else {}
                a = (rho[i], rho[i + 1], MESH[i][j], MESH[i][j + 1], K1[i], KM[i])
                try:
                    if mode == 'check':
                        v, d = cell2nd.cell_matrix(F, None, *a, nq=5, ns=12, check=True, **kw)
                        D.append((v, d['t1'], d['t2'], d['lam'], d['high']))
                    else:
                        M, d = cell2nd.cell_matrix(F, Fun, *a, **kw)
                        Ms.append(M)
                        D.append((d['quality'], d['t1'], d['t2'], d['lam'], d['high'], d['neg'], d['inner']))
                except Failed as e:
                    print('   FAILED r = %.5g .. %.5g  cell %d: %s' % (np.exp(rho[i]), np.exp(rho[i + 1]), j, e), flush=True)
                    D.append((-1.,) * (5 if mode == 'check' else 7))
                    Ms.append(None)
            D = np.array(D)
            print('strip %d r = %.5g K1 = %d: quality %s   %.0f s' % (i, np.exp(rho[i]), K1[i], ' '.join('%.2f' % v for v in D[:, 0]), time.time() - t0), flush=True)
            if mode == 'cells' and all(M is not None for M in Ms):
                np.savez(name + '.tmp.npz', M=np.array(Ms), D=D)
                os.replace(name + '.tmp.npz', name)
        print('done %.0f s' % (time.time() - t0))
    if mode == 'elim':
        DIR = sys.argv[2]
        nf = 35
        beta = np.load(os.environ.get('BETA', os.path.join(os.path.dirname(os.path.abspath(__file__)), '../a909/beta916.npz')))['beta'][:nf]
        S, keys = np.zeros((nf, nf)), []
        neg, hist, prof, log, t0 = 0, [], [], dict(small=1.), time.time()
        fc = lambda W, n: n + int((np.linalg.eigvalsh(W * np.sqrt(2 * beta) * np.sqrt(2 * beta)[:, None] - np.eye(nf)) < 0).sum()) - nf
        last = int(os.environ.get('LAST', NS))

        def crit(W, n):
            """smallest factor s such that no direction is left with the weights s beta"""
            q = np.sqrt(2 * beta)
            f = lambda s: n + int((np.linalg.eigvalsh((W + W.T) / 2 * s * q * q[:, None] - np.eye(nf)) < 0).sum()) - nf
            if f(9.) > 0:
                return np.inf
            lo, hi = 0., 9.
            for _ in range(40):
                mid = (lo + hi) / 2
                lo, hi = (lo, mid) if f(mid) <= 0 else (mid, hi)
            return hi
        start = 0
        if os.environ.get('LOAD'):                        # continue from a stored state
            z = np.load(os.environ['LOAD'], allow_pickle=True)
            S, keys, neg, start, log['small'] = z['S'], [tuple(k) for k in z['keys']], int(z['neg']), int(z['i']) + 1, float(z['small'])
            hist, prof = list(z['hist']), [tuple(p) for p in z['prof']]
        for i in range(start, last):
            name = '%s/c%04d.npz' % (DIR, i)
            while not os.path.exists(name):
                time.sleep(3)
            z = np.load(name)
            Ms = z['M']
            neg += int(z['D'][:, 5].sum())                # negative directions inside the cells (there are none)
            if Ms.shape[1] == (DATA - IN) * (2 * K1[i] + 1):     # beyond the cut-off of the functionals: rows of zeros for them
                Ms = np.pad(Ms, ((0, 0), (0, nf), (0, nf)))
            assert Ms.shape[1] == (DATA - IN) * (2 * K1[i] + 1) + nf
            old = [(0,) + k for k in keys]                # unknowns of the lower line, carried from below
            low = [(0,) + k for k in (line_unknowns(i, K1[i]) if i else {})]
            extra = [k for k in low if k not in set(old)]
            kn = K1[i + 1] if i + 1 < NS else K1[i]
            stay = list(line_unknowns(i + 1, kn))
            free = list(line_unknowns(i + 1, K1[i], kn, MESH[i], 'EC'))
            side = list(side_unknowns(i))
            allk = side + old + extra + [(1,) + k for k in free] + [(1,) + k for k in stay]
            index = {k: a for a, k in enumerate(allk)}
            N = len(allk) + nf
            A = np.zeros((N, N))
            o = np.r_[len(side) + np.arange(len(old)), N - nf + np.arange(nf)]
            A[np.ix_(o, o)] = S
            del S
            for j, M in enumerate(Ms):
                R, C, X = cell_map(i, j, index, kn)
                nd = len(M) - nf
                cols = np.unique(C)
                T = np.zeros((nd + nf, len(cols) + nf))
                T[R, np.searchsorted(cols, C)] = X
                T[nd + np.arange(nf), len(cols) + np.arange(nf)] = 1.
                g = np.r_[cols, N - nf + np.arange(nf)]
                A[np.ix_(g, g)] += T.T @ M @ T
            ne = len(side) + len(old) + len(extra)
            A, k = eliminate(A, ne, log)
            neg += k
            hist.append(A[-nf:, -nf:].copy())             # zero data on the upper line
            before = neg
            if free:
                A, k = eliminate(A, len(free), log)
                neg += k
                print('   end of the harmonics %d..%d: %d more negative directions, factor of beta %.4f' % (kn + 1, K1[i], k, crit(A[-nf:, -nf:], neg)), flush=True)
            S, keys = A, stay
            prof.append((np.exp(rho[i + 1]), before, fc(hist[-1], before), neg))
            print('r < %-10.6g unknowns %5d ; negative directions with zero data %d , after the end of harmonics %d ; with functionals %d , smallest factor of beta %.4f   (pivot %.1e  %.0f s)' % (prof[-1][0], N, before, neg, prof[-1][2], crit(hist[-1], before), log['small'], time.time() - t0), flush=True)
            if os.environ.get('SAVE') and i in (4, 7, 19, 33, 53, 88, 128):
                ks = np.empty(len(keys), object)
                ks[:] = keys
                np.savez(os.environ['SAVE'] + '_%03d.npz' % i, S=S, keys=ks, neg=neg, i=i, small=log['small'], hist=np.array(hist), prof=np.array(prof))
        if os.environ.get('TAIL'):
            # the last line with free data; the region outside is at least  0.7 c(th1) psi(R,th1)^2 + 0.3 c(th2) psi(R,th2)^2  (Lemma 6 of 909: by hand, with the constant 0.089 of Lemma 5)
            R = np.exp(rho[last])

            def c6(th):
                """psi(R, th) = int_0^th (R cos psi_y - R sin psi_x);  first part <= 2.457 k1^(1/2) b + (k2/nu)^(1/2) a ,  second part <= R (int_0^th sin^2)^(1/2) eps0(R)^(-1/2) b  (this one was missing until Dec 30, see 920 section 5)"""
                y, X = R * np.sin(th), R * 10 ** np.linspace(0, 12, 4001)
                k1, k2 = y * (5 * (X ** .2 - (R * np.cos(th)) ** .2) + 2.5 * X ** .2), .3 * y ** 3 / X
                t = R * np.sqrt((th - np.sin(th) * np.cos(th)) / 2 / float(eps0(np.array(R))))
                return (.089 / ((2.457 * np.sqrt(k1) + t) ** 2 + k2 / .04)).max()
            for tail in [float(v) for v in os.environ['TAIL'].split(',')]:          # TAIL = 1: as in the lemma;  smaller numbers: only a part of the two terms
                A = S.copy()
                for th, w in ((173 / R ** .5, .7), (np.pi / 3, .3)):
                    j = int(abs(LINE[last] - th).argmin())
                    a = keys.index(('c', j, 0))
                    t = tail * w * c6(LINE[last][j])
                    A[a, a] += t
                    print('   tail term %.3g psi^2 at theta = %.4g  (c y1^2 = %.4g)' % (t, LINE[last][j], c6(LINE[last][j]) * (R * np.sin(LINE[last][j])) ** 2))
                W, k = eliminate(A, len(keys), log)
                print('ALL FIELDS (free data at r = %.4g, outer terms x %g): at most %d negative directions, smallest admissible factor of beta %.5f' % (R, tail, neg + k, crit(W, neg + k)), flush=True)
        print('RESULT: at most %d negative directions, with the functionals %d ; smallest admissible factor of beta %.5f' % (prof[-1][1], prof[-1][2], crit(hist[-1], prof[-1][1])))
        if os.environ.get('OUT'):
            np.savez(os.environ['OUT'], hist=np.array(hist), profile=np.array(prof), beta=beta)
