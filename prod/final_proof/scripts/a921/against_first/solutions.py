"""921: second upper bound of the residuals of the 35 solutions.  The nodal values of the residuals come from the first program (stage 1 of rigc.py, run here in the same process);
the dual norms from upper.py (separation of variables).  Outside r = R_k the norm of the products is taken from stage 1 (outer_int), as in 915; the term on the circle r = R_k is paired mode by mode.

usage: solutions.py KLIST ILIST OUT      (environment as for rigc.py, see solutions.sh)      env N: number of angular modes, PROC: number of threads"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
A908 = os.path.join(HERE, '../../a908')
sys.path[:0] = [os.path.join(HERE, '..'), A908]
import numpy as np
import modal as M, upper

src = open(os.path.join(A908, 'rigc.py')).read()
head = src[:src.index("    def coarse(G,k")]            # everything up to the end of stage 1 for one batch of solutions
MODES, PROC = int(os.environ.get('N', '1000')), int(os.environ.get('PROC', '2'))
RESULT = {}


JOBS = []                                                # the harmonics of the current solution


class Pair:
    """real and imaginary part in two arrays, read as one complex array"""

    def __init__(s, g):
        s.g = g

    def __len__(s):
        return s.g.shape[1]

    def __getitem__(s, q):
        return s.g[0, q] + 1j * s.g[1, q]


def one(j):
    """one harmonic of one solution"""
    k, g, kn, ax, m, nx, fr, crude = JOBS[j]
    point = None
    if k and fr is not None:                              # f_r r Theta_x at the nodes of the first cell beyond R_k -> value at its lower end -> modes
        s = np.polynomial.legendre.leggauss(m)[0]
        V = np.polynomial.legendre.legvander(s, m - 1)
        low = np.polynomial.legendre.legvander(np.array([-1.]), m - 1) @ np.linalg.inv(V) @ fr
        point = -M.Angular(nx, m, MODES)(kn[-1:], low, k % 2 == 1)[0]
    r = upper.run(Pair(g) if k else g, kn, ax, k, m, MODES, nx=nx, point=point, verbose=False)
    b = (r['A2'] + r['C2']) ** .5
    rl, E = np.exp(r['kn'][:-1]), len(r['Tn'])
    part = lambda v, lo, hi: v[(rl[:len(v)] >= lo * (1 - 1e-9)) & (rl[:len(v)] < hi * (1 - 1e-9))].sum() ** .5
    text = 'k=%d: %.3e ; by radius (modes up to N|above) ' % (k, b) + ' '.join('%g:%.1e|%.0e' % (lo, part(r['An'] + r['Cn'], lo, hi), part(r['Tn'], lo, hi)) for lo, hi in zip(upper.BINS[:-1], upper.BINS[1:]) if lo < rl[-1]) + '\n'
    return k, b, crude, r['tail2'] ** .5, text, r['byn']


def second(er, I, KS, Gr, ax, out, fe, NG, fc, kn, m, nx, hb, outer_int, O, BET, log, OUT, C0):
    from concurrent.futures import ThreadPoolExecutor
    nk = len(KS)
    log('interpolation error by harmonic: ' + ' '.join('%d:%.0e' % (k, er[:, a, :int(NG[a])].max()) for a, k in enumerate(KS)))
    for b, i in enumerate(I):
        t0 = time.time()
        jobs = JOBS
        jobs.clear()
        for a, k in enumerate(KS):
            g = Gr[b * nk + a]
            E = int(NG[a]) if k else int(np.argmin(abs(np.exp(kn) - O.R[0])))
            jobs.append((k, g[:, :E * m] if k else g[0, :E * m], kn[:E + 1], (ax[b, a, :E * m, 0::2] + 1j * ax[b, a, :E * m, 1::2]) if k else ax[b, a, :E * m, 0::2],
                         m, nx, (fe[b, a, 0] + 1j * fe[b, a, 1]) if k and fc[a] >= 0 else None, 2 / C0 ** .5 * outer_int(O, out[b], k, hb) ** .5 if k else 0.))
        jobs.sort(key=lambda j: -len(j[2]))
        with ThreadPoolExecutor(PROC) as pool:            # threads: numpy and finufft work without the lock of the interpreter
            R = list(pool.map(one, range(len(jobs))))
        jobs.clear()
        w = BET[i] ** .5
        R.sort(key=lambda r: r[0])
        z = dict(np.load(OUT)) if os.path.exists(OUT) else {}
        with open(OUT[:-4] + '.log', 'a') as f:
            for k, v, crude, tail, text, byn in R:
                f.write('x_%d: ' % i + text)
                z['b%d_%d' % (i, k)] = np.array([v, crude, tail])
                z['n%d_%d' % (i, k)] = byn.sum(1).astype(np.float32)
        np.savez(OUT, **z)
        log('x_%d (second bound, times the weight %.3g): ' % (i, w) + ' '.join('%d:%.2e+%.0e(%.0e)' % (k, w * v, w * c, w * t) for k, v, c, t, *_ in R) + '   %.0f s' % (time.time() - t0))


code = head + "    second(er,I,KS,Gr,ax,out,fe,NG,fc,kn,m,nx,hb,outer_int,O,BET,log,OUT,C0)\n    del Gr,Gp,er,ax,axe,out,fe\n"
g_ = dict(globals())
g_.update(__name__='rigc_stage1', __file__=os.path.join(A908, 'rigc.py'))
exec(compile(code, 'rigc.py (stage 1)', 'exec'), g_)
