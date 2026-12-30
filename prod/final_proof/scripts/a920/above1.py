"""920, part 5: upper bounds of  lambda = max Q/N  for the steady groups, for ALL fields.  For a factor s the form N - Q/s is eliminated strip by strip from the
cylinder to r = 1.05e9, with free data there and the two terms of Lemma 6 of 909.  If every pivot is positive then lambda <= s.

usage: above1.py "near:1.0,.45;boxa:1.0,.5" [OUT]        env FINE (all cells smaller by this factor), MESHTEST=1 (only the quality of the cells), SAVE=name (matrices on the last line), RSTOP (last radius)"""
import os, sys, time
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from formM import *
import cells2nd as grid                                   # mesh functions and maps of the unknowns (919)
import cellM
from cellM import cell, Failed

FN = float(os.environ.get('FINE', '1'))
RSTOP = float(os.environ.get('RSTOP', '1e99'))            # the last radius (one of the radii of PLAN)
#        r_end, width in ln r, angular level (cells2nd.angular)
PLAN = [(1.6, .094, 1), (5., .1, 1), (30., .1, 2), (XS, .087, 3), (400., .06, 4), (1400., .05, 5), (4200., .06, 6), (16000., .1, 7), (64000., .1, 8), (256000., .1, 9), (1024000., .1, 10), (4096000., .1, 11), (16384000., .1, 12), (65536000., .1, 13),
        (262144000., .1, 14), (1048576000., .1, 15)]
LAST = 12441.                                             # M(x) is used up to here (917 section 7)


def setmesh(line=None):
    """line: a further radius that must be a mesh line"""
    rho, lev = [0.], []
    plan = [p for p in PLAN if p[0] <= RSTOP]
    if line is not None:
        plan = sorted(plan + [(line,) + min((p for p in plan if p[0] > line))[1:]])
    for r, h, l in plan:
        a, b = rho[-1], np.log(r)
        n = max(1, int(np.ceil((b - a) / h * FN - 1e-9)))
        rho += list(a + (b - a) * np.arange(1, n + 1) / n)
        lev += [l] * n
    grid.rho, grid.K1, grid.NS = np.array(rho), [0] * len(lev), len(lev)
    A = {}
    for l in set(lev):
        t = grid.angular(l)
        k = int(round(FN)) if FN >= 1.5 else 1
        A[l] = np.unique(np.concatenate([t[:-1] + np.diff(t) * j / k for j in range(k)] + [t[-1:]])) if k > 1 else t
    grid.MESH = [A[l] for l in lev]
    grid.LINE = [grid.MESH[0]] + [grid.union(grid.MESH[i - 1], grid.MESH[i]) for i in range(1, grid.NS)] + [grid.MESH[-1]]


def outside(R, th, ca, cb):
    """Lemma 6 of 909 for a form that is at least  ca a^2 + cb b^2  on r > R  (a^2 = nu int |D2 psi|^2, b^2 = int E |grad phi|^2):  c with  form >= c psi(R, th)^2.
    psi(R, th) = int_0^th (R cos psi_y - R sin psi_x);  the first part is at most  D k1^(1/2) b + (k2/nu)^(1/2) a, the second one  R (int_0^th sin^2)^(1/2) E(R)^(-1/2) b"""
    y, X = R * np.sin(th), R * 10 ** np.linspace(0, 12, 8001)
    k1, k2 = y * (5 * (X ** .2 - (R * np.cos(th)) ** .2) + 2.5 * X ** .2), .3 * y ** 3 / X
    E = float(eps0(np.array(R)))
    D, t = 1.0001 * np.sqrt(R ** .8 / E), 1.0001 * R * np.sqrt((th - np.sin(th) * np.cos(th)) / 2 / E)
    return (1 / ((D * np.sqrt(k1) + t) ** 2 / cb + k2 / nu / ca)).max()


def outside_constants(group, f, R):
    """(ca, cb) of  N - Q/f  on r > R """
    if group == 'xy':                                     # N = 0.03 eta a^2 + del b^2 ,  Q <= del ((1 + e1) b + e2 a)^2  with e1 <= 0.0085 (R/1e6)^-1/2 , e2 <= 0.0063 (R/1e6)^-1/2  (strainfar.py)
        e1, e2 = .0085 * (R / 1e6) ** -.5, .0063 * (R / 1e6) ** -.5
        q = DEL / f * (1 + e1) * e2
        return ETAXY * ETA - DEL / f * e2 ** 2 - q, DEL - DEL / f * (1 + e1) ** 2 - q
    return ETA, DEL


def strip_maps(i):
    """for the strip i: numbers of the unknowns and the matrices (cell data x unknowns)"""
    low = [(0,) + k for k in (grid.line_unknowns(i, 0) if i else {})]
    up = [(1,) + k for k in grid.line_unknowns(i + 1, 0)]
    side = list(grid.side_unknowns(i))
    allk = side + low + up
    index = {k: a for a, k in enumerate(allk)}
    T = []
    for j in range(len(grid.MESH[i]) - 1):
        r, c, x = grid.cell_map(i, j, index, 0)
        cols = np.unique(c)
        t = np.zeros((cellM.DATA - cellM.IN, len(cols)))
        t[r, np.searchsorted(cols, c)] = x
        T.append((cols, t))
    return len(side), len(low), len(up), T, up


def need(C, nl):
    """smallest c >= 0 (one for every cell) such that  C + c (psi_r^2 + psi_q^2)  is nonnegative at the points, psi itself left out: the unit of the penalties"""
    h, l = slice(0, 3 * nl), slice(3 * nl, 5 * nl)
    S = C[..., l, l] - np.swapaxes(C[..., h, l], -1, -2) @ np.linalg.solve(C[..., h, h], C[..., h, l])
    return np.maximum(-np.linalg.eigvalsh((S + np.swapaxes(S, -1, -2)) / 2)[..., 0], 0).max(1)


def cells(s, C, Phi, scan=(0., 1.2, 1.7, 2.5, 4., 8., 16., 40.), pfs=(0., 1e-3, .01, .05, .2), tvs=(0., .1, 1.), check=False, eta=ETA):
    """matrices of all cells of a strip for the density C (cell, point, 6, 6);  eta nu |D2 psi|^2 is the viscous part of the reserve"""
    h1, hs = s.r1 - s.r0, np.diff(s.tk)
    visc = eta * nu * s.r ** -2.
    out, info = [], []
    k = np.array([0, 2, s.nq - 3, s.nq - 1])
    sub = (k[:, None] * s.nq + k).ravel()
    base = need(C, 1)
    ph, phr, phq, e = Phi
    for j in range(s.m):
        fields = [(ph[j][:, None], phr[j][:, None], phq[j][:, None], e[j].min())]
        M, d = cell(C[j], s.w[j], s.gq, h1, hs[j], visc[j], base[j], np.zeros(1), fields, scan, pfs, tvs, sub=sub, check=check)
        out.append(M)
        info.append(d)
    return out, info


if __name__ == '__main__':
    runs = [(p.split(':')[0], float(v)) for p in sys.argv[1].split(';') for v in p.split(':')[1].split(',')]
    groups = list(dict.fromkeys(g for g, _ in runs))
    setmesh(RXY if 'xy' in groups else None)
    F = flow2.orbit()
    Sol = None
    if 'near' in groups:
        import dual2
        Sol = dual2.Solutions()
    print(grid.NS, 'strips,', sum(len(m) - 1 for m in grid.MESH), 'cells; runs', runs, flush=True)
    t0 = time.time()
    check = bool(int(os.environ.get('MESHTEST', '0')))
    state = {r: [np.zeros((0, 0)), 0, None] for r in runs}          # matrix on the line, number of negative pivots, smallest quality
    t1 = time.time()
    for i in range(grid.NS):
        r0 = np.exp(grid.rho[i])
        s = Strip(F, grid.rho[i], grid.rho[i + 1], grid.MESH[i], nq=8, ns=16, Sol=Sol if r0 < LAST * (1 - 1e-9) else None)
        if not check:
            ns, nl, nu_, T, up = strip_maps(i)
        shared = None
        line = []
        for g in groups:
            N, Qm, Phi = steady_xy(s) if g == 'xy' else steady(s, g)
            plain = g != 'xy' and abs(np.einsum('...ii', Qm)).max() < 1e-13 * np.einsum('...ii', N).max() and s.p(SIGMA[g]).min() > 1 - 1e-9          # no weights here
            for f in [v for h, v in runs if h == g]:
                st = state[g, f]
                if st[1]:
                    continue
                try:
                    if plain and shared is not None:
                        Ms, D = shared
                    else:
                        Ms, D = cells(s, N - (0 if plain else Qm / f), Phi, check=check, eta=ETA * (ETAXY if g == 'xy' else 1))
                        if plain:
                            shared = Ms, D
                except Failed as err:
                    print('   %s s = %g: r = %.5g: %s' % (g, f, r0, err), flush=True)
                    st[1] = -1
                    continue
                q = min(d['quality'] for d in D)
                line.append('%.2f' % q)
                st[2] = q if st[2] is None else min(q, st[2])
                if check:
                    if q < .2:
                        k = int(np.argmin([d['quality'] for d in D]))
                        print('   %s s = %g: r = %.5g .. %.5g theta %.4g .. %.4g  %s' % (g, f, r0, np.exp(grid.rho[i + 1]), s.tk[k], s.tk[k + 1], {a: float('%.3g' % b) for a, b in D[k].items()}), flush=True)
                    continue
                neg = sum(d['neg'] for d in D)
                n = ns + nl + nu_
                A = np.zeros((n, n))
                A[ns:ns + nl, ns:ns + nl] = st[0]
                for (cols, t), M in zip(T, Ms):
                    A[np.ix_(cols, cols)] += t.T @ M @ t
                e = ns + nl
                d = 1 / np.sqrt(np.maximum(abs(np.diag(A)[:e]), 1e-300))
                D_, B = A[:e, :e] * d * d[:, None], A[:e, e:] * d[:, None]
                try:
                    X = cho_solve(cho_factor(D_, lower=True), B)
                except np.linalg.LinAlgError:
                    w, U = np.linalg.eigh((D_ + D_.T) / 2)
                    neg += int((w < 0).sum())
                    X = U @ ((U.T @ B) / w[:, None])
                S = A[e:, e:] - B.T @ X
                st[0] = (S + S.T) / 2
                if neg:
                    st[1] = neg
                    print('   %s s = %g: %d negative pivots at r = %.5g .. %.5g' % (g, f, neg, r0, np.exp(grid.rho[i + 1])), flush=True)
        if i % 10 == 0 or i == grid.NS - 1:
            print('r < %-9.5g cells %d  quality %s   %.0f s' % (np.exp(grid.rho[i + 1]), s.m, ' '.join(line), time.time() - t0), flush=True)
    if not check:
        R = np.exp(grid.rho[-1])
        for g, f in runs:
            S, neg, q = state[g, f]
            if neg:
                print('%s s = %g: NOT positive (%s)' % (g, f, 'a cell failed' if neg < 0 else '%d negative pivots' % neg))
                continue
            if os.environ.get('SAVE'):
                np.savez('%s_%s_%g.npz' % (os.environ['SAVE'], g, f), S=S, line=grid.LINE[-1], keys=np.array([str(k[1:]) for k in up]), i=grid.NS - 1, s=f, R=R)
            free = int((np.linalg.eigvalsh(S) < 0).sum())
            A = S.copy()
            for th, w in ((173 / R ** .5, .7), (np.pi / 3, .3)):
                j = int(abs(grid.LINE[-1] - th).argmin())
                a = up.index((1, 'c', j, 0))
                A[a, a] += w * outside(R, grid.LINE[-1][j], *outside_constants(g, f, R))
            d = 1 / np.sqrt(np.diag(A))
            w = np.linalg.eigvalsh(A * d * d[:, None])
            print('%s s = %g: all pivots positive up to r = %.4g ; free data there: %d negative directions, with the terms of Lemma 6 %d (smallest eigenvalue %.1e) -> %s   [smallest quality %.3f]' % (
                g, f, R, free, int((w < 0).sum()), w[0], 'M IS POSITIVE: lambda <= %g' % f if w[0] > 0 else 'not positive', q), flush=True)
