"""920, part 3: lower bounds of  lambda = max Q/N  for the steady groups: the largest eigenvalue in a space of quintic splines (test fields).
usage: below1.py GROUP[,GROUP..] [h] [m]        h: factor for all mesh widths;  env RMAX (default 1e7), AMIN, OUT"""
import os, sys, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from formM import *
import form2
from form2 import P, all_bsplines, angular_knots, radial_knots, fold

RMAX = float(os.environ.get('RMAX', '1e7'))
AMIN = float(os.environ.get('AMIN', '2e-4'))              # smallest angular interval at theta = 0


def graded(a, b, h0, h1, q=1.35):
    """points of [a,b] with widths h0 at a, growing by the factor q up to h1"""
    t, h = [a], h0
    while t[-1] < b - 1e-12:
        t.append(t[-1] + h)
        h = min(h * q, h1)
    t = np.array(t)
    return a + (t - a) * (b - a) / (t[-1] - a)


def radial(h):
    """knots in rho; r = 120.22 (kink of eps''), 250 (Lemma 14), 400 (eps0) are knots"""
    P_ = [(1., 3., .05), (3., 100., .07), (100., XS, .05), (XS, RXY, .05), (RXY, 400., .05), (400., 5000., .06), (5000., 1e5, .12), (1e5, 1e6, .1), (1e6, RMAX, .25)]
    t = [0.]
    for a, b, w in P_:
        if b > RMAX:
            b = RMAX
        if b <= a:
            break
        n = int(np.ceil(np.log(b / a) / (w * h)))
        t += list(np.log(a) + np.log(b / a) * np.arange(1, n + 1) / n)
    return np.array(t)


def angular(h):
    a = graded(0., .5, AMIN * h, .045 * h)
    b = np.linspace(.5, np.pi - .5, int(np.ceil((np.pi - 1) / (.09 * h))) + 1)
    c = np.pi - graded(0., .5, 4e-3 * h, .05 * h)[::-1]
    return np.r_[a, b[1:], c[1:]]


def assemble(F, rk, tk, groups, Sol, nq=7, ns=12, prefix=''):
    """sparse matrices N[g], Q[g] on the splines that vanish with their first derivative at r = 1 and with three derivatives at the outer end"""
    m, nr = len(tk) - 1, len(rk) - 1 + P
    tt, tr = angular_knots(tk), radial_knots(rk)
    O = fold(m)[0]                                        # odd functions of theta: extended index -> dof, signs
    dof = np.array([np.argmax(abs(v)) if abs(v).max() > 0 else -1 for v in O])
    sg = np.array([v[np.argmax(abs(v))] if abs(v).max() > 0 else 0. for v in O])
    nd = O.shape[1]
    first, last = 2, nr - 4
    out = {g: ([], []) for g in groups}
    I, J = [], []
    gq = flow2.gauss(nq)[0]
    BT = np.array([all_bsplines(tt, n + P, (tk[n] + tk[n + 1]) / 2 + (tk[n + 1] - tk[n]) / 2 * gq, (0, 1, 2)) for n in range(m)])            # cell, order, q, j
    ext = np.arange(m)[:, None] + np.arange(P + 1)
    dv, sv = dof[ext], sg[ext]
    for i in range(len(rk) - 1):
        BR = all_bsplines(tr, i + P, (rk[i] + rk[i + 1]) / 2 + (rk[i + 1] - rk[i]) / 2 * gq, (0, 1, 2))
        s = Strip(F, rk[i], rk[i + 1], tk, nq=nq, ns=ns, Sol=Sol if np.exp(rk[i]) < 12441 and 'near' in groups else None)
        B = np.stack([np.einsum('xl,nyj->nxylj', BR[a], BT[:, b]).reshape(m, nq * nq, -1) for a, b in ((2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0))], 2)          # cell, point, 6, basis
        for g in groups:
            N, Q_, _ = steady_xy(s) if g == 'xy' else steady(s, g)
            for X, L in zip((N, Q_), out[g]):
                Y = (X * s.w[..., None, None]) @ B
                L.append((np.swapaxes(B.reshape(m, -1, B.shape[-1]), 1, 2) @ Y.reshape(m, -1, B.shape[-1])))
        l = np.repeat(i + np.arange(P + 1), P + 1)
        ok = (l >= first) & (l <= last)
        k = np.where(ok & (np.tile(dv, (1, P + 1)) >= 0), (l - first) * nd + np.tile(dv, (1, P + 1)), -1)
        I.append(np.repeat(k[:, :, None], k.shape[1], 2))
        J.append(np.repeat(k[:, None, :], k.shape[1], 1))
    I, J = np.concatenate(I).ravel(), np.concatenate(J).ravel()
    s2 = np.tile(sv, (1, P + 1))
    s2 = np.tile((s2[:, :, None] * s2[:, None, :]), (len(rk) - 1, 1, 1)).ravel()
    ok = (I >= 0) & (J >= 0)
    n = (last - first + 1) * nd
    return {g: [sp.csc_matrix((np.concatenate(L).ravel()[ok] * s2[ok], (I[ok], J[ok])), (n, n)) for L in out[g]] for g in groups}, (first, nd, dof, sg)


def top(N, Q_, k=3):
    d = 1 / np.sqrt(N.diagonal())
    D = sp.diags(d)
    N, Q_ = (D @ N @ D).tocsc(), (D @ Q_ @ D).tocsc()
    lu = sla.splu(N, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0., options=dict(SymmetricMode=True))
    w, v = sla.eigsh(Q_, k=k, M=N, Minv=sla.LinearOperator(N.shape, lu.solve), which='LA', tol=1e-7)
    o = np.argsort(-w)
    return w[o], D @ v[:, o]


if __name__ == '__main__':
    groups = sys.argv[1].split(',')
    h = float(sys.argv[2]) if len(sys.argv) > 2 else 1.
    t0 = time.time()
    F = flow2.orbit()
    Sol = None
    if 'near' in groups:
        import dual2
        Sol = dual2.Solutions()
    rk, tk = radial(h), angular(h)
    M, (first, nd, dof, sg) = assemble(F, rk, tk, groups, Sol)
    print('%d radial and %d angular intervals, %d unknowns, matrices %.0f s' % (len(rk) - 1, len(tk) - 1, M[groups[0]][0].shape[0], time.time() - t0), flush=True)
    res = {}
    for g in groups:
        w, v = top(*M[g])
        x = v[:, 0].reshape(-1, nd)
        # where the maximiser lives: share of Q and N by radial function
        qx = (v[:, 0] * (M[g][1] @ v[:, 0])).reshape(-1, nd).sum(1)
        c = np.cumsum(qx) / qx.sum()
        R_ = np.exp(np.r_[[rk[0]] * P, rk, [rk[-1]] * P])[first + 3:]
        print('%-5s lambda >= %.5f   (next %.4f %.4f)   half of Q inside r = %.4g, 10 per cent %.4g, 90 per cent %.4g   %.0f s' % (g, w[0], w[1], w[2], *[R_[np.searchsorted(c, q)] for q in (.5, .1, .9)], time.time() - t0), flush=True)
        res[g] = w
        res[g + '_v'] = v
    if os.environ.get('OUT'):
        np.savez(os.environ['OUT'], rk=rk, tk=tk, **res)
