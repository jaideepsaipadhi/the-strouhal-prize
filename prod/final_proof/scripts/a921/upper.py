"""921: second upper bound for one harmonic of a residual, from the nodal values of g_k = rho_k r^2 Theta_x (dumps of the first program).

usage: upper.py F k [N]            orbit: files F_g<k>.npy, F_aux<k>.npz in DIR (against_first/dump_orbit.py)
       upper.py i k [N]            solution x_i: files x<i>_g<k>.npy, x<i>_aux<k>.npz (against_first/dump_solutions.py)
env DIR (/tmp/w921) ; FILTER=d: only the part of g with Legendre degree >= d in one of the two variables on every cell (size of the interpolation error)
    EXT: length of the additional cells beyond R_k ; CHUNK: modes at a time"""
import os, sys, time
import numpy as np
import modal as M

BINS = [1, 2, 5, 10, 20, 30, 45, 60, 80, 100, 150, 200, 300, 450, 700, 1000, 1500, 2000, 3000, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e12]


def legendre_filter(m, d):
    """nodal values -> nodal values of the part with Legendre degree < d"""
    s = np.polynomial.legendre.leggauss(m)[0]
    V = np.polynomial.legendre.legvander(s, m - 1)
    return V[:, :d] @ np.linalg.inv(V)[:d]


def loads(g, kn, ax, k, m, N, ang, filt=None, rows=8):
    """G: (cells, m, N+1) loads of the modes ; tail: per node, sum over n > N of |G_n|^2/(n^2-1)^2 (upper bound) ; low: the first modes in double precision"""
    E, nx = len(g) // m, ang.nx
    s = np.polynomial.legendre.leggauss(m)[0]
    G, low = np.empty((E, m, N + 1), np.complex64), np.empty((E, m, min(N + 1, 48)), complex)
    tail, energy, neg = np.empty((E, m)), np.empty((E, m)), 0.
    n = np.arange(N + 1)
    sg = (-1.) ** n
    for a in range(0, E, rows):
        b = min(E, a + rows)
        v = np.asarray(g[a * m:b * m])
        v = v.astype(complex if np.iscomplexobj(v) else float)
        if filt is not None:
            q = v.reshape(b - a, m, nx, m)
            lo = np.einsum('ab,ebjd,cd->eajc', filt, q, filt, optimize=True)
            v = (q - lo).reshape(v.shape)
        rho = (kn[a:b, None] + np.diff(kn[a:b + 1])[:, None] * (1 + s) / 2).ravel()
        c = ang(rho, v, k % 2 == 1)
        en = ang.energy(rho, v)
        rest = np.pi / 2 * en - (abs(c[:, 1:]) ** 2).sum(1) - (.5 * abs(c[:, 0]) ** 2 if k % 2 else 0.)
        neg = min(neg, (rest / np.maximum(en, 1e-300)).min())
        t = np.sqrt(np.maximum(rest, 0.)) / N ** 2 / (1 - 1. / N ** 2)
        if filt is None:
            A = ax[a * m:b * m]
            z = abs(A).sum(1)
            if k % 2:
                c += A[:, :1] - sg * A[:, 1:]
                t += z / (3. * N ** 3) ** .5 * 1.0001
            else:
                c += n * (sg * A[:, 1:] - A[:, :1])
                t += z / N ** .5 * 1.0001
            # sharper: with the second antiderivative R of g in theta   sum_(n > N) |G_n|^2/n^4 = (pi/2) int |R|^2 - sum_(1 <= n <= N) |G_n|^2/n^4
            R2, D2 = ang.second_antiderivative(rho, v, A[:, 0], A[:, 1], k % 2 == 1)
            q = np.pi / 2 * R2 - ((abs(c[:, 1:]) / n[1:] ** 2) ** 2).sum(1)
            t = np.minimum(t, np.sqrt(np.maximum(q, 0.) + 1e-14 * R2) / (1 - 1. / N ** 2))
            if k:                                         # or with the other part of the norm:  C0^(-1) sum |G_n|^2/n^2 , in the same normalisation (r^2/(eta nu) t^2)
                q = np.pi / 2 * D2 - ((abs(c[:, 1:]) / n[1:]) ** 2).sum(1)
                t = np.minimum(t, np.sqrt((np.maximum(q, 0.) + 1e-14 * D2) / M.KAPPA2) * np.exp(-rho))
        G[a:b] = c.reshape(b - a, m, -1)
        low[a:b] = c[:, :low.shape[2]].reshape(b - a, m, -1)
        tail[a:b] = (t * t).reshape(b - a, m)
        energy[a:b] = en.reshape(b - a, m)
    return G, low, tail, energy, neg


def run(g, kn, ax, k, m, N, nx=104, outer=None, point=None, filt=None, verbose=True, ext=None, chunk=64):
    """kn: edges of the cells that carry g ; outer: (edges of further cells beyond kn[-1], loads G (cells, m, N+1) there, point load at the last of them (N+1)), from outside.py
    point: load (N+1) on the circle r = R_k instead of the products outside
    returns dict with A2 (part with W), C2 (part with phi): squares, in the normalisation of |F_k|"""
    t0 = time.time()
    G, low, tail, energy, neg = loads(g, kn, ax, k, m, N, M.Angular(nx, m, N), filt)
    t1 = time.time()
    E = len(kn) - 1
    jump = None if point is None else {E: point}
    if outer is not None:
        ko, Go, last = outer
        assert abs(ko[0] - kn[-1]) < 1e-12
        kn, G, low = np.r_[kn, ko[1:]], np.concatenate([G, Go.astype(G.dtype)]), np.concatenate([low, Go[:, :, :low.shape[2]]])
        jump = {len(kn) - 1: last}
    E1 = len(kn) - 1
    if k:                                                                         # additional cells outside, without load
        R, L = np.exp(kn[-1]), float(os.environ.get('EXT', '60')) if ext is None else ext
        kn = np.r_[kn, np.log(R + L * np.arange(1, 31) / 30.)]
    Q = M.Radial(kn, m)
    byn, An, Cn = np.zeros((N + 1, 2)), np.zeros(Q.E), np.zeros(Q.E)
    n_, info0 = 0 if k % 2 else 1, {}
    while n_ <= N:
        n1 = n_ + 1 if n_ == 0 or (n_ == 1 and k == 0) else min(N + 1, n_ + chunk)
        n = np.arange(n_, n1)
        X = np.zeros((Q.E, m, len(n)), complex if k else float)
        src = low if n1 <= low.shape[2] else G
        X[:E1] = src[:, :, n_:n1] if k else src[:, :, n_:n1].real
        A, C, info = M.mode_bounds(Q, X, n, k > 0, None if jump is None else {e: v[n_:n1] for e, v in jump.items()})
        A, C = M.full_norm2(k, A, n_ == 0), M.full_norm2(k, C, n_ == 0)
        byn[n_:n1, 0], byn[n_:n1, 1] = A.sum(0), C.sum(0)
        An += A.sum(1)
        Cn += C.sum(1)
        if n_ == 0:
            info0 = dict(total_force=complex(info['tot'][0]), q0=complex(info['q0'][0]))
        if n_ == 1 and k == 0:
            info0 = dict(momentum=info['momentum'][:, 0, 0].real)
        n_ = n1
    Tn = M.full_norm2(k, (Q.dr[:E] * Q.r2[:E] * tail).sum(1) / M.EN)
    res = dict(k=k, N=N, A2=An.sum() + Tn.sum(), C2=Cn.sum(), tail2=Tn.sum(), byn=byn, kn=kn, An=An, Cn=Cn, Tn=Tn, neg=neg, **info0)
    if verbose:
        rl = np.exp(kn[:-1])
        f = lambda v, lo, hi: v[:len(v)][(rl[:len(v)] >= lo * (1 - 1e-9)) & (rl[:len(v)] < hi * (1 - 1e-9))].sum() ** .5
        print('k=%d N=%d: W part %.4e (modes > N: %.2e) , phi part %.3e ; loads %.0f s, radial problems %.0f s ; largest negative rest %.1e' % (k, N, res['A2'] ** .5, res['tail2'] ** .5, res['C2'] ** .5, t1 - t0, time.time() - t1, neg))
        print('   by radius (W|modes > N|phi): ' + ' '.join('%g:%.1e|%.0e|%.0e' % (lo, f(An, lo, hi), f(Tn, lo, hi), f(Cn, lo, hi)) for lo, hi in zip(BINS[:-1], BINS[1:]) if lo < rl[-1]))
        nb = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192]
        print('   by n (W|phi): ' + ' '.join('%d:%.1e|%.0e' % (a, byn[a:b, 0].sum() ** .5, byn[a:b, 1].sum() ** .5) for a, b in zip(nb[:-1], nb[1:]) if a <= N), flush=True)
    return res


if __name__ == '__main__':
    DIR = os.environ.get('DIR', '/tmp/w921')
    name, k = sys.argv[1], int(sys.argv[2])
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    pre = '%s/%s' % (DIR, 'F' if name == 'F' else 'x' + name)
    g, a = np.load('%s_g%d.npy' % (pre, k), mmap_mode='r'), np.load('%s_aux%d.npz' % (pre, k))
    m = 16 if name == 'F' else 12
    E = len(g) // m
    d = int(os.environ.get('FILTER', '0'))
    r = run(g, a['kn'][:E + 1], a['ax'], k, m, N, filt=legendre_filter(m, d) if d else None, chunk=int(os.environ.get('CHUNK', '64')))
    print('   bound without the parts at and beyond r = R_k: %.4e' % (r['A2'] + r['C2']) ** .5, {q: r[q] for q in ('total_force', 'q0') if q in r})
