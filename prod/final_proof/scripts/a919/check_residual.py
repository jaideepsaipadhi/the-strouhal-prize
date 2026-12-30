"""919: the residuals of 914 (orbit) and 915 (solutions x_i), compared at single points.

First program: g_k = rho_k r^2 Theta_x at its Gauss nodes (dumps of rig9.py and rigc.py, made by against_first/dumps.sh).
Here: the vorticity equation, evaluated from values of the stream functions (flow2.py, dual2.Solutions) on a small patch of
14 x 14 points around the node, with derivatives of the interpolating polynomial.

   orbit:      d_t w(U) + U.grad w(U) - nu Lap w(U)
   solution i: d_t w(X) + U.grad w(X) + X.grad w(U) - nu Lap (w(X) - chi w(mu_i)) + d_i Omega d_tau w(U)

usage: check_residual.py DUMP i|F harmonics [number of points]"""
import sys
import numpy as np
import flow2, dual2 as d
from flow2 import gauss, interp_matrices, angle_scale, D as DD
from form2 import nu, Om

NT = 72
tau = 2 * np.pi * np.arange(NT) / NT
TT = lambda K: np.array([np.ones(NT)] + [f(k * tau) * 2 ** .5 for k in range(1, K + 1) for f in (np.cos, np.sin)])
TF, TX, TA = TT(17), TT(11), TT(34)
n = 14
g = gauss(n)[0]
DN = interp_matrices(g, g, range(3))


def dtau(w):
    return np.array([0.] + [s * q * w[c] for q in range(1, (len(w) + 1) // 2) for s, c in ((1, 2 * q), (-1, 2 * q - 1))])


def vorticity(v, r):
    """omega, d_rho omega, d_theta omega, Laplacian of omega from the derivatives v(i,j) of a stream function"""
    e = r ** -2.
    L, Lr, Lt, LL = v(2, 0) + v(0, 2), v(3, 0) + v(1, 2), v(2, 1) + v(0, 3), v(4, 0) + 2 * v(2, 2) + v(0, 4)
    return -e * L, -e * (Lr - 2 * L), -e * Lt, -e * e * (LL - 4 * Lr + 4 * L)


def residual(F, S, Fun, i, r, th, hr, ht):
    """all components of the residual at the point (r, theta), and the largest term"""
    lo = max(th - ht, 0.)
    q0, q1 = lo, lo + 2 * ht
    if q1 > np.pi:
        q0, q1 = np.pi - 2 * ht, np.pi
    y = 2 * (th - q0) / (q1 - q0) - 1
    R, T = np.exp(np.log(r) + hr * g), (q0 + q1) / 2 + (q1 - q0) / 2 * g
    hq = (q1 - q0) / 2
    A, B = interp_matrices(g, np.zeros(1), range(5)), interp_matrices(g, np.array([y]), range(5))
    dv = lambda V: (lambda a, b: np.einsum('a,cab,b->c', A[a][0], V, B[b][0]) / hr ** a / hq ** b)
    e = r ** -2.
    p = dv(F.values(R, T))
    op, opr, opt, opl = vorticity(p, r)
    Pr, Pt = p(1, 0), p(0, 1)
    Pr[0] += r * np.sin(th)
    Pt[0] += r * np.cos(th)
    t = lambda a, W: a @ W[:len(a)]
    if i is None:
        terms = [(TA @ (e * (t(Pt, TF) * t(opr, TF) - t(Pr, TF) * t(opt, TF)))) / NT, Om * dtau(op), -nu * opl]
    else:
        x = dv(S.values(R, T)[i])
        ox, oxr, oxt, oxl = vorticity(x, r)
        Xr, Xt = x(1, 0), x(0, 1)
        terms = [(TA @ (e * (t(Pt, TF) * t(oxr, TX) - t(Pr, TF) * t(oxt, TX) + t(Xt, TX) * t(opr, TF) - t(Xr, TX) * t(opt, TF)))) / NT, Om * dtau(ox), -nu * oxl, S.d[i] * dtau(op)]
        if r < Fun.chi[1]:
            M = Fun.values(R, T)[i]
            w = -(Fun.cut(R) / R ** 2)[:, None] * (np.einsum('xa,cab->cxb', DN[2], M) / hr ** 2 + np.einsum('yb,cab->cay', DN[2], M) / hq ** 2)
            wm = dv(w)
            terms.append(nu * e * (wm(2, 0) + wm(0, 2)))
    out, big = np.zeros(69), np.zeros(69)
    for a in terms:
        out[:len(a)] += a
        big[:len(a)] = np.maximum(big[:len(a)], abs(a))
    return out, big


def theta_x(r, x):
    C = angle_scale(np.array([r]))[0]
    K = (np.pi / C - (1 - DD)) / DD
    c = max(np.log(2 * K) + np.log(max(np.log(2 * K), 1.)), .5)
    for _ in range(100):
        c -= (c + np.log1p(-np.exp(-2 * c)) - np.log(2.) - np.log(c) - np.log(K)) / (1 / np.tanh(c) - 1 / c)
    return C * ((1 - DD) * x + DD * np.sinh(c * x) / c), C * ((1 - DD) + DD * np.cosh(c * x))


if __name__ == '__main__':
    z = np.load(sys.argv[1], allow_pickle=True)
    sol = None if sys.argv[2] == 'F' else int(sys.argv[2])
    KS = [int(k) for k in sys.argv[3].split(',')]
    N = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    F, S, Fun = flow2.orbit(), d.Solutions(), flow2.functionals()
    kn, rng = z['kn'], np.random.default_rng(1)
    if sol is None:
        gr, gm = z['gr'], z['gm']
        allk = [0, 1, 2, 3, 5, 8, 12, 16]
    m = 16 if sol is None else 12
    s = gauss(m)[0]
    for k in KS:
        G = np.stack([gr[allk.index(k)], gm[allk.index(k)]]) if sol is None else z['g%d' % k]
        G = G if k else G[:1]
        top = min(np.exp(kn[-1]), {**d.ENDS, 0: 1e9}[k]) * .97
        nx = G.shape[2] // m
        worst, worst2, big, rel, cnt = 0, 0, 0, [], 0
        while cnt < N:
            r0 = np.exp(rng.uniform(0, np.log(top)))
            e = int(np.searchsorted(kn, np.log(r0))) - 1
            a, j = int(rng.integers(m)), int(rng.integers(nx * m))
            if e < 0 or e * m + a >= G.shape[1]:
                continue
            r, x = np.exp(kn[e] + (kn[e + 1] - kn[e]) * (1 + s[a]) / 2), (j // m + (1 + s[j % m]) / 2) / nx
            th, tx = theta_x(r, x)
            v, b = residual(F, S, Fun, sol, r, th, min(.4 * (kn[e + 1] - kn[e]), .02), .4 * tx / 52)
            c = [0] if k == 0 else [2 * k - 1, 2 * k]
            f = r * r * tx
            mine = v[c] * f * (1 if k == 0 else np.array([1, -1]) * 2 ** -.5)
            his = G[:, e * m + a, j]
            ring = abs(G[:, e * m:e * m + m]).max()
            term = b[c].max() * f
            dif = abs(mine - his).max()
            rel.append((dif / ring, dif / term, ring / term, r, th))
            cnt += 1
        rel = np.array(rel)
        o = np.sort(rel[:, 0])
        print('%s harmonic %2d, %d points 1 < r < %.0f: difference / largest residual on the ring: median %.1e, 90%% %.1e, largest %.1e (r = %.3g, theta = %.3g) ; difference / largest term: largest %.1e ; residual / largest term: median %.1e'
              % ('orbit,' if sol is None else 'x_%d,' % sol, k, N, top, np.median(o), o[int(.9 * N)], o[-1], *rel[rel[:, 0].argmax(), 3:], rel[:, 1].max(), np.median(rel[:, 2])), flush=True)
