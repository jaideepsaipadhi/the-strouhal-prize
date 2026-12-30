"""919: the residuals of 914 (orbit) and 915 (solutions x_i), compared at single points.

First program: g_k = rho_k r^2 Theta_x at its Gauss nodes (dumps of rig9.py and rigc.py, made by against_first/dumps.sh).
Here: the vorticity equation, evaluated from values of the stream functions (flow2.py, dual2.Solutions) in extended precision, on
the cell of the solver that contains the node: 16 x 16 points, derivatives of the interpolating polynomial.

   orbit:      d_t w(U) + U.grad w(U) - nu Lap w(U)
   solution i: d_t w(X) + U.grad w(X) + X.grad w(U) - nu Lap (w(X) - chi w(mu_i)) + d_i Omega d_tau w(U)

usage: check_residual.py DUMP.npz i harmonics [number of points [worst points to print]] ; check_residual.py DUMP F ... for the orbit (files DUMP_gr0.npy, ...)
env NPOINTS: points per direction, RANGE=r0,r1: radii, CENTER: only points in the middle part of a cell.  For the harmonic 0 of the orbit the rounding errors of the fourth
derivatives are as large as the residual, except with NPOINTS=11 CENTER=.4 and 8 < r < 40, where the residual is largest."""
import os, sys
import numpy as np
import flow2, dual2 as d
from flow2 import angle_scale, D as DD, PI
from form2 import nu, Om

LD = np.longdouble
NU, OM = LD(4) / 100, LD(Om)
NT = 72
tau = 2 * PI * np.arange(NT) / NT
TT = lambda K: np.array([np.ones(NT, LD)] + [f(k * tau) * np.sqrt(LD(2)) for k in range(1, K + 1) for f in (np.cos, np.sin)])
TF, TX, TA = TT(17), TT(11), TT(34)
n = int(os.environ.get('NPOINTS', '16'))


def legendre(m, x, order):
    """P_0 .. P_m and their derivatives up to the given order at the points x: (order + 1, len(x), m + 1), extended precision"""
    x = np.asarray(x, LD)
    P = np.zeros((order + 1, len(x), m + 1), LD)
    P[0, :, 0] = 1
    P[0, :, 1] = x
    for j in range(1, m):
        P[0, :, j + 1] = ((2 * j + 1) * x * P[0, :, j] - j * P[0, :, j - 1]) / (j + 1)
    for q in range(1, order + 1):
        P[q, :, 1] = 1 if q == 1 else 0
        for j in range(1, m):
            P[q, :, j + 1] = P[q, :, j - 1] + (2 * j + 1) * P[q - 1, :, j]
    return P


g = np.polynomial.legendre.leggauss(n)[0].astype(LD)
for _ in range(3):                                        # Gauss nodes in extended precision
    q_ = legendre(n, g, 1)
    g = g - q_[0, :, n] / q_[1, :, n]
wg = 2 / ((1 - g * g) * legendre(n, g, 1)[1, :, n] ** 2)
TO = (2 * np.arange(n) + LD(1))[:, None] / 2 * legendre(n - 1, g, 0)[0].T * wg              # values at the nodes -> Legendre coefficients
matrices = lambda x, order: [p @ TO for p in legendre(n - 1, x, order)]
DN = matrices(g, 2)


def dtau(w):
    return np.array([LD(0)] + [s * q * w[c] for q in range(1, (len(w) + 1) // 2) for s, c in ((1, 2 * q), (-1, 2 * q - 1))])


def vorticity(v, r):
    """omega, d_rho omega, d_theta omega, Laplacian of omega from the derivatives v(i,j) of a stream function"""
    e = 1 / (r * r)
    L, Lr, Lt, LL = v(2, 0) + v(0, 2), v(3, 0) + v(1, 2), v(2, 1) + v(0, 3), v(4, 0) + 2 * v(2, 2) + v(0, 4)
    return -e * L, -e * (Lr - 2 * L), -e * Lt, -e * e * (LL - 4 * Lr + 4 * L)


def residual(F, S, Fun, i, rho, th, p0, p1, q0, q1):
    """all components of the residual at the point (rho = ln r, theta) in the cell [p0,p1] x [q0,q1], and the largest term"""
    hr, hq = (p1 - p0) / 2, (q1 - q0) / 2
    r = np.exp(rho)
    R, T = np.exp((p0 + p1) / 2 + hr * g), (q0 + q1) / 2 + hq * g
    A, B = matrices([(rho - (p0 + p1) / 2) / hr], 4), matrices([(th - (q0 + q1) / 2) / hq], 4)
    dv = lambda V: (lambda a, b: np.array([A[a][0] @ v @ B[b][0] for v in V]) / hr ** a / hq ** b)
    e = 1 / (r * r)
    p = dv(F.values(R, T))
    op, opr, opt, opl = vorticity(p, r)
    Pr, Pt = p(1, 0), p(0, 1)
    Pr[0] += r * np.sin(th)
    Pt[0] += r * np.cos(th)
    t = lambda a, W: a @ W[:len(a)]
    if i is None:
        terms = [(TA @ (e * (t(Pt, TF) * t(opr, TF) - t(Pr, TF) * t(opt, TF)))) / NT, OM * dtau(op), -NU * opl]
    else:
        x = dv(S.values(R, T)[i])
        ox, oxr, oxt, oxl = vorticity(x, r)
        Xr, Xt = x(1, 0), x(0, 1)
        terms = [(TA @ (e * (t(Pt, TF) * t(oxr, TX) - t(Pr, TF) * t(oxt, TX) + t(Xt, TX) * t(opr, TF) - t(Xr, TX) * t(opt, TF)))) / NT, OM * dtau(ox), -NU * oxl, LD(S.d[i]) * dtau(op)]
        if r < Fun.chi[1]:
            M = Fun.values(R, T)[i]
            c = -(Fun.cut(R) / R ** 2)[:, None]
            wm = dv([c * (DN[2] @ v / hr ** 2 + v @ DN[2].T / hq ** 2) for v in M])
            terms.append(NU * e * (wm(2, 0) + wm(0, 2)))
    out, big = np.zeros(69, LD), np.zeros(69, LD)
    for a in terms:
        out[:len(a)] += a
        big[:len(a)] = np.maximum(big[:len(a)], abs(a))
    return out, big


def theta_x(r, x):
    """theta and d theta / d x at the radius r"""
    C = angle_scale(np.array([r], LD))[0]
    K = (PI / C - (1 - DD)) / DD
    c = max(np.log(2 * K) + np.log(max(np.log(2 * K), 1.)), LD(.5))
    for _ in range(100):
        c -= (c + np.log1p(-np.exp(-2 * c)) - np.log(LD(2)) - np.log(c) - np.log(K)) / (1 / np.tanh(c) - 1 / c)
    return C * ((1 - DD) * x + DD * np.sinh(c * x) / c), C * ((1 - DD) + DD * np.cosh(c * x))


if __name__ == '__main__':
    sol = None if sys.argv[2] == 'F' else int(sys.argv[2])
    z = np.load(sys.argv[1]) if sol is not None else dict(kn=np.load(sys.argv[1] + '_kn.npy'))
    KS = [int(k) for k in sys.argv[3].split(',')]
    N = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    F, S, Fun = flow2.orbit(), d.Solutions(), flow2.functionals()
    kn, rng = z['kn'], np.random.default_rng(1)
    rmin, rmax = [float(v) for v in os.environ.get('RANGE', '1,1e9').split(',')]
    center = float(os.environ.get('CENTER', '1'))
    m = 16 if sol is None else 12
    s = np.polynomial.legendre.leggauss(m)[0]
    knots = np.unique(np.round(np.concatenate([p.kr for p in F.parts] + ([p.kr for _, p in S.parts] + [p.kr for _, p in Fun.parts] if sol is not None else [])), 13))
    for k in KS:
        G = np.stack([np.load(sys.argv[1] + '_g%s%d.npy' % (a, k)) for a in 'rm']) if sol is None else z['g%d' % k]
        G = G if k else G[:1]
        top = min(np.exp(kn[-1]), {**d.ENDS, 0: 1e9}[k]) * .97
        nx = G.shape[2] // m
        rel, cnt, top_g = [], 0, abs(G).max()
        while cnt < N:
            r0 = np.exp(rng.uniform(np.log(rmin), np.log(min(top, rmax))))
            e = int(np.searchsorted(kn, np.log(r0))) - 1
            a, j = int(rng.integers(m)), int(rng.integers(nx * m))
            if e < 0 or e * m + a >= G.shape[1]:
                continue
            rho, x = LD(kn[e]) + (LD(kn[e + 1]) - LD(kn[e])) * (1 + LD(s[a])) / 2, (j // m + (1 + LD(s[j % m])) / 2) / nx
            r = np.exp(rho)
            th, tx = theta_x(r, x)
            u = int(np.searchsorted(knots, float(rho)))
            if max(abs(2 * (float(rho) - knots[u - 1]) / (knots[u] - knots[u - 1]) - 1), abs(s[j % m])) > center:
                continue
            v, b = residual(F, S, Fun, sol, rho, th, LD(knots[u - 1]), LD(knots[u]), theta_x(r, LD(j // m) / nx)[0], theta_x(r, LD(j // m + 1) / nx)[0])
            c = [0] if k == 0 else [2 * k - 1, 2 * k]
            f = r * r * tx
            mine = v[c] * f * (1 if k == 0 else np.array([1, -1]) * 2 ** -.5)
            his = G[:, e * m + a, j]
            ring = abs(G[:, e * m:e * m + m]).max()
            term = b[c].max() * f
            dif = abs(mine - his).max()
            rel.append([float(q) for q in (dif / ring, dif / term, ring / term, r, th, dif, ring, term)])
            cnt += 1
        rel = np.array(rel)
        name = 'orbit,' if sol is None else 'x_%d,' % sol
        print('%s harmonic %2d, %d points %.3g < r < %.0f:  largest difference %.1e, largest residual %.1e ;  difference / largest residual on the ring: median %.1e, 90%% of the points below %.1e, largest %.1e'
              % (name, k, N, rmin, min(top, rmax), rel[:, 5].max(), top_g, np.median(rel[:, 0]), np.sort(rel[:, 0])[int(.9 * N) - 1], rel[:, 0].max()), flush=True)
        for q in rel[np.argsort(-rel[:, 0])][:int(sys.argv[5]) if len(sys.argv) > 5 else 0]:
            print('      r = %.4g, theta = %.4g: difference %.1e, largest residual on the ring %.1e, largest term %.1e' % (q[3], q[4], q[5], q[6], q[7]))
