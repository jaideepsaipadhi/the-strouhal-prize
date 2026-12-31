"""921: are the nodal values of the first program, the terms on the axis and the terms on the circle r = R_k put together correctly?

For test fields  zeta = B(ln r) sin n theta  (k even)  or  B cos n theta  (k odd),  B a smooth bump, the pairing with the residual is computed twice:
  weak:   int (N.z + nu omega omega_z)  from values of the stream functions (dual2.strip_vectors of 919: second program, no derivative of the vorticity)
  loads:  int G_n B drho  with the loads G_n of upper.loads (nodal values g_k of the first program + data on the axis), and for r > R_k the part of outside.py
usage: check_weak.py k n ra rb [more groups of four]"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../a919'))
import modal as M, upper
argv = sys.argv[1:]
sys.argv = ['x', '0', '2', '1']                          # dual2 reads its arguments on import only in its main part
import flow2, dual2
from form2 import KF

DIR = os.environ.get('DIR', '/tmp/w921')
F = flow2.orbit()


LD = np.longdouble


def _legendre(m, x, order):
    x = np.asarray(x, LD)
    P = np.zeros((order + 1, len(x), m + 1), LD)
    P[0, :, 0], P[0, :, 1] = 1, x
    for j in range(1, m):
        P[0, :, j + 1] = ((2 * j + 1) * x * P[0, :, j] - j * P[0, :, j - 1]) / (j + 1)
    for q in range(1, order + 1):
        P[q, :, 1] = 1 if q == 1 else 0
        for j in range(1, m):
            P[q, :, j + 1] = P[q, :, j - 1] + (2 * j + 1) * P[q - 1, :, j]
    return P


def _gauss(n):
    g = np.polynomial.legendre.leggauss(n)[0].astype(LD)
    for _ in range(3):
        q = _legendre(n, g, 1)
        g = g - q[0, :, n] / q[1, :, n]
    return g, 2 / ((1 - g * g) * _legendre(n, g, 1)[1, :, n] ** 2)


if os.environ.get('EXTENDED', '1') == '1':                # Gauss nodes and interpolation matrices in extended precision
    _q, _wq = _gauss(8)
    _s, _ws = _gauss(12)
    _T = (2 * np.arange(12) + LD(1))[:, None] / 2 * _legendre(11, _s, 0)[0].T * _ws
    dual2._gq, dual2._wq, dual2._gs, dual2._ID = _q, _wq, _s, [p @ _T for p in _legendre(11, _q, 2)]


def vectors(r0, r1, tk, k):
    """the part of dual2.strip_vectors that belongs to the flow: coefficients of zeta_rho, zeta_theta, Lo zeta at the quadrature points for harmonic k: (cos/sin, 3, x, cell, y)"""
    gq, wq, gs, ID, m = dual2._gq, dual2._wq, dual2._gs, dual2._ID, len(tk) - 1
    h, g = (r1 - r0) / 2, np.diff(tk) / 2
    rs, rq = np.exp((r0 + r1) / 2 + h * gs), np.exp((r0 + r1) / 2 + h * gq)
    ths = (((tk[:-1] + tk[1:]) / 2)[:, None] + g[:, None] * gs).ravel()
    V = F.values(rs, ths).reshape(-1, len(gs), m, len(gs))
    p = {o: np.tensordot(np.tensordot(V, ID[o[0]], (1, 1)), ID[o[1]], (2, 1)).swapaxes(1, 2) / h ** o[0] / g[None, None, :, None] ** o[1] for o in ((1, 0), (0, 1), (2, 0), (0, 2))}          # component, x, cell, y
    q = (rq ** -2.)[:, None, None]
    thq = ((tk[:-1] + tk[1:]) / 2)[:, None] + g[:, None] * gq
    L0 = p[2, 0] + p[0, 2]
    U1, U2 = p[1, 0].copy(), p[0, 1].copy()
    U1[0] += rq[:, None, None] * np.sin(thq)
    U2[0] += rq[:, None, None] * np.cos(thq)
    K = (len(V) - 1) // 2
    cs = [0] if k == 0 else [2 * k - 1, 2 * k]
    out = np.zeros((len(cs), 3) + L0.shape[1:], L0.dtype)
    t_ = 2 * flow2.PI * np.arange(72) / 72 if dual2._gq.dtype == LD else 2 * np.pi * np.arange(72) / 72
    T = np.array([np.ones(72, t_.dtype)] + [f(j * t_) * np.sqrt(t_.dtype.type(2)) for j in range(1, K + 1) for f in (np.cos, np.sin)])
    lt = np.tensordot(T, L0, (0, 0))
    for j, f in ((0, q * U2), (1, -q * U1)):
        out[:, j] = np.tensordot(T[cs], np.tensordot(T, f, (0, 0)) * lt, (1, 0)) / 72
    for c, a in enumerate(cs):
        if k:
            z = (k * dual2.Om * (p[1, 0][2 * k]), k * dual2.Om * p[0, 1][2 * k]) if c == 0 else (-k * dual2.Om * p[1, 0][2 * k - 1], -k * dual2.Om * p[0, 1][2 * k - 1])
            out[c, 0] += z[0]
            out[c, 1] += z[1]
        out[c, 2] += dual2.nu * q * L0[a]
    return out, rq, h


def bump(rho, a, b):
    """(1 - t^2)^6 on [a, b] and its derivatives in rho"""
    t = (2 * rho - a - b) / (b - a)
    c = 2 / (b - a)
    u = 1 - t * t
    return u ** 6, -12 * t * u ** 5 * c, (-12 * u ** 5 + 120 * t * t * u ** 4) * c * c


for k, n, ra, rb in zip(*[iter(argv)] * 4):
    k, n, ra, rb = int(k), int(n), float(ra), float(rb)
    aux = np.load('%s/F_aux%d.npz' % (DIR, k))
    g = np.load('%s/F_g%d.npy' % (DIR, k), mmap_mode='r')
    m = 16
    kn = aux['kn']
    E = len(g) // m
    ia, ib = int(abs(kn - np.log(ra)).argmin()), int(abs(kn - np.log(rb)).argmin())
    a, b = kn[ia], kn[ib]
    # loads
    N = max(64, n + 8)
    ang = M.Angular(104, m, N)
    e1 = min(ib, E)
    G, low, *_ = upper.loads(g[ia * m:e1 * m], kn[ia:e1 + 1], aux['ax'][ia * m:e1 * m], k, m, N, ang)
    s, w = np.polynomial.legendre.leggauss(m)
    rho = kn[ia:e1, None] + np.diff(kn[ia:e1 + 1])[:, None] * (1 + s) / 2
    dr = np.diff(kn[ia:e1 + 1])[:, None] / 2 * w
    val = (low if n < low.shape[2] else G)[:, :, n]
    I1 = (val * bump(rho, a, b)[0] * dr).sum()
    G0, low0, *_ = upper.loads(g[ia * m:e1 * m], kn[ia:e1 + 1], 0 * aux['ax'][ia * m:e1 * m], k, m, N, ang)
    I0 = ((low0 if n < low.shape[2] else G0)[:, :, n] * bump(rho, a, b)[0] * dr).sum()                       # without the terms on the axis
    size = np.sqrt((abs(val) ** 2 * dr).sum() * (bump(rho, a, b)[0] ** 2 * dr).sum())
    # weak form
    q_ = float(os.environ.get('FINER', '1'))              # all angular cells smaller by this factor
    fine = np.r_[0, np.geomspace(1e-3, .2, int(14 * q_)), np.linspace(.2, np.pi, int(2.95 / min(.06, 2.4 / max(n, 1)) * q_) + 1)[1:]]
    hmax = min(.06, 2.4 / max(n, 1)) / q_
    tk = [0.]
    for t in fine[1:]:
        c = int(np.ceil((t - tk[-1]) / hmax))
        tk += list(tk[-1] + (t - tk[-1]) * np.arange(1, c + 1) / c)
    tk = np.array(tk)
    I2 = 0.
    for i in range(ia, ib):
        u, rq, h = vectors(kn[i], kn[i + 1], tk, k)
        B0, B1, B2 = bump(np.log(rq), a, b)
        th = ((tk[:-1] + tk[1:]) / 2)[:, None] + np.diff(tk)[:, None] / 2 * dual2._gq
        t0, t1 = (np.cos(n * th), -n * np.sin(n * th)) if k % 2 else (np.sin(n * th), n * np.cos(n * th))
        W = (h * dual2._wq)[:, None, None] * np.diff(tk)[:, None] / 2 * dual2._wq                 # x, cell, y
        q = ((u[:, 0] * B1[:, None, None] * t0 + u[:, 1] * B0[:, None, None] * t1 + u[:, 2] * (B2 - n * n * B0)[:, None, None] * t0) * W).sum((1, 2, 3))
        I2 = I2 + (q[0] if k == 0 else (q[0] - 1j * q[1]) / 2 ** .5)
    print('k = %d, n = %d, %.4g < r < %.4g (R_k = %.5g): loads %s , weak form %s , difference/(size of the loads) %.1e , relative %.1e ;  the terms on the axis are %.0f per cent' % (k, n, np.exp(a), np.exp(b), aux['R'], np.array2string(np.array(complex(I1)), precision=6), np.array2string(np.array(complex(I2)), precision=6), abs(I1 - I2) / size, abs(I1 - I2) / abs(I1), 100 * abs(I1 - I0) / abs(I1)), flush=True)
