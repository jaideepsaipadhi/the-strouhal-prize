"""923: the two versions of the far wake (localised part as a formula, 914 , or in splines, 915-917), with guaranteed maxima.
 The computation is that of ../a919/against_first/twoflows.py:  D = stream function of the second version minus the first at 14 x 14 Gauss nodes of every cell for r > R_0 , and the derivatives of its interpolant.
 New: every quantity is evaluated at 64 x 64 Chebyshev points of the cell.  D is a polynomial of degree 11 minus the function L (analytic ; the tail of its Chebyshev series beyond degree 13 is below 1e-17 , and |D| is of the size 1e-12 .. 1e-10),
 and all other factors are nearly constant on a cell.  So each quantity is a polynomial of degree at most 17 in each variable up to 1e-3 of its size, and by Ehlich and Zeller its maximum is at most  1.002 / cos(17 pi/128)^2  times the largest value at the points.
 usage: twoflows923.py  first,last  OUT.npy     (radial cells of the mesh of y_wake0 , only r > R_0 , first <= 535 or without the correction next to R_0) ;   twoflows923.py sum A.npy B.npy .."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here + '/../a908')
sys.path.insert(0, here + '/../a919')
sys.path.insert(0, here + '/../a919/against_first')
import numpy as np

COL = ['r', '|d| (eps/nu)^(1/2)', '|D_xy| rho^1.2', '|D_xy| r^2/eps', '|D_yy-D_xx|/2 r rho^0.6 eps^(-1/2)', 'eps^(1/2) rho^0.6 (|grad d|+|Lap D|)', 'eps |grad d|', 'nu^(1/2) eps rho^0.6 |grad Lap D|', '|d|', '|D|/r', 'L2 norm of d (squared, half plane)',
       'eps^(1/2) r rho^0.6 |d_x Lap D|', 'eps^(1/2) r^0.6 |Lap D|', 'eps^(1/2) rho^0.6 |W|', 'eps^(1/2) r rho^0.6 |W_x|', 'eps^(1/2) r^0.6 |W|']


def theta(s, div):
    """Lemma 2 of 919: the change of the form is at most  theta (0.3 a^2 + 0.2 b^2) ;  s: rows of the region ; div: with the exact divergence of 909 section 7"""
    m = s.max(0)
    n1, n2, n2x, n3, n4, n5, n6, n8, n9, cw, cwx, cw6 = m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[11], m[12], m[13], m[14], m[15]
    worst = 0
    for a in np.linspace(0, 1, 401):
        b = np.sqrt(1 - a * a)
        # D4 = |r^0.4 psi_xy| <= 2.51 b (eps >= 0.159 r^0.8 for r > R_0) and at most 8 per cent for the wake (|W| <= 4.3/r, and phi = 0 on the axis: factor 3.2 r^(-1/2) there) ; G = |rho^-0.6 psi_y| <= 5 D4 + 15 a (Lemma 4 of 909)
        D4 = 2.75 * b
        G, P = 5 * D4 + 15 * a, 1.02 * b                           # P = |eps^(1/2) psi_x / r|
        g = G + 2.6 * b                                            # |rho^-0.6 grad psi| , r rho^-0.6 <= 2.52 eps^(1/2)
        X, H = n1 * a + n4 * g, .2 * n1 * g                        # |eps^(1/2) grad h| , |eps^(1/2) h / r| ,  h = d.grad psi
        t = n2 * G ** 2 + n2x * P ** 2 + 2 * n3 * P * G            # strain
        t += 2 * b * X + X ** 2 + .32 * (2 * b * H + H ** 2)       # eps |grad phi|^2 , Lap eps phi^2
        t += 1.8 * b * n4 * g + (cw + n4) * g * (X + .8 * H)       # W grad^perp(eps phi).grad psi
        t += 6 * n5 * a * a + 1.5 * n6 * a * g + n1 * a * a + 1e-3 * a * (X + H)      # viscous terms
        if div:                                                    # d_x { chi (d_1 psi_y^2 - [w eps phi + (W + w) eps h] psi_y) } , |chi_x| <= 0.41 / r
            t += .41 * (.2 * n1 * G ** 2 + n4 * b * G + (cw + n4) * H * G) + n2 * G ** 2 + n1 * G * D4 + n8 * b * G + 1.8 * b * n4 * G + n9 * b * D4
            t += (cwx + n8) * H * G + (cw + n4) * (X + .8 * H) * G + (cw6 + n9) * H * D4
        worst = max(worst, t / (.3 * a * a + .2 * b * b))
    return worst


if sys.argv[1] == 'sum':
    a = np.concatenate([np.load(n) for n in sys.argv[2:]])
    a = a[np.argsort(a[:, 0])]
    for lo, hi in ((1, 2.0129e5), (2.013e5, 6e5), (6e5, 1e7), (1e7, 1e8), (1e8, 9.5726e8), (9.5726e8, 3.4e10), (3.4e10, 3e11)):
        s = a[(a[:, 0] >= lo * .999) & (a[:, 0] < hi)]
        if len(s):
            print('%.3g < r < %.3g :' % (lo, hi), ' ; '.join('%s %.1e' % (COL[c], s[:, c].sum() ** .5 if c == 10 else s[:, c].max()) for c in range(1, len(COL))))
            if hi < 1e9:
                print('      change of the form of (A) relative to 0.3 a^2 + 0.2 b^2, with the maxima of this region: %.3e' % theta(s, lo >= 9e6))
    sys.exit()
import absorb, geo914
from absorb import LD, WLD
import flow2
from check_residual import legendre, PI

W0 = dict(np.load('/tmp/w914/ws27.npz'))
wk = geo914.Wk(W0)
W = [WLD(W0, False, 0, wk.nlow), WLD(W0, False, wk.nlow + 1, 99)]
nu = .04


def explicit(rho, th, x, H=1):
    v = np.array([geo914._cut(np.array([geo914.FL(q) for q in wk.tab(geo914.arb_series([geo914.arb(float(u)), 1]), True)], LD)) for u in rho])
    o = H * v[:, 15:16] * (1 - x)
    r = np.exp(rho)[:, None] * np.ones(x.shape[1], LD)
    for p in range(2):
        i = v[:, 5 + 5 * p] > 0
        if i.any():
            o[i] += v[i, 5 + 5 * p][:, None] * W[p](r[i], th[i])
    return o


def spline(f):
    z = np.load(f)
    return flow2.Spline(z['c'][..., :1], z['rk'], int(z['nxi']), int(z['PD']), [0])


n = 14
g, w = np.polynomial.legendre.leggauss(n)
gl = g.astype(LD)
for _ in range(3):
    q_ = legendre(n, gl, 1)
    gl = gl - q_[0, :, n] / q_[1, :, n]
wl = 2 / ((1 - gl * gl) * legendre(n, gl, 1)[1, :, n] ** 2)
TO = (2 * np.arange(n) + LD(1))[:, None] / 2 * legendre(n - 1, gl, 0)[0].T * wl
D1 = legendre(n - 1, gl, 1)[1] @ TO
END = [p @ TO for p in legendre(n - 1, [LD(1)], 1)]
Y, I = spline('/tmp/w915/y_wake0.npz'), spline('/tmp/w914/i_wake0.npz')
kn = Y.kr
nx = len(Y.kx) - 1
ie = len(I.kr) - 1
R0 = LD(I.kr[-1])
assert abs(I.kr - kn[:ie + 1]).max() == 0


def jump(th):
    """formula minus spline at r = R_0 (value and d/drho at fixed theta): from the last radial cell of i_wake0"""
    h = LD(kn[ie]) - LD(kn[ie - 1])
    rho = ((LD(kn[ie - 1]) + h * (1 + gl) / 2)).astype(float).astype(LD)
    r = np.exp(rho)
    T = np.repeat(np.asarray(th, LD)[None], n, 0)
    X = flow2.to_x(r, T[0])
    v = explicit(rho, T, X) - I.values(r, T[0], X)[0][0]
    return (END[0] @ v)[0], (END[1] @ v)[0] * 2 / h


a, b = [int(v) for v in sys.argv[1].split(',')]
a = max(a, ie - 1)                                       # the spline is joined to the formula at r = 199,297 , inside of the radial cell ie - 1 of this mesh: both versions are compared on the whole cell
NF = int(os.environ.get('NF', '64'))
ch = np.cos(np.pi * (np.arange(NF) + LD(1) / 2) / NF)
IM = legendre(n - 1, ch, 0)[0] @ TO                      # Gauss nodes -> Chebyshev points
EZ = 1.002 / np.cos(17 * np.pi / (2 * NF)) ** 2
fine = lambda A: np.einsum('pa,ajc,sc->pjs', IM, A, IM)
rows = []
for e in range(a, min(b, len(kn) - 1)):
    h = LD(kn[e + 1]) - LD(kn[e])
    rho = (LD(kn[e]) + h * (1 + gl) / 2).astype(float).astype(LD)       # the table of the first program takes doubles
    r = np.exp(rho)
    x = ((np.arange(nx)[:, None] + (1 + gl) / 2) / nx).ravel()
    C = flow2.angle_scale(r)
    K = (PI / C - (1 - LD(flow2.D))) / LD(flow2.D)
    c = np.maximum(np.log(2 * K) + np.log(np.maximum(np.log(2 * K), 1)), LD(.5))
    for _ in range(60):
        c = c - (c + np.log1p(-np.exp(-2 * c)) - np.log(LD(2)) - np.log(c) - np.log(K)) / (1 / np.tanh(c) - 1 / c)
    th = C[:, None] * ((1 - LD(flow2.D)) * x + LD(flow2.D) * np.sinh(c[:, None] * x) / c[:, None])
    tx = C[:, None] * ((1 - LD(flow2.D)) + LD(flow2.D) * np.cosh(c[:, None] * x))
    X = np.repeat(x[None], n, 0)
    d = Y.values(r, th[0], X)[0][0] - explicit(rho, th, X)
    if e == ie:
        jm = jump(th[n // 2])
        print('jumps at R_0: value %.1e, d/drho %.1e' % (abs(jm[0]).max(), abs(jm[1]).max()))
    s = rho - R0
    if e > ie and 0 < s[0] < 1 and 'jm' not in globals():
        jm = jump(th[n // 2])
    if 0 < s[-1] < 1:                                         # correction of 914 (at fixed theta), here only its size: the jump as a function of theta at the middle radius
        d = d + jm[0] * ((1 + 2 * s) * (1 - s) ** 2)[:, None] + jm[1] * (s * (1 - s) ** 2)[:, None]
    T = tx.reshape(n, nx, n)
    TH = th.reshape(n, nx, n)
    Tr = np.einsum('ab,bjc->ajc', D1, TH) * 2 / h
    dq = lambda f: 2 * nx * np.einsum('cd,ajd->ajc', D1, f) / T
    dr = lambda f: 2 / h * np.einsum('ab,bjc->ajc', D1, f) - dq(f) * Tr
    f = d.reshape(n, nx, n)
    f1, f2 = dr(f), dq(f)
    f11, f12, f22 = dr(f1), dq(f1), dq(f2)
    L = f11 + f22
    L1, L2 = dr(L), dq(L)
    V = explicit(rho, th, X, 0).reshape(n, nx, n)                                    # the part of the wake that carries vorticity
    VL = dr(dr(V)) + dq(dq(V))
    dt = [fine(q) for q in (f, f1, f2, f11, f12, f22, L, L1, L2, VL, dr(VL), dq(VL))]
    f, f1, f2, f11, f12, f22, L, L1, L2, VL, VL1, VL2 = dt
    rr = np.exp(LD(kn[e]) + h * (1 + ch) / 2)[:, None, None]
    TH = fine(TH)
    si, co = np.sin(TH), np.cos(TH)
    A, B, G = f11 - f1, f12 - f2, f22 + f1
    xx, yy, xy = [q / rr ** 2 for q in (co ** 2 * A - 2 * si * co * B + si ** 2 * G, si ** 2 * A + 2 * si * co * B + co ** 2 * G, si * co * A + (co ** 2 - si ** 2) * B - si * co * G)]
    v = np.sqrt(f1 ** 2 + f2 ** 2) / rr
    grad = np.sqrt(xx ** 2 + yy ** 2 + 2 * xy ** 2)
    q = rr / 400
    ep = 4.25 + 20 * np.where(q > 1, q ** LD(.8) - 1 - LD(.8) * np.log(q), 0)
    y = rr * si
    ro = np.sqrt((rr * co) ** 2 + abs(y) ** (LD(10) / 3))
    lap = abs(xx + yy)
    gl_ = np.sqrt((L1 - 2 * L) ** 2 + L2 ** 2) / rr ** 3
    dx = lambda A, A1, A2: abs(co * (A1 - 2 * A) - si * A2) / rr ** 3            # |d/dx (A / r^2)|
    wt = 0 * TH
    mx = lambda z: float(z.max()) * EZ
    rows.append([float(np.exp(LD(kn[e]))), mx(v * np.sqrt(ep / nu)), mx(abs(xy) * ro ** LD(1.2)), mx(abs(xy) * rr ** 2 / ep), mx(abs(yy - xx) / 2 * rr * ro ** LD(.6) / np.sqrt(ep)), mx(np.sqrt(ep) * ro ** LD(.6) * (grad + lap)),
                 mx(ep * grad), mx(np.sqrt(LD(nu)) * ep * ro ** LD(.6) * gl_), mx(v), mx(abs(f) / rr), float((v ** 2 * wt).sum()),
                 mx(np.sqrt(ep) * rr * ro ** LD(.6) * dx(L, L1, L2)), mx(np.sqrt(ep) * rr ** LD(.6) * lap), mx(np.sqrt(ep) * ro ** LD(.6) * abs(VL) / rr ** 2), mx(np.sqrt(ep) * rr * ro ** LD(.6) * dx(VL, VL1, VL2)), mx(np.sqrt(ep) * rr ** LD(.6) * abs(VL) / rr ** 2)])
np.save(sys.argv[2], np.array(rows))
