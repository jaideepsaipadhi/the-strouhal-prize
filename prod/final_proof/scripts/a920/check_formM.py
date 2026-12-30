"""920, check of formM.py against the definition.  At a point the forms depend only on the values of psi and its first and second derivatives, so random
numbers are taken for them, at every Gauss point.  Then z, D_t(T psi), J z, S, the weights ... are computed as vectors in Cartesian coordinates at 64 times of
the period, from the text of 917, and the averages are compared with u^T N u and u^T Q u."""
import sys
import numpy as np
import formM
from formM import *

F = flow2.orbit()
try:
    import dual2
    Sol = dual2.Solutions()
except Exception:
    Sol = None
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
NT = 96
TF = timefunctions(KF, NT)


def cart(s, D):
    """Cartesian derivatives f_x, f_y, f_xx, f_xy, f_yy from the derivatives in rho, theta (dict (i,j) -> array (cell, point, ...))"""
    ex = lambda v: v.reshape(v.shape + (1,) * (D[1, 0].ndim - 2))
    c, si, r = ex(np.cos(s.th)), ex(np.sin(s.th)), ex(s.r)
    fx, fy = (c * D[1, 0] - si * D[0, 1]) / r, (si * D[1, 0] + c * D[0, 1]) / r
    a, b, d = D[2, 0] - D[1, 0], D[1, 1] - D[0, 1], D[0, 2] + D[1, 0]
    return fx, fy, (c * c * a - 2 * c * si * b + si * si * d) / r ** 2, (c * si * (a - d) + (c * c - si * si) * b) / r ** 2, (si * si * a + 2 * c * si * b + c * c * d) / r ** 2


def project(f, k0, factor=None):
    """keeps the harmonics <= k0 of a function of time (last axis), times factor(k); with gam: multiplies by 1 - i gam_k sgn k"""
    g = np.fft.rfft(f, axis=-1)
    k = np.arange(g.shape[-1])
    g = g * np.where(k <= k0, 1, 0) * (np.array([factor(j) for j in k]) if factor else 1)
    return np.fft.irfft(g, NT, axis=-1)


def definition(s, u, K, steady_group=None):
    """N and Q (without r^2) from the definition"""
    names = dict(zip(((2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0)), np.moveaxis(u, 2, 0)))
    T = timefunctions(K, NT)
    P = {k: v @ T for k, v in names.items()}              # psi and derivatives as functions of time
    dt = lambda f: project(f, NT // 2 - 1, lambda k: 1j * k * Om)
    Tm = lambda f: project(f, 5, tau)
    fl = {k: v @ TF[:v.shape[-1]] for k, v in s.S.items()}
    if steady_group:
        fl = {k: np.repeat(v[..., :1], NT, -1) for k, v in s.S.items()}
    Px, Py, Pxx, Pxy, Pyy = cart(s, fl)
    U1, U2 = 1 + Py, -Px
    px, py, pxx, pxy, pyy = cart(s, P)
    E, E0 = s.E[0][..., None], s.E0[0][..., None]
    c, si = np.cos(s.th)[..., None], np.sin(s.th)[..., None]
    r = s.r[..., None]
    Ex, Ey, E0x, E0y = c * s.E[1][..., None] / r, si * s.E[1][..., None] / r, c * s.E0[1][..., None] / r, si * s.E0[1][..., None] / r

    def material(f):
        """D_t f and its gradient for f given by (f, f_x, f_y, f_xx, f_xy, f_yy)"""
        f, fx, fy, fxx, fxy, fyy = f
        return (dt(f) + U1 * fx + U2 * fy, dt(fx) + Pxy * fx - Pxx * fy + U1 * fxx + U2 * fxy, dt(fy) + Pyy * fx - Pxy * fy + U1 * fxy + U2 * fyy)
    allp = (P[0, 0], px, py, pxx, pxy, pyy)
    fT = material([Tm(f) for f in allp])
    f0 = material([np.repeat(f.mean(-1, keepdims=True), NT, -1) for f in allp])
    mean = lambda f: f.mean(-1)
    z1, z2 = py, -px
    N = mean(ETA * nu * (pxx ** 2 + 2 * pxy ** 2 + pyy ** 2))
    k = np.arange(NT // 2 + 1)
    en = lambda f: (abs(np.fft.rfft(f, axis=-1)) ** 2 * np.where((k == 0) | (k == NT // 2), 1, 2)) / NT ** 2          # energy of the harmonics
    res = np.array([(C0 if j else 0) + .04 * gam(j) * j * Om for j in k])
    N = N + ((en(z1) + en(z2)) * res).sum(-1)
    if steady_group:
        A2, B2 = [(v ** 2).sum(-1) for v in (np.concatenate(cart(s, {k: v[..., 1:] for k, v in s.S.items()})[:2], -1), np.concatenate([w for w in (lambda q: (q[2], q[3], q[3], q[4]))(cart(s, {k: v[..., 1:] for k, v in s.S.items()}))], -1))]
        q = SIGMA[steady_group] / (DEL * s.E[0] * (A2 / (ETA * nu) + B2 / C0) + 1e-300)
        p = q / (1 + q)
    else:
        p = 1.
    N = N + DEL * p * s.E[0] * mean(fT[1] ** 2 + fT[2] ** 2) + DEL * s.E0[0] * mean(f0[1] ** 2 + f0[2] ** 2)
    H = lambda f: project(f, NT // 2 - 1, lambda k: 1 - 1j * gam(k))
    mean0 = lambda f: np.repeat(f.mean(-1, keepdims=True), NT, -1)
    v1 = H(z1) - Tm(E * fT[2] + Ey * fT[0]) - mean0(E0 * f0[2] + E0y * f0[0])
    v2 = H(z2) + Tm(E * fT[1] + Ex * fT[0]) + mean0(E0 * f0[1] + E0x * f0[0])
    if steady_group:
        chi = Tm(P[0, 0]) - E * fT[0] - E0 * f0[0]
        return N, v1[..., 0], v2[..., 0], chi[..., 0]
    S11, S12 = Pxy, (Pyy - Pxx) / 2
    Q = -formM.KS * mean(S11 * (v1 ** 2 - v2 ** 2) + 2 * S12 * v1 * v2)
    # the norms s_j:  the harmonic l of S as a multiplication operator: maximum over time
    Sl = [np.sqrt((project(S11, l) - (project(S11, l - 1))) ** 2 + (project(S12, l) - project(S12, l - 1)) ** 2).max(-1) for l in range(1, KF + 1)]
    sj = [sum(Sl[j - 1:]) for j in range(1, 7)]
    ev = en(v1) + en(v2)
    Q = Q + formM.KS * (sj[5] * ev[..., 0] + sum(LAMBDA[j - 1] * sj[5 - j] * ev[..., j] for j in range(1, 6)))
    if s.r.max() > R2:
        t = 1 - S5(np.log(s.r / R2) / np.log(100.))[0]
        e = E + E0
        Q = Q + formM.KS * (1 - t) * 2 * S12[..., 0] * py.mean(-1) * ((e * f0[1] + (Ex + E0x) * f0[0]).mean(-1))
    return N, Q


worst = 0
for r, tk in ((1.3, np.linspace(0, np.pi, 5)), (9., np.linspace(0, np.pi, 6)), (80., np.r_[0, .1, .4, 1.3, 2.5, 3., np.pi]), (190., np.r_[0, .1, .2, .4, 1.3, 2.5, 3., np.pi]), (290., np.r_[0, .1, .2, .4, 1.3, 2.5, 3., np.pi]),
              (520., np.r_[0, .05, .1, .4, 1.3, 3.1, np.pi]), (2100., np.r_[0, .05, .1, .4, 1.3, 3.1, np.pi]), (3.1e5, np.r_[0, .003, .01, .4, 1.3, 3.1, np.pi]), (8e6, np.r_[0, .0003, .001, .4, 1.3, 3.1, np.pi])):
    s = Strip(F, np.log(r), np.log(r) + .03, tk, nq=4, ns=16, Sol=Sol if r < 12000 else None)
    out = []
    for g in ('near', 'boxa', 'boxb', 'far'):
        N, Qm, _ = steady(s, g)
        u = rng.standard_normal(s.r.shape + (6,)) * np.exp(rng.uniform(-3, 3, s.r.shape + (6,)))
        n, a, b, x = definition(s, u[..., None], 0, g)
        # the integrands of the text, written out
        X, y = s.r * np.cos(s.th), s.r * np.sin(s.th)
        (A, A1, AA), (B, B1, BB) = box(X, y)
        ze = 1 - A * B
        u1, u2, u1y, A2, B2 = s.velocity()
        K = 1 - S5(np.log(s.r / R2) / np.log(3.))[0]
        t = TJ[g]
        if g == 'boxa':
            q = abs(A1) * (B * a + B1 * x) ** 2 / t['t1'] + 4 * A * B1 ** 2 * b ** 2 / t['t3'] + nu ** 2 * (x * -(AA * B + A * BB) + 2 * (-A1 * B * -b + -A * B1 * a)) ** 2 / t['t8']
        if g == 'boxb':
            g2 = (A1 * B) ** 2 + (A * B1) ** 2
            h2 = (AA * B) ** 2 + 2 * (A1 * B1) ** 2 + (A * BB) ** 2
            q = (2 * (3 * A1 * B * b) ** 2 + 2 * (AA * B * x) ** 2) / t['t2'] + A * y ** 2 * BB ** 2 * b ** 2 / t['t4'] + y ** 2 * AA ** 2 * B ** 2 * b ** 2 / t['t5'] + (u1 ** 2 + u2 ** 2) * (g2 + 2 * y ** 2 * h2) * (a * a + b * b) / t['t6'] + 2 * K * ze ** 2 * (u2 * a + u1 * b) ** 2 / t['t7']
        if g == 'far':
            e, d = quarter(s.r, 1400., 3.)
            q = 4 * K * (ze * (u1 * a - u2 * b)) ** 2 / t['t9'] + 4 * ze ** 2 * u1y ** 2 * a * a / t['t10'] + e ** 2 * (a * a / t['a'] + b * b / t['b']) + d ** 2 * (a * a / t['da'] + b * b / t['db'])
        if g == 'near':
            e, d = quarter(s.r, 250., 1.32)
            q = e ** 2 * (a * a / t['a1'] + b * b / t['b1']) + (a * a + b * b) * (d ** 2 / t['d1'] + A2 / t['A2'] + (s.M / t['MX'] if hasattr(s, 'M') else 0))
        f = lambda C: np.einsum('...i,...ij,...j', u, C, u)
        q = q * s.r ** 2
        e1, e2 = abs(f(N) / (n * s.r ** 2) - 1).max(), (abs(f(Qm) - q) / (abs(q).max() + 1e-300)).max()
        out.append('%s %.0e %.0e' % (g, e1, e2))
        worst = max(worst, e1, e2)
    N, Qm, _ = coupled(s)
    u = rng.standard_normal(s.r.shape + (6, 11)) * np.exp(rng.uniform(-3, 3, s.r.shape + (6, 1)))
    n, q = definition(s, u, 5)
    f = lambda C: np.einsum('...ic,...icjd,...jd', u, C, u)
    e1, e2 = abs(f(N) / (n * s.r ** 2) - 1).max(), (abs(f(Qm) - q * s.r ** 2) / (abs(f(N)))).max()
    worst = max(worst, e1, e2)
    print('r = %-8g relative differences (N, Q):  %s  V %.0e %.0e' % (r, '  '.join(out), e1, e2), flush=True)
print('largest difference %.1e' % worst)
