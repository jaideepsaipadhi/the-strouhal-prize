"""921: the products of the harmonics where harmonic k itself has ended.

For r > R_k (and everywhere for k > 17) harmonic k of the flow is zero or a potential flow, and the functional is
      - int f_k . grad zeta dA = int int { P zeta_rho + S zeta_theta } drho dtheta ,   P = r^-2 [Lo Psi  Psi_theta]_k ,  S = - r^-2 [Lo Psi  Psi_rho]_k ,   Lo = d_rho^2 + d_theta^2 ,
Psi the whole stream function (with the uniform stream), [.]_k the complex amplitude of harmonic k.  Only values of the stream functions are used (flow2 of 919); no nodal values of the first program.
Mode n:  P_n = int P t_n dtheta , S_n = int S t_n' dtheta , load G_n = S_n - d_rho P_n ; at the inner end the point load - P_n cancels the term on the circle that is left from r < R_k."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../a919'))
import flow2
from form2 import timefunctions

LEG = np.polynomial.legendre
KF, NT = 17, 72                                           # 72 times: exact for products of two harmonics <= 17
TF = timefunctions(KF, NT)
T2 = timefunctions(34, NT)


def angles(r, width=.7, reach=45.):
    """angular cells: |y| < reach with the given width, then growing"""
    t, h = [0.], width / r
    while t[-1] < np.pi:
        t.append(t[-1] + h)
        if t[-1] * r > reach:
            h = min(h * 1.35, .12)
        h = min(h, .12)
    t = np.array(t)
    return t * np.pi / t[-1]


class Products:
    def __init__(s, F, m=12, q=8, ns=12, low=False):
        s.F, s.m, s.q, s.ns = F, m, q, ns
        s.gm, s.wm = LEG.leggauss(m)
        s.gq, s.wq = LEG.leggauss(q)
        s.gs = LEG.leggauss(ns)[0]
        s.Dr, s.Dt = flow2.interp_matrices(s.gs, s.gm, range(3)), flow2.interp_matrices(s.gs, s.gq, range(3))
        s.ends = flow2.interp_matrices(s.gs, np.array([-1., 1.]), range(3))

    def fields(s, ra, rb, tk, edge=False):
        """P, S as functions of time at the nodes (time, x, angle);  edge: at the two ends of the strip instead of the nodes"""
        h, g, M = (rb - ra) / 2, np.diff(tk) / 2, len(tk) - 1
        c = (ra + rb) / 2
        ths = (((tk[:-1] + tk[1:]) / 2)[:, None] + g[:, None] * s.gs).ravel()
        V = s.F.values(np.exp(c + h * s.gs), ths).reshape(-1, s.ns, M, s.ns)[:2 * KF + 1]
        DR = s.ends if edge else s.Dr
        rho = c + h * (np.array([-1., 1.]) if edge else s.gm)
        d = lambda i, j: np.moveaxis(np.tensordot(np.tensordot(V, DR[i], (1, 1)), s.Dt[j], (2, 1)), 2, 1) / h ** i / g[None, None, :, None] ** j          # component, x, cell, y
        th = ((tk[:-1] + tk[1:]) / 2)[:, None] + g[:, None] * s.gq
        r = np.exp(rho)
        pr, pt, lo = d(1, 0), d(0, 1), d(2, 0) + d(0, 2)
        pr[0] += r[:, None, None] * np.sin(th)
        pt[0] += r[:, None, None] * np.cos(th)
        n = len(V)
        t = lambda f: np.tensordot(TF[:n], f.reshape(n, -1), (0, 0))
        lo = t(lo) * np.repeat(r ** -2., th.size)
        return (lo * t(pt)).reshape(NT, len(r), -1), (-lo * t(pr)).reshape(NT, len(r), -1), rho, th.ravel(), (g[:, None] * s.wq).ravel()

    @staticmethod
    def amplitude(f, k):
        """complex amplitude of harmonic k of a function of time"""
        if k == 0:
            return f.mean(0)
        a = np.tensordot(T2[2 * k - 1:2 * k + 1], f, (1, 0)) / NT
        return (a[0] - 1j * a[1]) / 2 ** .5

    def norms(s, ra, rb, tk, ks):
        """int |f_k|^2 dA over the strip (half plane), f_k = u omega"""
        P, S, rho, th, w = s.fields(ra, rb, tk)
        wr = s.wm * (rb - ra) / 2
        return [((abs(s.amplitude(P, k)) ** 2 + abs(s.amplitude(S, k)) ** 2) * w * wr[:, None]).sum() for k in ks]

    def loads(s, ra, rb, tk, ks, N):
        """dictionary k -> (G (m, N+1), P_n at the lower and the upper end, int |f_k|^2 dA over the strip for the modes above N)"""
        P, S, rho, th, w = s.fields(ra, rb, tk)
        n = np.arange(N + 1)
        a = np.multiply.outer(th, n)
        c, si = np.cos(a), np.sin(a)
        D = flow2.interp_matrices(s.gm, s.gm, (1,))[0] / ((rb - ra) / 2)
        ex = flow2.interp_matrices(s.gm, np.array([-1., 1.]), (0,))[0]
        out = {}
        for k in ks:
            t, dt = (c, -n * si) if k % 2 else (si, n * c)
            p, q = s.amplitude(P, k), s.amplitude(S, k)
            Pn, Sn = (p * w) @ t, (q * w) @ dt
            f = 2 / np.pi * np.where(n == 0, .5, 1.)
            rest = ((abs(p) ** 2 + abs(q) ** 2) @ w) - (abs(Pn) ** 2 + (abs(Sn) / np.maximum(n, 1)) ** 2) @ f
            out[k] = Sn - D @ Pn, ex @ Pn, (np.maximum(rest, 0) * s.wm).sum() * (rb - ra) / 2
        return out


def beyond(F, k, r0, r1=2e5, wake=os.environ.get('WAKE914', '/tmp/w914/ws27.npz')):
    """|f_k| (half plane) for r0 < r < r1 and k = 1, 2, 3, where f_k = u_k omega_0 with the potential tail  psi_k = sum c (r_m/r)^n cos or sin n theta  (the splines of flow2 end at r = 5600, the tails do not)"""
    z = np.load(wake)
    gs, w = LEG.leggauss(12)
    D0, D2 = flow2.interp_matrices(gs, gs, (0, 2))
    e = np.log(r0) + np.log(r1 / r0) * np.linspace(0, 1, int(np.log(r1 / r0) / .06) + 2)
    tot = 0.
    for a, b in zip(e[:-1], e[1:]):
        rho = (a + b) / 2 + (b - a) / 2 * gs
        r = np.exp(rho)
        tk = angles(np.exp(a), width=.25 * (.08 * np.exp(a)) ** .5, reach=8 * (.08 * np.exp(a)) ** .5)
        ths = (((tk[:-1] + tk[1:]) / 2)[:, None] + np.diff(tk)[:, None] / 2 * gs).ravel()
        V = F.values(r, ths)[0].reshape(12, -1, 12)
        lo = np.einsum('ab,bcd->acd', D2 / ((b - a) / 2) ** 2, V) + np.einsum('acd,ed->ace', V, D2) / (np.diff(tk)[None, :, None] / 2) ** 2
        u = sum(abs(c) * n * (rm / r) ** n / r for kk, n, c, rm in zip(z['tk'], z['tn'], z['tc'], z['trm']) if kk == k)          # |u_k| at most this
        W2 = (abs(lo / r[:, None, None] ** 2) ** 2 * (np.diff(tk)[:, None] / 2 * w)).sum((1, 2))
        tot += (u ** 2 * W2 * r ** 2 * w).sum() * (b - a) / 2
    return tot ** .5


if __name__ == '__main__':
    # norms of the products, by annuli:  2 C0^(-1/2) |f_k|_(r > R_k)  and the harmonics above 17
    F = flow2.orbit()
    kn = np.load(os.environ.get('DIR', '/tmp/w921') + '/F_aux1.npz')['kn']
    kn = kn[kn <= np.log(2600.4)]
    E = Products(F, m=6, q=8, ns=12)
    step = int(os.environ.get('STEP', '2'))
    kn = np.unique(np.r_[kn[::step], kn[-1]])
    ks = list(range(1, 35))
    A = np.array([E.norms(a, b, angles(np.exp(a)), ks) for a, b in zip(kn[:-1], kn[1:])])
    np.savez(os.environ.get('DIR', '/tmp/w921') + '/fk.npz', kn=kn, A=A)
    R = {k: float(np.load('%s/F_aux%d.npz' % (os.environ.get('DIR', '/tmp/w921'), k))['R']) for k in range(1, 18)}
    cum = lambda k, r: 2 / .002 ** .5 * A[kn[:-1] > np.log(r) - 1e-6, k - 1].sum() ** .5
    for k in range(1, 18):
        print('k = %2d  R_k = %-7.5g outside up to r = 2600: %.2e ; beyond 1.2 R_k: %.1e , 1.5 R_k: %.1e , 2 R_k: %.1e' % (k, R[k], cum(k, R[k]), cum(k, 1.2 * R[k]), cum(k, 1.5 * R[k]), cum(k, 2 * R[k])))
    print('harmonics 18-34: ' + ' '.join('%d:%.1e' % (k, cum(k, 1.)) for k in range(18, 35)) + ' ; all %.3e' % (4 / .002 * A[:, 17:].sum()) ** .5)
