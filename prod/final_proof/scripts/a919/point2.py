"""919, second program for condition (A), part 5: the form at a point without third derivatives (needed for cells).

  < L* z, J z > - |z|_+^2 = int u^T C(x) u drho dtheta,   u = (psi_rr, psi_rq, psi_qq, psi_r, psi_q, psi) x (functions of time)

(index r: d/drho, q: d/dtheta, rho = ln r).  Derivation, for z = curl psi = (psi_y, -psi_x), with a = r^-2 Psi_q, b = -r^-2 Psi_r
(so U.grad f = a f_r + b f_q), B z = - U.grad z + (grad U)^T z, and vectors multiplied by r:

  z + H z      :  nu |Hessian psi|^2 + z.(grad U) z + sum gam_k k Om |z_k|^2 + (B z).(H z)
                  (- int (U.grad z).z = 0;   H is antisymmetric, so the viscous term with H vanishes at each point)
  - T curl(eps phi),  phi = (d_t + U.grad) psi_T:  for z_T alone  - z_T,t + B z_T = - curl phi - W grad psi_T,  hence
                  eps |grad phi|^2 + eps W (psi_r phi_q - psi_q phi_r) - phi W eps_r psi_q - eps_rr phi^2 / 2
  viscosity    :  - nu Lap psi_T { Lap(eps phi) - eps (d_t + U.grad) Lap psi_T } + nu/2 (U.grad eps) (Lap psi_T)^2
  the rest     :  - < [T, B] z, curl(eps phi) >
and the same with (P0, eps0) instead of (T, eps).

This is my own derivation from the definition (it repeats Lemma 1 of 909, but no code is shared).
"""
import numpy as np
import flow2
from form2 import nu, Om, KF, ETA, C0, DEL, CH, gam, tau, eps, eps0, harmonic, product_tensor, d_tau, H_matrix, RE0

RR, RQ, QQ, R, Q, V = range(6)


class Cell:
    """flow and multiplier at nq x nq Gauss points of [r0,r1] x [q0,q1] (rho, theta), from values at ns x ns nodes"""

    def __init__(s, F, r0, r1, q0, q1, nq=8, ns=16, Fun=None):
        gq, wq = flow2.gauss(nq)
        gs = flow2.gauss(ns)[0]
        ID = flow2.interp_matrices(gs, gq, range(4))
        s.h1, s.h2, s.nq = r1 - r0, q1 - q0, nq
        h, g = s.h1 / 2, s.h2 / 2
        s.xi = gq
        rho, th = (r0 + r1) / 2 + h * gq, (q0 + q1) / 2 + g * gq
        rs = np.exp((r0 + r1) / 2 + h * gs)
        ths = (q0 + q1) / 2 + g * gs
        val = F.values(rs, ths)
        s.r, s.th = np.repeat(np.exp(rho), nq), np.tile(th, nq)
        s.w = h * g * np.outer(wq, wq).ravel()
        s.S = {}
        si, co = s.r * np.sin(s.th), s.r * np.cos(s.th)
        for i in range(4):
            for j in range(4 - i):
                v = np.einsum('xs,cst,yt->xyc', ID[i], val, ID[j], optimize=True).reshape(nq * nq, -1) / h ** i / g ** j
                if (i, j) in ((1, 0), (0, 1)):
                    s.dev = getattr(s, 'dev', {})
                    s.dev[i, j] = v[:, 0].copy()          # steady flow without the uniform stream
                v[:, 0] += (si, co, -si, -co)[j]
                s.S[i, j] = v
        s.e = [np.repeat(ID[d] @ eps(rs) / h ** d, nq) for d in range(3)]
        s.e0 = [np.repeat(ID[d] @ eps0(rs) / h ** d, nq) for d in range(3)]
        for e in (s.e, s.e0):                             # constant multiplier: no rounding noise in the derivatives
            if abs(e[1]).max() < 1e-10 * (1 + abs(e[0]).max()):
                e[1], e[2] = 0 * e[1], 0 * e[2]
        s.far = r1 > np.log(RE0) + 1e-9
        s.LM = None
        if Fun is not None and rs[0] < Fun.chi[1]:
            for _, p in Fun.parts:                        # the splines must not end inside the cell
                assert not np.exp(r0) * (1 + 1e-9) < p.top < np.exp(r1) * (1 - 1e-9), 'end of the functionals inside a cell'
            m = Fun.values(rs, ths)
            f = lambda i, j: np.einsum('xs,mcst,yt->xymc', ID[i], m, ID[j], optimize=True).reshape(nq * nq, Fun.n, -1) / h ** i / g ** j
            cut = Fun.cut(s.r)
            s.LM = (nu * cut / s.r ** 2)[:, None, None] * (f(2, 0) + f(0, 2))          # nu chi r^-2 Lo mu : (point, functional, component)



def mult(f, Ko, Ki):
    return np.tensordot(f, product_tensor(Ko, Ki), 1)


def add(X, Y, c=1.):
    """field X + c Y  (fields: dictionaries  derivative -> matrix (point, out, in))"""
    Z = dict(X)
    for g, m in Y.items():
        Z[g] = Z[g] + c * m if g in Z else c * m
    return Z


def left(M, X):
    return {g: M @ m for g, m in X.items()}


class Form:
    def __init__(s, n, Nc):
        s.C = np.zeros((n, 6, Nc, 6, Nc))

    def pair(s, X, Y, w=1.):
        """adds  w average(X Y)"""
        w = np.broadcast_to(w, s.C.shape[:1])[:, None, None]
        for g, x in X.items():
            for k, y in Y.items():
                m = min(x.shape[-2], y.shape[-2])                                     # the components beyond the smaller range are zero there
                P = np.swapaxes(np.broadcast_to(x[..., :m, :], (len(s.C), m, x.shape[-1])) * w, 1, 2) @ np.broadcast_to(y[..., :m, :], (len(s.C), m, y.shape[-1]))
                a, b = P.shape[1:]
                s.C[:, g, :a, k, :b] += P / 2
                s.C[:, k, :b, g, :a] += np.swapaxes(P, 1, 2) / 2


DIV = (1e7, 1.048576e9)                                   # radii between which the divergence below is switched on (used only with free data at the outer end)


def divergence(cell):
    """matrix (point, 5, 5) of  r^2 d/dx [ x (u1 psi_y^2 - W F psi_y) ],  F = (eps + eps0) U.grad psi,  for the steady harmonic (909, section 7).
    u1 = U1 - 1, W the vorticity, x(r) = 0 for r < DIV[0] and 1 for r > DIV[1].  Its integral over the whole exterior is zero."""
    S = {k: v[:, 0] for k, v in cell.S.items()}
    r, c, s = cell.r, np.cos(cell.th), np.sin(cell.th)
    t = np.clip(np.log(r / DIV[0]) / np.log(DIV[1] / DIV[0]), 0, 1)
    x, xr = t ** 3 * (10 - 15 * t + 6 * t * t), 30 * t * t * (1 - t) ** 2 / np.log(DIV[1] / DIV[0])          # and r dx/dr
    e, er = cell.e[0] + cell.e0[0], cell.e[1] + cell.e0[1]

    def second(f):
        """xx, xy, yy derivatives times r^2, for f given by rows (f_rr, f_rq, f_qq, f_r, f_q)"""
        a, b, d = f[0] - f[3], f[1] - f[4], f[2] + f[3]
        return c * c * a - 2 * c * s * b + s * s * d, c * s * (a - d) + (c * c - s * s) * b, s * s * a + 2 * c * s * b + c * c * d
    P = np.array([S[2, 0], S[1, 1], S[0, 2], S[1, 0], S[0, 1]])
    Pxx, Pxy, _ = second(P)
    U1, U2 = (s * P[3] + c * P[4]) / r, -(c * P[3] - s * P[4]) / r
    u1 = (s * cell.dev[1, 0] + c * cell.dev[0, 1]) / r
    W = -(S[2, 0] + S[0, 2]) / r ** 2
    Wr = -(S[3, 0] + S[1, 2] - 2 * (S[2, 0] + S[0, 2])) / r ** 2
    Wq = -(S[2, 1] + S[0, 3]) / r ** 2
    Wx = (c * Wr - s * Wq) / r
    n = len(r)
    I = np.zeros((5, n, 5))
    for i in range(5):
        I[i, :, i] = 1.
    m = lambda f, v: f[:, None] * v
    yy = lambda f, v: (m(s, v[3]) + m(c, v[4])) if f == 'y' else (m(c, v[3]) - m(s, v[4]))
    psi_x, psi_y = m(1 / r, yy('x', I)), m(1 / r, yy('y', I))
    a, b, d = I[0] - I[3], I[1] - I[4], I[2] + I[3]
    q = 1 / r ** 2
    psi_xx = m(q * c * c, a) - m(2 * q * c * s, b) + m(q * s * s, d)
    psi_xy = m(q * c * s, a - d) + m(q * (c * c - s * s), b)
    phi = m(U1, psi_x) + m(U2, psi_y)
    phi_x = m(U1, psi_xx) + m(U2, psi_xy) + m(q * Pxy, psi_x) - m(q * Pxx, psi_y)
    o = lambda f, u, v: f[:, None, None] * u[:, :, None] * v[:, None]
    D = o(c * xr / r * u1 + x * q * Pxy, psi_y, psi_y) - o(c * xr / r * W * e, phi, psi_y) + o(2 * x * u1, psi_y, psi_xy) \
        - o(x * (Wx * e + W * c * er / r), phi, psi_y) - o(x * W * e, phi_x, psi_y) - o(x * W * e, phi, psi_xy)
    return r[:, None, None] ** 2 * (D + np.swapaxes(D, 1, 2)) / 2


def matrix(cell, K):
    """C (point, 6, Nc, 6, Nc)  and the list of the pairs (phi field, components) that may need a penalty"""
    S, r = cell.S, cell.r
    q = (r ** -2.)[:, None]
    Nc = 2 * K + 1
    n = len(r)
    F = Form(n, Nc)
    I = np.eye(Nc)
    a, b = q * S[0, 1], -q * S[1, 0]
    ar, aq = q * (S[1, 1] - 2 * S[0, 1]), q * S[0, 2]
    br, bq = -q * (S[2, 0] - 2 * S[1, 0]), -q * S[1, 1]
    aL = q * (S[2, 1] - 4 * S[1, 1] + 4 * S[0, 1] + S[0, 3])
    bL = -q * (S[3, 0] - 4 * S[2, 0] + 4 * S[1, 0] + S[1, 2])
    hrr, hrq, hqq = q * (S[2, 0] - S[1, 0]), q * (S[1, 1] - S[0, 1]), q * (S[0, 2] + S[1, 0])
    W = -(hrr + hqq)
    H1, H2, H3 = {RR: I, R: -I}, {RQ: I, Q: -I}, {QQ: I, R: I}
    v = nu * q[:, 0]
    for X, c in ((H1, 1), (H2, 2), (H3, 1)):
        F.pair(X, X, c * (1 - ETA) * v)
    # z.(grad U) z
    G = lambda f: mult(f, K, K)
    F.pair({Q: I}, {R: G(hrr), Q: G(hrq)})
    F.pair({R: -I}, {R: G(hrq), Q: G(hqq)})
    c = np.array([gam(harmonic(i)) * harmonic(i) * Om * (1 - CH) - C0 * (harmonic(i) > 0) for i in range(Nc)])
    F.pair({R: I}, {R: np.diag(c)})
    F.pair({Q: I}, {Q: np.diag(c)})

    def Bz(Ko, Ki):
        """r (B z) as a field: components <= Ko from psi with components <= Ki"""
        M = lambda f: mult(f, Ko, Ki)
        A_, B_ = M(a), M(b)
        rad = {RQ: -A_, Q: A_ + M(hrq), QQ: -B_, R: -B_ + M(hrr)}
        ang = {RR: A_, R: -A_ + M(hrq), RQ: B_, Q: -B_ + M(hqq)}
        return rad, ang

    if K > 2:
        Hm = H_matrix(K)
        rad, ang = Bz(K, K)
        F.pair(rad, {Q: Hm})
        F.pair(ang, {R: -Hm})
    phis = []

    def part(T_in, T_out, KT, KTo, e, Kw):
        """the part of J with the multiplier T (diagonal; T_in: components <= KT of the test field, T_out: components <= KTo of its image) and eps = e"""
        NT = 2 * KT + 1
        Id = np.eye(NT)
        M = lambda f, Ko=Kw: mult(f, Ko, KT) @ T_in
        Dt = np.zeros((2 * Kw + 1, NT))
        Dt[:NT] = Om * d_tau(KT) @ T_in
        ph = {V: Dt, R: M(a), Q: M(b)}
        phr = {R: Dt + M(ar), Q: M(br), RR: M(a), RQ: M(b)}
        phq = {Q: Dt + M(bq), R: M(aq), RQ: M(a), QQ: M(b)}
        if not np.any(Dt):
            del ph[V]
        Tr, Tq, TL = {R: T_in}, {Q: T_in}, {RR: T_in, QQ: T_in}
        F.pair(phr, phr, (1 - DEL) * e[0])
        F.pair(phq, phq, (1 - DEL) * e[0])
        MW = lambda X: {g: mult(W, Kw, KT) @ m for g, m in X.items()}
        F.pair(MW(Tr), phq, e[0])
        F.pair(MW(Tq), phr, -e[0])
        if np.any(e[1]):
            F.pair(MW(Tq), ph, -e[1])
            F.pair(ph, ph, -e[2] / 2)
        ML = lambda f: mult(f, KT, KT) @ T_in
        X = {RR: 2 * ML(a) + 2 * ML(ar), QQ: 2 * ML(a) + 2 * ML(bq), RQ: 2 * ML(aq + br), R: ML(aL), Q: ML(bL)}
        F.pair(TL, X, -v * e[0])
        if np.any(e[1]):
            F.pair(TL, phr, -2 * v * e[1])
            F.pair(TL, ph, -v * e[2])
            F.pair({RR: Id @ T_in, QQ: Id @ T_in}, {RR: ML(a), QQ: ML(a)}, v * e[1] / 2)
        # commutator  [T, B] z = T (B z) - B (T z)
        r1, a1 = Bz(KTo, K)
        nTo = 2 * KTo + 1
        r2, a2 = Bz(Kw, KT)
        No = 2 * Kw + 1

        def comm(x, y):
            Z = {}
            for g in set(x) | set(y):
                m = np.zeros((n, No, Nc))
                if g in x:
                    m[:, :nTo] += T_out @ x[g]
                if g in y:
                    m[:, :, :NT] -= y[g] @ T_in
                Z[g] = m
            return Z
        vr, va = comm(r1, r2), comm(a1, a2)
        F.pair(vr, phq, -e[0])
        F.pair(va, phr, e[0])
        if np.any(e[1]):
            F.pair(va, ph, e[1])
        phis.append((ph, phr, phq, e))

    KT = min(K, 5)
    T = np.diag([tau(harmonic(i)) for i in range(11)])
    part(T[:2 * KT + 1, :2 * KT + 1], T, KT, 5, cell.e, KT + KF)
    if cell.far:
        part(np.eye(1), np.eye(1), 0, 0, cell.e0, KF)
    if cell.r.max() > DIV[0]:
        F.C[:, :5, 0, :5, 0] -= divergence(cell)
    return F.C, phis


if __name__ == '__main__':
    # test: the integral of u^T C u for random spline fields that vanish at both ends, against form2.strip (from the definition)
    import sys, form2
    P = form2.P
    r0, r1, K = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    if len(sys.argv) > 5:                                 # test of the divergence at smaller radii
        DIV = (float(sys.argv[5]), float(sys.argv[6]))
    rng = np.random.default_rng(2)
    Fl = flow2.orbit()
    tk = np.r_[0, .3, .7, 1.2, 1.8, 2.4, 2.8, np.pi] if r1 < 100 else np.r_[0, .01, .03, .1, .4, 1.2, 2.2, np.pi]
    fine = int(sys.argv[4]) if len(sys.argv) > 4 else 1   # finer cells
    tk = np.unique(np.concatenate([tk[:-1] + np.diff(tk) * j / fine for j in range(fine)] + [tk[-1:]]))
    rk = np.log(r0) + np.log(r1 / r0) * np.linspace(0, 1, 8 * fine + 1)
    if r0 < 400 < r1:
        rk[np.argmin(abs(rk - np.log(400.)))] = np.log(400.)
    m, nr, Nc = len(tk) - 1, len(rk) - 1 + P, 2 * K + 1
    u = rng.standard_normal((nr, m + P, Nc))
    u[:3 if r0 > 1 else 2] = 0
    u[-3:] = 0
    for c in range(Nc):
        s = 1 if harmonic(c) % 2 else -1
        for J in range(2):
            u[:, J, c], u[:, m + P - 1 - J, c] = s * u[:, P - 1 - J, c], s * u[:, m + J, c]
        if s < 0:
            u[:, 2, c] = u[:, m + 2, c] = 0
    A = A2 = 0.
    tt, tr = form2.angular_knots(tk), form2.radial_knots(rk)
    for i in range(len(rk) - 1):
        aa, nn, _ = form2.strip(Fl, rk, i, tk, K)
        x = u[i:i + P + 1]
        for d in range(-P, P + 1):
            J = np.arange(max(0, -d), min(m + P, m + P - d))
            A += np.einsum('ajc,abjce,bje->', x[:, J], (aa - nn)[:, :, J, d + P], x[:, J + d])
        for n in range(m):
            cell = Cell(Fl, rk[i], rk[i + 1], tk[n], tk[n + 1], nq=12, ns=14)
            C, _ = matrix(cell, K)
            BR = form2.all_bsplines(tr, i + P, np.unique(np.log(cell.r)), (0, 1, 2))
            BT = form2.all_bsplines(tt, n + P, cell.th[:cell.nq], (0, 1, 2))
            f = lambda p, q: np.einsum('xl,yj,ljc->xyc', BR[p], BT[q], u[i:i + P + 1, n:n + P + 1]).reshape(-1, Nc)
            U = np.stack([f(2, 0), f(1, 1), f(0, 2), f(1, 0), f(0, 1), f(0, 0)], 1)
            A2 += np.einsum('q,qgc,qgchd,qhd->', cell.w, U, C, U, optimize=True)
    print('r %g .. %g, harmonics <= %d:  definition %.12g   form at a point %.12g   relative difference %.1e' % (r0, r1, K, A, A2, abs(A2 / A - 1)))
