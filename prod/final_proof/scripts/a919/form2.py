"""919, second program for condition (A), part 2: the two quadratic forms on spline test fields.

Test field z = (psi_y, -psi_x).  Written from the definition of (A); Lemma 1 of 909 and the program of 909/916 are not used.

  A(psi) = < L* z, J z >  = < z, L J z >,    L v = v_t + U.grad v + v.grad U - nu Lap v
  N(psi) = |z|_+^2 = eta nu |grad z|^2 + sum_k (C0 + 0.04 gam_k k Om) |z_k|^2 + del int eps |grad phi|^2 + del int eps0 |grad phi0|^2

  J z   has the stream function   chi = psi + H psi - T (eps phi) - P0 (eps0 phi0),
  phi  = Om d/dtau (T psi) + U.grad (T psi),     phi0 = U.grad (P0 psi).

For divergence-free v = (chi_y, -chi_x) the identity  U.grad v + v.grad U = grad(U.v) - U x omega_v - v x omega_U  gives

  A = int { grad psi . grad chi_t + (Lap chi) U.grad psi + (Lap Psi) (psi_x chi_y - psi_y chi_x) + nu Lap psi Lap chi } dx.

In rho = ln r, theta (with  Lo = d2/drho2 + d2/dtheta2 = r^2 Lap,  dx = r^2 drho dtheta):

  A = int { (psi_r chi_t,r + psi_q chi_t,q) + Lo chi (a psi_r + b psi_q) + Z (psi_r chi_q - psi_q chi_r) + nu r^-2 Lo psi Lo chi } drho dtheta,
  a = r^-2 Psi_theta,  b = - r^-2 Psi_rho,  Z = r^-2 Lo Psi       (index r: d/drho, q: d/dtheta).

These are the only formulas that are used.  Third derivatives of psi occur in Lo chi.
Everything is integrated over the half plane 0 < theta < pi and averaged over the period; the whole plane gives twice that.
"""
import os, sys
import numpy as np
import flow2

nu, Om = .04, 0.3831607264698
ETA, C0, DEL, CH = .3, .002, .2, .04
KF = 17                                                  # time harmonics of the flow
P = 5                                                    # degree of the test splines
XS, RE0 = 120.22150469537108, 400.                       # eps is constant beyond XS, eps0 = 0 for r < RE0


def gam(k):
    return min(.022 * k, .7) * min(max((k - 2) / 4., 0.), 1.)


def tau(k):
    return (1., 1., 1., 1., .7, .35)[k] if k <= 5 else 0.


def eps(r):
    g = np.exp(-((r - 1) / 1.5) ** 2)
    return .06 * g + (1 - g) * (.25 + 4 * (1 - np.maximum(1 - r / XS, 0.) ** 2))


def eps0(r):
    q = np.maximum(r / RE0, 1.)
    return 20 * (q ** .8 - 1 - .8 * np.log(q))


def harmonic(c):
    return (c + 1) // 2


# ---- functions of time: components of 1, sqrt2 cos, sqrt2 sin, ...
def timefunctions(K, nt):
    t = 2 * np.pi * np.arange(nt) / nt
    return np.array([np.ones(nt)] + [2 ** .5 * f(k * t) for k in range(1, K + 1) for f in (np.cos, np.sin)])


def product_tensor(Ko, Ki, _cache={}):
    """G[d, o, i] = average of T_o T_d T_i :  multiplication by sum f_d T_d is the matrix  sum_d f_d G[d]"""
    if (Ko, Ki) not in _cache:
        nt = Ko + Ki + KF + 1
        T = timefunctions(max(Ko, Ki, KF), nt)
        _cache[Ko, Ki] = np.einsum('dt,ot,it->doi', T[:2 * KF + 1], T[:2 * Ko + 1], T[:2 * Ki + 1]) / nt
        _cache[Ko, Ki][abs(_cache[Ko, Ki]) < 1e-14] = 0
    return _cache[Ko, Ki]


def d_tau(K):
    """d/dtau:  (c, s) of harmonic k -> (k s, -k c)"""
    D = np.zeros((2 * K + 1,) * 2)
    for k in range(1, K + 1):
        D[2 * k - 1, 2 * k], D[2 * k, 2 * k - 1] = k, -k
    return D


def H_matrix(K):
    """(H z)_k = -i gam_k z_k for k > 0:  (c, s) -> (-gam s, gam c)"""
    M = np.zeros((2 * K + 1,) * 2)
    for k in range(1, K + 1):
        M[2 * k - 1, 2 * k], M[2 * k, 2 * k - 1] = -gam(k), gam(k)
    return M


# ---- splines of degree P on a knot vector that is continued beyond both ends
def all_bsplines(t, i, x, orders=(0, 1, 2, 3)):
    """the P+1 B-splines that are nonzero on [t[i], t[i+1]], with derivatives:  (order, points, function);  function m has the support t[i-P+m .. i+m+1]"""
    # local polynomial representation by the recursion, differentiated with the usual difference formula
    def val(p, x):
        N = [np.ones(len(x))]
        for d in range(1, p + 1):
            M = [np.zeros(len(x)) for _ in range(d + 1)]
            for m in range(d):
                lft, rgt = t[i + m + 1 - d], t[i + m + 1]
                M[m] = M[m] + (rgt - x) / (rgt - lft) * N[m]
                M[m + 1] = M[m + 1] + (x - lft) / (rgt - lft) * N[m]
            N = M
        return np.array(N)                                # (p+1, points): function m has first knot i-p+m

    def der(p, o):
        if o == 0:
            return val(p, x)
        L = der(p - 1, o - 1)                             # function m of degree p-1 has first knot i-p+1+m
        out = np.zeros((p + 1, len(x)))
        for m in range(p + 1):
            j = i - p + m
            if m >= 1:
                out[m] += p / (t[j + p] - t[j]) * L[m - 1]
            if m <= p - 1:
                out[m] -= p / (t[j + p + 1] - t[j + 1]) * L[m]
        return out
    return np.array([der(P, o).T for o in orders])


def angular_knots(inner):
    """break points 0 = t_0 < ... < t_m = pi, continued by reflection; the first knot of the list is number -P"""
    t = np.asarray(inner, float)
    return np.r_[-t[P:0:-1], t, 2 * np.pi - t[-2:-P - 2:-1]]


def radial_knots(rho):
    """clamped at both ends"""
    return np.r_[[rho[0]] * P, rho, [rho[-1]] * P]


# ---- angular dofs:  even functions (odd harmonics) and odd functions (even harmonics)
def fold(m):
    """matrices (extended index) x (dof) for the even and for the odd functions"""
    N = m + P
    c = (P - 1) // 2
    E, O = np.zeros((N, m + 1)), np.zeros((N, m - 1))
    for J in range(N):
        for sg, I in ((1, J), (-1, P - 1 - J), (-1, 2 * m + P - 1 - J)):
            if c <= I <= m + c and (sg == 1 or I != J):
                E[J, I - c] = 1.
            if c + 1 <= I <= m + c - 1 and (sg == 1 or I != J):
                O[J, I - c - 1] = sg
    return O, E                                           # index = parity of the harmonic (0: odd functions, 1: even functions)


NQ, NS = 7, 10
_gq, _wq = flow2.gauss(NQ)
_gs = flow2.gauss(NS)[0]
_ID = flow2.interp_matrices(_gs, _gq, range(4))


def strip(F, rk, i, tk, K, Fun=None):
    """radial interval number i of the knots rk (values of rho); all angular intervals of tk (break points in theta); harmonics <= K.
    returns  A, N : arrays [la, lb, j, d, c, c']  = form( B_la S_j T_c , B_lb S_{j+d-P} T_c' ),   j = 0 .. m+P-1 (extended angular index), and
             f : [functional, la, j, c],  nu int chi Lap mu Lap psi"""
    R0, R1 = rk[i], rk[i + 1]
    h = (R1 - R0) / 2
    m = len(tk) - 1
    tt, tr = angular_knots(tk), radial_knots(rk)
    rhoq, rhos = (R0 + R1) / 2 + h * _gq, (R0 + R1) / 2 + h * _gs
    BR = all_bsplines(tr, i + P, rhoq)                    # (order, q, la)
    rq, rs = np.exp(rhoq), np.exp(rhos)
    Ko, KT = max(K, 5), min(K, 5)                         # chi and the fields paired with it have the harmonics <= Ko
    Nc, No, NT, N5 = 2 * K + 1, 2 * Ko + 1, 2 * KT + 1, 11
    e = [np.array(v) for v in ((_ID[d] @ eps(rs)) / h ** d for d in range(3))]
    e0 = [np.array(v) for v in ((_ID[d] @ eps0(rs)) / h ** d for d in range(3))]
    far = R1 > np.log(RE0) + 1e-9
    ths = np.concatenate([(tk[n] + tk[n + 1]) / 2 + (tk[n + 1] - tk[n]) / 2 * _gs for n in range(m)])
    V = F.values(rs, ths).reshape(2 * KF + 1, NS, m, NS)
    Mu = None
    if Fun is not None and rs[0] < Fun.chi[1]:
        kc = min(Nc, 11)
        for first, p in Fun.parts:                        # the splines must not end inside the interval: their values are interpolated here
            assert first >= kc or not np.exp(R0) * (1 + 1e-9) < p.top < np.exp(R1) * (1 - 1e-9), 'end of the functionals inside a radial interval'
        Mu = Fun.values(rs, ths)[:, :kc].reshape(Fun.n, kc, NS, m, NS)
        cut = Fun.cut(rq)
    A = np.zeros((P + 1, P + 1, m + P, 2 * P + 1, Nc, Nc))
    N = np.zeros_like(A)
    f = np.zeros((Fun.n if Fun is not None else 0, P + 1, m + P, Nc))
    Dt, IH = Om * d_tau(Ko)[:, :Nc], (np.eye(No) + H_matrix(Ko))[:, :Nc]
    T, T5 = np.diag([tau(harmonic(c)) for c in range(NT)]), np.diag([tau(harmonic(c)) for c in range(N5)])
    Goc, G5t, Gwt = product_tensor(Ko, K), product_tensor(5, KT), product_tensor(KT + KF, KT)
    res = np.diag([C0 * (harmonic(c) > 0) + CH * gam(harmonic(c)) * harmonic(c) * Om for c in range(Nc)])
    Dw = np.zeros((2 * (KT + KF) + 1, NT))
    Dw[:NT] = Om * d_tau(KT)
    nb = (P + 1) ** 2
    for n in range(m):
        g = (tk[n + 1] - tk[n]) / 2
        thq = (tk[n] + tk[n + 1]) / 2 + g * _gq
        BT = all_bsplines(tt, n + P, thq)                 # (order, q, j)
        w = (h * g * np.outer(_wq, _wq)).ravel()
        r = np.repeat(rq, NQ)
        th = np.tile(thq, NQ)
        d = lambda a, b: np.einsum('xs,cst,yt->xyc', _ID[a], V[:, :, n], _ID[b], optimize=True).reshape(NQ * NQ, -1) / h ** a / g ** b
        S = {(a, b): d(a, b) for a in range(4) for b in range(4 - a)}
        s, c = r * np.sin(th), r * np.cos(th)             # the uniform stream r sin(theta) and its derivatives
        for (a, b), v in S.items():
            v[:, 0] += (s, c, -s, -c)[b % 4]
        q = (r ** -2.)[:, None]
        # a = r^-2 Psi_theta, b = -r^-2 Psi_rho and their derivatives
        a_, ar, aq = q * S[0, 1], q * (S[1, 1] - 2 * S[0, 1]), q * S[0, 2]
        aL = q * (S[2, 1] - 4 * S[1, 1] + 4 * S[0, 1] + S[0, 3])
        b_, br, bq = -q * S[1, 0], -q * (S[2, 0] - 2 * S[1, 0]), -q * S[1, 1]
        bL = -q * (S[3, 0] - 4 * S[2, 0] + 4 * S[1, 0] + S[1, 2])
        Z = q * (S[2, 0] + S[0, 2])
        # basis functions: psi, psi_r, psi_q, psi_rr, psi_rq, psi_qq, (Lo psi)_r, (Lo psi)_q
        b2 = lambda a, b: np.einsum('xl,yj->xylj', BR[a], BT[b]).reshape(NQ * NQ, nb)
        B0, B1, B2, B11, B12, B22 = b2(0, 0), b2(1, 0), b2(0, 1), b2(2, 0), b2(1, 1), b2(0, 2)
        BL, BLr, BLq = B11 + B22, b2(3, 0) + b2(1, 2), b2(2, 1) + b2(0, 3)

        def field(terms, no, ni):
            """sum of (matrix in the time components) x (derivative of the basis function):  rows (point, component), columns (basis function, component)"""
            o = np.zeros((NQ * NQ, no, nb, ni))
            for M, B in terms:
                if M.ndim == 2:
                    o += M[None, :, None, :] * B[:, None, :, None]
                else:
                    o += M[:, :, None, :] * B[:, None, :, None]
            return o

        mul = lambda f_, G: np.tensordot(f_, G, 1)
        I, Io = np.eye(Nc), np.eye(No)[:, :Nc]
        # the fields that are paired with chi_r, chi_q, Lo chi
        Mz = mul(Z, Goc)
        Y1 = field([(-Dt, B1), (-Mz, B2)], No, Nc)
        Y2 = field([(-Dt, B2), (Mz, B1)], No, Nc)
        Y3 = field([(mul(a_, Goc), B1), (mul(b_, Goc), B2), ((nu * q)[:, :, None] * Io, BL)], No, Nc)
        # chi
        X1, X2, X3 = field([(IH, B1)], No, Nc), field([(IH, B2)], No, Nc), field([(IH, BL)], No, Nc)

        def phi_fields(G, D, Tm):
            m1 = lambda f_: mul(f_, G) @ Tm
            D = D @ Tm
            no, ni = G.shape[1], Tm.shape[1]
            ph = field([(D, B0), (m1(a_), B1), (m1(b_), B2)], no, ni)
            pr = field([(D, B1), (m1(ar), B1), (m1(br), B2), (m1(a_), B11), (m1(b_), B12)], no, ni)
            pq = field([(D, B2), (m1(aq), B1), (m1(bq), B2), (m1(a_), B12), (m1(b_), B22)], no, ni)
            pL = lambda: field([(D, BL), (m1(aL), B1), (m1(bL), B2), (m1(a_), BLr), (m1(b_), BLq), (2 * m1(ar), B11), (2 * m1(aq + br), B12), (2 * m1(bq), B22)], no, ni)
            return ph, pr, pq, pL

        def subtract(E, ph, pr, pq, pL, Tl, ni):
            """chi -= Tl (E phi)"""
            E = [np.repeat(v, NQ)[:, None, None, None] for v in E]
            tl = lambda u: np.einsum('oi,qibn->qobn', Tl, u)
            no = Tl.shape[0]
            X1[:, :no, :, :ni] -= tl(E[0] * pr + E[1] * ph)
            X2[:, :no, :, :ni] -= tl(E[0] * pq)
            X3[:, :no, :, :ni] -= tl(E[0] * pL + 2 * E[1] * pr + E[2] * ph)

        ph, pr, pq, pL = phi_fields(G5t, Om * d_tau(5)[:, :NT], T)
        subtract(e, ph, pr, pq, pL(), T5, NT)
        if far:
            ph, pr, pq, pL = phi_fields(G5t[:, :1, :1], np.zeros((1, 1)), np.eye(1))
            subtract(e0, ph, pr, pq, pL(), np.eye(1), 1)
        W = w[:, None, None, None]
        mat = lambda u: u.reshape(-1, u.shape[2] * u.shape[3])
        a1 = mat(W * Y1).T @ mat(X1) + mat(W * Y2).T @ mat(X2) + mat(W * Y3).T @ mat(X3)
        a1 = (a1 + a1.T) / 2
        # the norm
        L = np.einsum('q,qb,qe->be', w * nu * ETA * q[:, 0], BL, BL)
        G2 = np.einsum('q,qb,qe->be', w, B1, B1) + np.einsum('q,qb,qe->be', w, B2, B2)
        n1 = (L[:, None, :, None] * I[None, :, None, :] + G2[:, None, :, None] * res[None, :, None, :]).reshape(nb * Nc, nb * Nc)
        _, pr, pq, _ = phi_fields(Gwt, Dw, T)
        wt = np.sqrt(DEL * w * np.repeat(e[0], NQ))[:, None, None, None]
        u = np.concatenate([mat(wt * pr), mat(wt * pq)])
        n1 = n1.reshape(nb, Nc, nb, Nc)
        n1[:, :NT, :, :NT] += (u.T @ u).reshape(nb, NT, nb, NT)
        if far:
            _, pr, pq, _ = phi_fields(product_tensor(KF, 0), np.zeros((2 * KF + 1, 1)), np.eye(1))
            wt = np.sqrt(DEL * w * np.repeat(np.maximum(e0[0], 0), NQ))[:, None, None, None]
            u = np.concatenate([mat(wt * pr), mat(wt * pq)])
            n1[:, :1, :, :1] += (u.T @ u).reshape(nb, 1, nb, 1)
        a1 = a1.reshape(P + 1, P + 1, Nc, P + 1, P + 1, Nc)
        n1 = n1.reshape(P + 1, P + 1, Nc, P + 1, P + 1, Nc)
        for j in range(P + 1):
            for k in range(P + 1):
                A[:, :, n + j, k - j + P] += a1[:, j, :, :, k].transpose(0, 2, 1, 3)
                N[:, :, n + j, k - j + P] += n1[:, j, :, :, k].transpose(0, 2, 1, 3)
        if Mu is not None:
            dm = lambda a, b: np.einsum('xs,icst,yt->xyic', _ID[a], Mu[:, :, :, n], _ID[b], optimize=True).reshape(NQ * NQ, Fun.n, -1) / h ** a / g ** b
            LM = dm(2, 0) + dm(0, 2)
            v = np.einsum('q,qic,qb->ibc', w * nu * q[:, 0] * np.repeat(cut, NQ), LM, BL, optimize=True)
            f[:, :, n:n + P + 1, :v.shape[2]] += v.reshape(Fun.n, P + 1, P + 1, -1)
    return A, N, f
