"""920, part 2: the forms M at a point.   u = (psi_rr, psi_rq, psi_qq, psi_r, psi_q, psi)   (r: d/drho, q: d/dtheta, rho = ln r), density per drho dtheta.

  M = N - Q :   N the reserve,  Q = sum q_j(Jz)/t_j - kappa_S int v.Sv        (917, section 4)

No integration by parts is used, and no third derivative of psi occurs:  v = curl chi,  chi = psi + H psi - T(eps phi) - P0(eps0 phi0)."""
import numpy as np
from flowM import *
from form2 import product_tensor, d_tau, H_matrix

RR, RQ, QQ, R, Q, V = range(6)
CH = .04


def outer(rows, w):
    """sum over the rows of  w (row row^T);   rows: list of (.., 6) arrays"""
    return sum(f[..., None, None] * v[..., :, None] * v[..., None, :] for v, f in zip(rows, w))


def steady_fields(s):
    """rows (coefficients of u) of phi, phi_r, phi_q and chi, chi_r, chi_q for the steady field alone:  phi = U0.grad psi, chi = psi - (eps + eps0) phi"""
    q = s.r ** -2.
    G = {k: v[..., 0] for k, v in s.G.items()}
    a, b = q * G[0, 1], -q * G[1, 0]                      # U0.grad f = a f_r + b f_q
    ar, aq = q * (G[1, 1] - 2 * G[0, 1]), q * G[0, 2]
    br, bq = -q * (G[2, 0] - 2 * G[1, 0]), -q * G[1, 1]
    z = np.zeros_like(q)
    o = z + 1
    row = lambda rr, rq, qq, r, q_, v: np.stack([rr, rq, qq, r, q_, v], -1)
    ph, phr, phq = row(z, z, z, a, b, z), row(a, b, z, ar, br, z), row(z, a, b, aq, bq, z)
    E, Er = (s.E[0] + s.E0[0])[..., None], (s.E[1] + s.E0[1])[..., None]
    return ph, phr, phq, row(z, z, z, z, z, o) - E * ph, row(z, z, z, o, z, z) - E * phr - Er * ph, row(z, z, z, z, o, z) - E * phq


def hessian_rows(s):
    z = np.zeros_like(s.r)
    o = z + 1
    row = lambda *v: np.stack(v, -1)
    return row(o, z, z, -o, z, z), row(z, o, z, z, -o, z), row(z, z, o, o, z, z)


def steady(s, group, T=None):
    """N, Q (cell, point, 6, 6) of a steady group:  N = eta nu |D2 psi|^2 + del (p eps + eps0) |grad phi|^2 ,  Q = sum q_j(v#)/t_j ;  also the row of phi and the weight of |grad phi|^2"""
    ph, phr, phq, x, xr, xq = steady_fields(s)
    v = ETA * nu * s.r ** -2.
    e = DEL * (s.p(SIGMA[group]) * s.E[0] + s.E0[0])
    N = outer(hessian_rows(s), (v, 2 * v, v)) + outer((phr, phq), (e, e))
    c, si = np.cos(s.th)[..., None], np.sin(s.th)[..., None]
    B = np.stack([si * xr + c * xq, -(c * xr - si * xq), s.r[..., None] * x], -2)          # r (a, b, chi)
    W = weights(s, group, T)
    return N, np.swapaxes(B, -1, -2) @ W @ B, (ph, phr, phq, e)


# ---- the form of Lemma 14 of 917 (d_x d_y psi against grad phi)
ETAXY, SIGMAXY, RXY = .03, .05, 250.


def steady_xy(s):
    """N = 0.03 eta nu |D2 psi|^2 + w0 |grad phi|^2 ,  Q = w0 (d_x d_y psi)^2 on r > 250 ,  w0 = del (p eps + eps0) with p for sigma = 0.05 ;  Lemma 14:  Q <= 1.6 N"""
    ph, phr, phq, _, _, _ = steady_fields(s)
    v = ETAXY * ETA * nu * s.r ** -2.
    w0 = DEL * (s.p(SIGMAXY) * s.E[0] + s.E0[0])
    N = outer(hessian_rows(s), (v, 2 * v, v)) + outer((phr, phq), (w0, w0))
    c, si = np.cos(s.th), np.sin(s.th)
    z = np.zeros_like(s.r)
    row = np.stack([c * si, c * c - si * si, -c * si, -2 * c * si, -(c * c - si * si), z], -1)              # r^2 d_x d_y psi
    on = 1. if np.exp(s.r0) > RXY * (1 - 1e-9) else 0.
    assert on or np.exp(s.r1) < RXY * (1 + 1e-9)
    return N, outer((row,), (on * w0 * s.r ** -2.,)), (ph, phr, phq, w0)


# ---- the form V: harmonics 0 .. K together
KS = .028
THR = (R2, 100 * R2)                                      # the factor of 2 S12 psi_y d_x(E phi) falls from 1 to 0 here
LAMBDA = (10., 10., 5., 3., 1.)


def mult(f, Ko, Ki):
    """matrix (.., 2 Ko + 1, 2 Ki + 1) of the multiplication by  sum f_c T_c"""
    G = product_tensor(Ko, Ki)
    return np.tensordot(f[..., :G.shape[0]], G[:f.shape[-1]], 1)


def coupled(s, K=5, theta=True):
    """N, Q (cell, point, 6, Nc, 6, Nc), Nc = 2 K + 1:
       N = |z|_+^2 for the harmonics <= K,
       Q = - kappa_S < v.Sv > + kappa_S sum_k Lam_k s_(6-k) |v_k|^2 + kappa_S s_6 |v_s|^2 ,  v = J z"""
    Nc = 2 * K + 1
    sh = s.r.shape
    q = s.r[..., None] ** -2.
    G = s.G
    a, b = q * G[0, 1], -q * G[1, 0]
    ar, aq = q * (G[1, 1] - 2 * G[0, 1]), q * G[0, 2]
    br, bq = -q * (G[2, 0] - 2 * G[1, 0]), -q * G[1, 1]
    I = np.eye(Nc)
    N, Qf = [np.zeros(sh + (6, Nc, 6, Nc)) for _ in range(2)]

    def pair(F, X, Y, w):
        """F += w <X, Y> (symmetrised);   X, Y: dictionaries derivative -> matrix (.., out, in)"""
        for g, x in X.items():
            for k, y in Y.items():
                P = np.swapaxes(np.broadcast_to(x, sh + x.shape[-2:]) * w[..., None, None], -1, -2) @ np.broadcast_to(y, sh + y.shape[-2:])
                i, j = P.shape[-2:]
                F[..., g, :i, k, :j] += P / 2
                F[..., k, :j, g, :i] += np.swapaxes(P, -1, -2) / 2
    # reserve
    v = ETA * nu * q[..., 0]
    for X, c in (({RR: I, R: -I}, 1), ({RQ: I, Q: -I}, 2), ({QQ: I, R: I}, 1)):
        pair(N, X, X, c * v)
    res = np.diag([C0 * (harmonic(c) > 0) + CH * gam(harmonic(c)) * harmonic(c) * Om for c in range(Nc)])
    one = np.ones(sh)
    pair(N, {R: I}, {R: res}, one)
    pair(N, {Q: I}, {Q: res}, one)

    def phi(Ko, Ki, T, Dt):
        """phi, phi_r, phi_q for  (d_t + U.grad)(T psi):  T diagonal on the harmonics <= Ki, output harmonics <= Ko"""
        M = lambda f: mult(f, Ko, Ki) @ T
        D = np.zeros((2 * Ko + 1, 2 * Ki + 1))
        D[:2 * Ki + 1] = Om * d_tau(Ki) @ T if Dt else 0
        F = [{V: D, R: M(a), Q: M(b)}, {R: D + M(ar), Q: M(br), RR: M(a), RQ: M(b)}, {Q: D + M(bq), R: M(aq), RQ: M(a), QQ: M(b)}]
        if not Dt:
            del F[0][V]
        return F
    Kf = (G[0, 0].shape[-1] - 1) // 2
    T5 = np.diag([tau(harmonic(c)) for c in range(Nc)])
    ph, phr, phq = phi(K + Kf, K, T5, True)
    for X in (phr, phq):
        pair(N, X, X, DEL * s.E[0])
    far = np.any(s.E0[0] != 0)
    if far:
        p0, p0r, p0q = phi(Kf, 0, np.eye(1), False)
        for X in (p0r, p0q):
            pair(N, X, X, DEL * s.E0[0])
    # grad chi (harmonics <= K)
    IH = I + H_matrix(K)
    xr, xq = {R: IH.copy()}, {Q: IH.copy()}

    def sub(X, Y, f, T, n):
        """X -= T (f Y), only the first n components of the output"""
        for g, m in Y.items():
            d = np.zeros(sh + (Nc, Nc))
            d[..., :n, :m.shape[-1]] = f[..., None, None] * (T @ m[..., :n, :])
            X[g] = X[g] - d if g in X else -d
    sub(xr, phr, s.E[0], T5, Nc)
    if np.any(s.E[1]):
        sub(xr, ph, s.E[1], T5, Nc)
    sub(xq, phq, s.E[0], T5, Nc)
    if far:
        sub(xr, p0r, s.E0[0], np.eye(1), 1)
        sub(xr, p0, s.E0[1], np.eye(1), 1)
        sub(xq, p0q, s.E0[0], np.eye(1), 1)
    # - kappa_S r^2 v.Sv ,  r v = (chi_q, - chi_r) in the frame e_r, e_theta
    P, S12 = s.hrq, (s.hqq - s.hrr) / 2
    k = KS * one
    Mu = lambda f, X: {g: mult(f, K, K) @ m for g, m in X.items()}
    pair(Qf, xq, Mu(P, xq), -k)
    pair(Qf, xr, Mu(P, xr), k)
    pair(Qf, xq, Mu(S12, xr), 2 * k)
    # the weights of |v_k|^2
    _, sj = s.strain_norms()
    lam = [sj[5]] + [LAMBDA[j - 1] * sj[5 - j] for j in range(1, 6)]
    L = np.stack([lam[harmonic(c)] for c in range(Nc)], -1)[..., :, None] * I
    for X in (xr, xq):
        pair(Qf, X, {g: L @ m for g, m in X.items()}, k)
    if theta and s.r.max() > THR[0]:
        # the steady part of 2 S12 psi_y d_x(E phi) (Cartesian) is multiplied by theta(r):  Q += kappa_S (1 - theta) 2 S12 psi_y d_x(E phi)
        t = fall(s.r, THR[0], THR[1] / THR[0])[0]
        c, si = np.cos(s.th), np.sin(s.th)
        # Cartesian:  S12 = (d_y U_1 + d_x U_2)/2 = (Psi_yy - Psi_xx)/2 ;  Psi_yy = s^2 rr + 2 s c rq + c^2 qq ,  Psi_xx = c^2 rr - 2 s c rq + s^2 qq
        S12c = ((si ** 2 - c ** 2) * s.hrr[..., 0] + 4 * si * c * s.hrq[..., 0] + (c ** 2 - si ** 2) * s.hqq[..., 0]) / 2
        E, Er = s.E[0] + s.E0[0], s.E[1] + s.E0[1]
        f0, f1, f2 = steady_fields(s)[:3]
        gr, gq = E[..., None] * f1 + Er[..., None] * f0, E[..., None] * f2                                # (E phi)_r, (E phi)_q
        ex = c[..., None] * gr - si[..., None] * gq                                                    # r d_x (E phi)
        py = np.zeros(sh + (6,))
        py[..., R], py[..., Q] = si, c                                                                 # r psi_y
        X = KS * (1 - t) * 2 * S12c
        Y = X[..., None, None] * ex[..., :, None] * py[..., None, :]
        Qf[..., :, 0, :, 0] += (Y + np.swapaxes(Y, -1, -2)) / 2
    return N, Qf, [(ph, phr, phq, DEL * s.E[0], s.E)] + ([(p0, p0r, p0q, DEL * s.E0[0], s.E0)] if far else [])
