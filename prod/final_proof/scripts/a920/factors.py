"""920: the factors 1 + gamma/(1-sigma) of the steady groups (917, after Lemma 5).

v_s = v# - curl(eps g),  g = < U~ . grad T psi~ >  and, with X^2 = eta nu |grad z~|^2, Y^2 = C0 |z~|^2 at a point (norms in time),
  |grad(eps g)| <= al X + be Y,   al = eps A2/(eta nu)^(1/2),   be = (eps B2 + |eps'| A2)/C0^(1/2) ;      |eps g| <= ka Y,  ka = eps A2/C0^(1/2) .
The weights of a group are a form (a, b, chi) W (a, b, chi)^T.  For any om > 0 it is at most  mu (|a, b|^2 + om^2 chi^2),  mu the largest eigenvalue of W scaled with
(1, 1, 1/om), so   gamma <= mu * (largest eigenvalue of [[al^2, al be], [al be, be^2 + om^2 ka^2]]) ;  the best om is taken at every point.
usage: factors.py [h]     the maximum over 10 x 10 Gauss points per rectangle of a mesh with widths about .05 h"""
import sys, time
import numpy as np
from formM import *


def gamma(s, group):
    _, _, _, A2, B2 = s.velocity()
    E, Er = s.E[0], abs(s.E[1]) / s.r
    A2, B2 = np.sqrt(A2), np.sqrt(B2)
    al, be, ka = E * A2 / np.sqrt(ETA * nu), (E * B2 + Er * A2) / np.sqrt(C0), E * A2 / np.sqrt(C0)
    W = weights(s, group)
    best = np.full(s.r.shape, np.inf)
    for om in np.r_[0, 10 ** np.linspace(-6, 2, 81)]:
        if om == 0:
            if np.any(W[..., 2, 2]):
                d = np.where(W[..., 2, 2] > 0, np.inf, 0)
            else:
                d = 0
            V = W[..., :2, :2]
            mu = np.linalg.eigvalsh(V)[..., -1] + d
        else:
            D = np.array([1, 1, 1 / om])
            mu = np.linalg.eigvalsh(W * D[:, None] * D)[..., -1]
        p, q, r = al ** 2, be ** 2 + (om * ka) ** 2, al * be
        nu_ = (p + q) / 2 + np.sqrt((p - q) ** 2 / 4 + r * r)
        best = np.minimum(best, np.where(nu_ > 0, mu * nu_, 0))
    return best


if __name__ == '__main__':
    h = float(sys.argv[1]) if len(sys.argv) > 1 else 1.
    F = flow2.orbit()
    import dual2
    Sol = dual2.Solutions()
    t0 = time.time()
    rk = np.r_[np.linspace(0, np.log(XS), int(np.log(XS) / (.06 * h)) + 1), np.linspace(np.log(XS), np.log(400.), int(1.2 / (.05 * h)) + 1)[1:], np.linspace(np.log(400.), np.log(12441.), int(3.44 / (.08 * h)) + 1)[1:], np.linspace(np.log(12441.), np.log(1e7), int(6.7 / (.15 * h)) + 1)[1:]]
    a = [0.]
    d = 2e-3 * h
    while a[-1] < .6:
        a.append(a[-1] + d)
        d = min(1.3 * d, .06 * h)
    tk = np.r_[a, np.linspace(a[-1], np.pi, int((np.pi - a[-1]) / (.1 * h)) + 1)[1:]]
    top = {g: (0, 0, 0) for g in ('near', 'boxa', 'boxb', 'far')}
    for i in range(len(rk) - 1):
        s = Strip(F, rk[i], rk[i + 1], tk, nq=10, ns=16, Sol=Sol if rk[i] < np.log(12441.) - 1e-9 else None)
        for g in top:
            v = gamma(s, g)
            if v.max() > top[g][0]:
                k = np.unravel_index(v.argmax(), v.shape)
                top[g] = v[k], s.r[k], s.th[k]
    for g, (v, r, th) in top.items():
        f = 1 + v / (1 - SIGMA[g])
        print('%-5s gamma = %.5f at r = %.4g, theta = %.3f :  1 + gamma/(1 - %g) = %.5f , root %.5f     %.0f s' % (g, v, r, th, SIGMA[g], f, f ** .5, time.time() - t0))
