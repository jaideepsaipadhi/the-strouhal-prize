"""920: the strain term of the form V on r > R (R = 1.05e9), where no cells are used.

There the part 2 S12 psi_y d_x(E phi) is left out (theta = 0; 917, Lemma 8).  With F = E phi the rest of  - v.Sv ,  v = (psi_y - F_y, F_x - psi_x),  is at most
   |S11| psi_y^2 + 2 |S12| |psi_y| |psi_x| + 2 |S11| |psi_y| |F_y| + |S| |grad F|^2 + 2 |S| |grad F| |psi_x| + |S| psi_x^2 .
Used:  G = (int rho^-1.2 psi_y^2)^(1/2) <= 5 D + 3 |psi_yy|  (909, Lemma 4; rho^2 = x^2 + |y|^(10/3)),  D = (int r^.8 psi_xy^2)^(1/2) <= D0 b + small,  |psi_yy| <= a/nu^(1/2),
       int r^-2 psi_y^2 <= y0^(-2/3) (11 G^2 + 63 D^2) ,  y0 = 0.99 R^(3/4)  (Lemma 2 of 920; for the potential part of S11),
       |E^(-1/2) grad F| <= (1 + ka) b,  ka = sup r E'/E ,     phi(theta)^2 <= min(theta, pi - theta) int phi_theta^2 ,   psi_x = (phi - u2 psi_y)/(1 + u1).
The constants are evaluated from the flow at r = R, 10 R, 100 R.  They follow the powers of r that the explicit wake has (r^-0.3 for S11w and K, r^-0.2 for SE, S11p is constant),
so the values at R count.   Output: numbers (ca, cb) with
   eta a^2 + del b^2 - kappa_S (all these terms) >= ca a^2 + cb b^2 ."""
import numpy as np
from formM import *

R = 1.0486e9
WAKE = 2.                                                 # the wake is theta < WAKE / r^(1/2)  (there exp(-y^2/(4 nu x)) falls to e^-25)
F = flow2.orbit()


def fields(r):
    """strain, velocity and weights on the circle of radius r (a thin strip)"""
    z = np.r_[0, np.geomspace(2e-2, 60, 90)] / np.sqrt(r)
    m = np.r_[z, np.geomspace(z[-1], np.pi / 2, 40)[1:]]
    th = np.r_[m, np.pi - m[:-1][::-1]]
    s = Strip(F, np.log(r), np.log(r) + .02, th, nq=6, ns=14)
    c, si = np.cos(s.th), np.sin(s.th)
    a, b, d = s.hrr[..., 0], s.hrq[..., 0], s.hqq[..., 0]
    S11, xx, yy = c * si * (a - d) + (c * c - si * si) * b, c * c * a - 2 * c * si * b + si * si * d, si * si * a + 2 * c * si * b + c * c * d
    S12 = (yy - xx) / 2
    u1, u2, *_ = s.velocity()
    x, y = s.r * c, s.r * si
    rho = np.sqrt(x * x + y ** (10 / 3))
    return s, c, si, S11, S12, u1, u2, x, y, rho, s.E[0] + s.E0[0], np.minimum(s.th, np.pi - s.th), s.th * np.sqrt(s.r) < WAKE


def quantities(r):
    s, c, si, S11, S12, u1, u2, x, y, rho, E, t, wake = fields(r)
    Er, S = s.E[1] + s.E0[1], np.hypot(S11, S12)
    I = lambda f: (f * s.w).sum() / (s.r1 - s.r0)         # mean over the strip in rho, integral in theta
    return dict(D0=np.sqrt((s.r ** .8 / E).max()), ka=(Er / E).max(), S11w=(abs(S11) * rho ** 1.2)[wake].max(), S11p=(abs(S11) * s.r ** 2)[~wake].max(), S11F=(abs(S11) * rho ** .6 * np.sqrt(E)).max(),
                K=np.sqrt(I(s.r ** 2 * (2 * S12) ** 2 * rho ** 1.2 * t / E)), SE=(S * E).max(), Sphi=np.sqrt(I(s.r ** 2 * S ** 2 * t)), Sphi2=I(s.r ** 2 * S * t / E), Su=(2 * abs(S12) * abs(u2) * rho ** 1.2).max(), u1=abs(u1).max())


def xy_constants(r):
    """the form of Lemma 14 on r > R1:  |E^(1/2) d_x d_y psi| <= (1 + e1) b + e2 a ,  from  d_y phi = (1 + u1) psi_xy + d_y u1 psi_x + d_y u2 psi_y + u2 psi_yy.   Values at r = R1; all terms fall like r^-1/2 or faster"""
    s, c, si, S11, S12, u1, u2, x, y, rho, E, t, wake = fields(r)
    a, b, d = s.hrr[..., 0], s.hrq[..., 0], s.hqq[..., 0]
    u1y = si * si * a + 2 * c * si * b + c * c * d
    D0 = np.sqrt((s.r ** .8 / E).max())
    I = lambda f: (f * s.w).sum() / (s.r1 - s.r0)
    k1 = np.sqrt(I(s.r ** 2 * u1y ** 2 * t)) * 1.01       # against b  (psi_x = (phi - u2 psi_y)/(1 + u1); the part with u2 psi_y is below 1e-3 of the next line)
    k2 = 1.01 * (np.sqrt(E) * abs(S11) * rho ** .6).max()  # d_y u2 = - S11 ; against G <= 5 D0 1.01 b + 15.1 a
    k3 = (np.sqrt(E) * abs(u2)).max() / np.sqrt(nu)
    m = 1 / (1 - abs(u1).max())
    return m * (1 + k1 + 5.05 * D0 * k2) - 1, m * (15.1 * k2 + k3)


if __name__ == '__main__':
    T = [quantities(R * 10. ** k) for k in range(3)]      # the spline of the wake ends at 2.04e11
    for k in T[0]:
        v = [t[k] for t in T]
        print('%-5s' % k, ' '.join('%.3e' % a for a in v), '  exponents %s' % ' '.join('%.3f' % np.log10(b / a) for a, b in zip(v[:-1], v[1:])))
    c = {k: max(t[k] for t in T) for k in T[0]}
    q = 1 + c['ka']
    e = np.array([0., 1.])                                # (a, b)
    D = 1.01 * np.array([1e-2, c['D0']])                  # 909, Lemma 5: D <= 2.457 b plus terms with factors below 2e-4
    g = np.array([15., 0.]) + 5 * D
    O = np.outer
    h = (.99 * R ** .75) ** (-2 / 3)
    P = (c['S11w'] + 1.01 * c['Su']) * O(g, g) + c['S11p'] * h * (11 * O(g, g) + 63 * O(D, D)) + (1.01 * c['K'] + 2 * q * c['S11F']) / 2 * (O(g, e) + O(e, g)) + (q * q * c['SE'] + 2.02 * q * c['Sphi'] + 1.03 * c['Sphi2']) * O(e, e)
    print('strain on r > R  <=  (a, b) P (a, b)^T,  P =', P.round(4).tolist())
    M = np.diag([ETA, DEL]) - KS * P
    off = abs(M[0, 1])
    print('reserve minus kappa_S P  >=  %.4f a^2 + %.4f b^2' % (M[0, 0] - off, M[1, 1] - off))
    for r in (4096000., 16384000., 65536000., R):
        e1, e2 = xy_constants(r)
        q = DEL / 1.6 * (1 + e1) * e2
        print('form of Lemma 14 on r > %.4g:  |E^(1/2) psi_xy| <= (1 + %.2e) b + %.2e a ;  N - Q/1.6 >= %.5f a^2 + %.5f b^2' % (r, e1, e2, ETAXY * ETA - DEL / 1.6 * e2 ** 2 - q, DEL - DEL / 1.6 * (1 + e1) ** 2 - q))
