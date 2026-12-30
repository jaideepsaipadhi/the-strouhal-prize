"""919: test of form2.py.  Both sides of the formula for random spline fields psi and the real flow:
   left side: the matrices of form2.strip;   right side: < L* z, J z > and |z|_+^2 from the definition, i.e.
   L* z = - z_t - (U.grad) z + (grad U)^T z - nu Lap z   and  J z  as vectors at every point and time, multiplied and integrated.
   (No integration by parts, no stream-function identity; the vectors are written in polar components.)
usage: check_form2.py r0 r1 harmonics"""
import sys
import numpy as np
import flow2, form2
from form2 import P, nu, Om, KF, harmonic, gam, tau

r0, r1, K = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(1)
F = flow2.orbit()
tk = np.r_[0, .3, .7, 1.2, 1.8, 2.4, 2.8, np.pi] if r1 < 8 else np.r_[0, .04, .09, .15, .23, .35, .6, 1.2, 2.2, np.pi] if r1 < 100 else np.r_[0, .01, .03, .1, .4, 1.2, 2.2, np.pi]
rk = np.log(r0) + np.log(r1 / r0) * np.linspace(0, 1, 9)
if r0 < 400 < r1:
    rk[np.argmin(abs(rk - np.log(400.)))] = np.log(400.)
m, nr, Nc = len(tk) - 1, len(rk) - 1 + P, 2 * K + 1
u = rng.standard_normal((nr, m + P, Nc))
u[:3 if r0 > 1 else 2] = 0                                # psi = psi_r = 0 on the wall (and one more derivative at an artificial edge)
u[-3:] = 0
if K:                                                     # net swirl: odd harmonics may end with a function of time alone
    for c in range(Nc):
        if harmonic(c) % 2 and r1 > 130:
            u[-3:, :, c] = 1 + c
for c in range(Nc):                                       # parity in theta
    s = 1 if harmonic(c) % 2 else -1
    for J in range(2):
        u[:, J, c], u[:, m + P - 1 - J, c] = s * u[:, P - 1 - J, c], s * u[:, m - P + P + J, c]
    if s < 0:
        u[:, 2, c] = u[:, m + 2, c] = 0
A = N = 0.
for i in range(len(rk) - 1):
    a, n, _ = form2.strip(F, rk, i, tk, K)
    v = u[i:i + P + 1]
    for d in range(-P, P + 1):
        J = np.arange(max(0, -d), min(m + P, m + P - d))
        A += np.einsum('ajc,abjce,bje->', v[:, J], a[:, :, J, d + P], v[:, J + d])
        N += np.einsum('ajc,abjce,bje->', v[:, J], n[:, :, J, d + P], v[:, J + d])

# the definition
ng, nt = 12, 96
g, w = flow2.gauss(ng)
ID = flow2.interp_matrices(g, g, range(4))
TF = form2.timefunctions(23, nt)
dT = np.array([np.zeros(nt)] + [2 ** .5 * s * k * f(k * 2 * np.pi * np.arange(nt) / nt) for k in range(1, 24) for s, f in ((-1, np.sin), (1, np.cos))])
A2 = N2 = 0.
tt, tr = form2.angular_knots(tk), form2.radial_knots(rk)
for i in range(len(rk) - 1):
    h = (rk[i + 1] - rk[i]) / 2
    rho = (rk[i] + rk[i + 1]) / 2 + h * g
    r = np.exp(rho)
    BR = form2.all_bsplines(tr, i + P, rho)
    e = [np.repeat((ID[d] @ form2.eps(r)) / h ** d, ng)[:, None] for d in range(2)]
    e0 = [np.repeat((ID[d] @ form2.eps0(r)) / h ** d, ng)[:, None] for d in range(2)]
    if r1 <= 400:
        e0 = [0 * v for v in e0]
    for n in range(m):
        q = (tk[n + 1] - tk[n]) / 2
        th = (tk[n] + tk[n + 1]) / 2 + q * g
        BT = form2.all_bsplines(tt, n + P, th)
        R, th2 = np.repeat(r, ng)[:, None], np.tile(th, ng)[:, None]
        V = F.values(r, th)
        flow = {(a, b): np.einsum('xs,cst,yt->xyc', ID[a], V, ID[b]).reshape(ng * ng, -1) @ TF[:2 * KF + 1] / h ** a / q ** b for a in range(3) for b in range(3 - a)}
        for (a, b), f in flow.items():
            f += R * (np.sin(th2), np.cos(th2), -np.sin(th2))[b]
        loc = u[i:i + P + 1, n:n + P + 1]
        coef = {(a, b): np.einsum('xl,yj,ljc->xyc', BR[a], BT[b], loc).reshape(ng * ng, Nc) for a in range(4) for b in range(4 - a)}
        W = (np.outer(w, w).ravel() * h * q)[:, None] * R ** 2 / nt
        T = np.array([tau(harmonic(c)) for c in range(Nc)])

        def gradU(D):                                     # velocity and velocity gradient G[i][j] = d_i U_j (polar frame) from the derivatives D of a stream function
            Ur, Ut = D[0, 1] / R, -D[1, 0] / R
            dr = lambda f_r, f: (f_r - f) / R ** 2        # d/dr of  (D/R) = (D_rho - D) / R^2
            Grr, Grt = dr(D[1, 1], D[0, 1]), -dr(D[2, 0], D[1, 0])
            Gtr, Gtt = D[0, 2] / R ** 2 - Ut / R, -D[1, 1] / R ** 2 + Ur / R
            return Ur, Ut, Grr, Grt, Gtr, Gtt
        Ur, Ut, Urr, Urt, Utr, Utt = gradU(flow)
        psi = {k: v @ TF[:Nc] for k, v in coef.items()}
        psid = {k: Om * v @ dT[:Nc] for k, v in coef.items()}
        zr, zt, Zrr, Zrt, Ztr, Ztt = gradU(psi)
        # Lap z = curl of Lap psi
        lap = lambda D: (D[2, 0] + D[0, 2]) / R ** 2
        lap_r, lap_q = (psi[3, 0] + psi[1, 2]) / R ** 2 - 2 * lap(psi), (psi[2, 1] + psi[0, 3]) / R ** 2
        Lr = -psid[0, 1] / R - (Ur * Zrr + Ut * Ztr) + (Urr * zr + Urt * zt) - nu * lap_q / R
        Lt = psid[1, 0] / R - (Ur * Zrt + Ut * Ztt) + (Utr * zr + Utt * zt) + nu * lap_r / R

        def material(cf):                                 # phi = psi_t + U.grad psi and its derivatives in rho and theta
            p, pd = {k: v @ TF[:Nc] for k, v in cf.items()}, {k: Om * v @ dT[:Nc] for k, v in cf.items()}
            br = lambda x, y: (flow[0, 1] * x - flow[1, 0] * y) / R ** 2
            ph = pd[0, 0] + br(p[1, 0], p[0, 1])
            pr = pd[1, 0] + br(p[2, 0], p[1, 1]) + (flow[1, 1] * p[1, 0] - flow[2, 0] * p[0, 1]) / R ** 2 - 2 * br(p[1, 0], p[0, 1])
            pq = pd[0, 1] + br(p[1, 1], p[0, 2]) + (flow[0, 2] * p[1, 0] - flow[1, 1] * p[0, 1]) / R ** 2
            return ph, pr, pq
        ph, pr, pq = material({k: v * T for k, v in coef.items()})
        ph0, pr0, pq0 = material({k: v * (np.arange(Nc) == 0) for k, v in coef.items()})
        five = np.array([tau(harmonic(c)) for c in range(47)])
        Tt = lambda f: ((f @ TF.T / nt) * five) @ TF
        avg = lambda f: f.mean(1, keepdims=True)
        Hc = lambda f: np.stack([np.zeros(len(f))] + [x for k in range(1, K + 1) for x in (-gam(k) * f[:, 2 * k], gam(k) * f[:, 2 * k - 1])], 1) @ TF[:Nc]
        chi_r = psi[1, 0] + Hc(coef[1, 0]) - Tt(e[0] * pr + e[1] * ph) - avg(e0[0] * pr0 + e0[1] * ph0)
        chi_q = psi[0, 1] + Hc(coef[0, 1]) - Tt(e[0] * pq) - avg(e0[0] * pq0)
        A2 += (W * (Lr * chi_q / R - Lt * chi_r / R)).sum()
        re = np.array([(form2.C0 if harmonic(c) else 0.) + form2.CH * gam(harmonic(c)) * harmonic(c) * Om for c in range(Nc)])
        dens = form2.ETA * nu * (Zrr ** 2 + Zrt ** 2 + Ztr ** 2 + Ztt ** 2) + form2.DEL * (e[0] * (pr ** 2 + pq ** 2) + e0[0] * (pr0 ** 2 + pq0 ** 2)) / R ** 2
        N2 += (W * dens).sum() + (W * nt * re * (coef[1, 0] ** 2 + coef[0, 1] ** 2) / R ** 2).sum()
print('r %g .. %g, harmonics <= %d:  A  %.12g  %.12g  rel. difference %.1e     N  %.12g  %.12g  rel. difference %.1e' % (r0, r1, K, A, A2, abs(A / A2 - 1), N, N2, abs(N / N2 - 1)))
