"""920: the harmonics |k| >= 6 in the strain term (917, Lemma 6).  Needed: for all g in H^1 of r > 1 with g = 0 on the wall

     int eta nu |grad g|^2 + c6 g^2  >=  kappa_S (1 + gamma_6^2) int w g^2 ,     w = S_* + s_1 + s_2/3 + s_3/5 + s_4/10 + s_5/10 + s_6 .

1. radial majorant:  w <= wbar(r) = max over theta.  Then it is enough that the ordinary differential operator  - eta nu (h'' + h'/r) + (c6 - kappa wbar) h  has a positive
   solution on [1, oo);  the smallest factor mu with which wbar may be multiplied until this fails is printed (it must be > 1).
2. two dimensions: the largest mu in a space of splines (a value that can only be too large).
usage: high6.py [cells per unit of ln r]"""
import sys
import numpy as np
import scipy.linalg as sl, scipy.sparse as sp, scipy.sparse.linalg as sla
from formM import *
from form2 import P, all_bsplines, angular_knots, radial_knots, fold

c6 = C0 + CH * gam(6) * 6 * Om
kap = KS * (1 + gam(6) ** 2)
RM = 60.                                                  # beyond: kappa w < c6 at every point (checked)


def weight(s, nt=240):
    top, sj = s.strain_norms(nt)
    return top + sj[0] + sj[1] / 3 + sj[2] / 5 + sj[3] / 10 + sj[4] / 10 + sj[5]


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    F = flow2.orbit()
    rk = np.linspace(0, np.log(RM), int(n * np.log(RM)) + 1)
    tk = np.linspace(0, np.pi, 65)
    print('c6 = %.5f, kappa_S (1 + gamma_6^2) = %.5f, eta nu = %.3f;  positive at every point where w < %.4f' % (c6, kap, ETA * nu, c6 / kap))
    W = []
    for i in range(len(rk) - 1):
        s = Strip(F, rk[i], rk[i + 1], tk, nq=6, ns=14)
        W.append((s, weight(s)))
    wbar = np.array([w.max() for _, w in W])               # maximum on every strip
    r = np.exp(rk)
    for a in (1, 1.05, 1.1, 1.3, 1.6, 2, 3, 5, 8, 12, 20, 40):
        i = min(np.searchsorted(r, a * (1 + 1e-9), 'right') - 1, len(wbar) - 1)
        print('  r = %-5g  max w = %.4f' % (r[i], wbar[i]), end='')
    print()
    print('largest r with kappa max w > c6: %.3f' % r[1:][kap * wbar > c6].max())
    # 1. radial:  - eta nu h_rhorho + r^2 (c6 - mu kap wbar) h = 0 ,  finite elements (linear, exact weights) are only an upper estimate, so the equation is solved: h(0) = 0 , h_rho(0) = 1 must stay positive and growing
    def positive(mu):
        """integrates the Riccati variable y = h_rho/h of the solution with h = 0 at the wall as an angle: h = R sin a, h_rho = R cos a;  positive up to infinity iff the angle stays below pi/2 from where the potential is positive"""
        a = 0.
        for i in range(len(wbar)):
            m = 40
            d = (rk[i + 1] - rk[i]) / m
            for k in range(m):
                q = lambda x: (np.exp(2 * x) * (c6 - mu * kap * wbar[i])) / (ETA * nu)
                f = lambda x, a: np.cos(a) ** 2 - q(x) * np.sin(a) ** 2
                x = rk[i] + k * d
                k1 = f(x, a); k2 = f(x + d / 2, a + d / 2 * k1); k3 = f(x + d / 2, a + d / 2 * k2); k4 = f(x + d, a + d * k3)
                a += d / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                if a >= np.pi:
                    return False
        return a < np.pi / 2
    lo, hi = .1, 10.
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if positive(m) else (lo, m)
    print('radial majorant: positive solution for every factor mu < %.4f' % lo)
    # 2. two dimensions
    m, nr = len(tk) - 1, len(rk) - 1 + P
    tt, tr = angular_knots(tk), radial_knots(rk)
    gq = flow2.gauss(6)[0]
    BT = np.array([all_bsplines(tt, k + P, (tk[k] + tk[k + 1]) / 2 + (tk[k + 1] - tk[k]) / 2 * gq, (0, 1)) for k in range(m)])
    # even functions of theta: fold the periodic extension
    ne = m + P
    ref = np.zeros((ne, ne))
    X = np.linspace(0, np.pi, 6 * ne)
    I, J, A, B = [], [], [], []
    n2 = (nr - 1) * ne
    KA, KB = sp.lil_matrix((1, 1)), None
    rows, cols, va, vb = [], [], [], []
    for i, (s, w) in enumerate(W):
        BR = all_bsplines(tr, i + P, (rk[i] + rk[i + 1]) / 2 + (rk[i + 1] - rk[i]) / 2 * gq, (0, 1))
        bas = [np.einsum('xl,nyj->nxylj', BR[a], BT[:, b]).reshape(m, 36, -1) for a, b in ((0, 0), (1, 0), (0, 1))]
        va.append(np.einsum('npi,np,npj->nij', bas[1], s.w * ETA * nu, bas[1]) + np.einsum('npi,np,npj->nij', bas[2], s.w * ETA * nu, bas[2]) + np.einsum('npi,np,npj->nij', bas[0], s.w * s.r ** 2 * c6, bas[0]))
        vb.append(np.einsum('npi,np,npj->nij', bas[0], s.w * s.r ** 2 * kap * w, bas[0]))
        k = (np.repeat(i + np.arange(P + 1), P + 1) * ne + (np.arange(m)[:, None] + np.tile(np.arange(P + 1), P + 1)))
        rows.append(np.repeat(k[:, :, None], k.shape[1], 2)); cols.append(np.repeat(k[:, None, :], k.shape[1], 1))
    rows, cols, va, vb = [np.concatenate(v).ravel() for v in (rows, cols, va, vb)]
    ok = (rows >= ne) & (cols >= ne)                      # g = 0 at the wall
    N = nr * ne - ne
    A = sp.csc_matrix((va[ok], (rows[ok] - ne, cols[ok] - ne)), (N, N))
    B = sp.csc_matrix((vb[ok], (rows[ok] - ne, cols[ok] - ne)), (N, N))
    lu = sla.splu(A)
    mu = sla.eigsh(B, k=2, M=A, Minv=sla.LinearOperator(A.shape, lu.solve), which='LA', return_eigenvectors=False)
    print('two dimensions, spline space with %d functions: the inequality fails first at the factor %.4f  (next %.4f)' % (N, 1 / mu.max(), 1 / mu.min()))
