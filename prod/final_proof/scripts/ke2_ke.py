"""108 (tasks 1+3), INDICATIVE float: (a) the ENVELOPE bound for rho1 (108 Lemma E: one z must satisfy Lemma 2 and every
(s,eps) instance of Lemma 3L simultaneously), vs 85's min(3L, Lemma 2); (b) K_E(q) from 85 Thm 1 on the proxy Ubar at the
TRUE Om = 0.438 with the 108 C~/G~ scaling estimates.
usage: python3 ke2_ke.py [Om=0.438]
"""
import numpy as np, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ke2_rho1 import proxy
nu, alpha, J = 2/65, 0.5, 25
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.438
_, P, Gs, Cb = proxy()
S = np.geomspace(1e-3, 30, 300); EPS = np.array([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
CS = np.array([[(P[:, 0] + s*P[:, 1] + s*s*P[:, 2]**2/(4*e*nu)).max() for s in S] for e in EPS])   # (eps, s)
def bounds(k):
    m = S[None, :]*k*Om - CS; a = np.sqrt(1 + S**2)[None, :]*np.ones_like(m); ok = m > 0
    if not ok.any(): return np.inf, np.inf, np.inf
    r0 = (a/np.where(ok, m, np.nan)); r0 = np.nanmin(r0)
    r1_3L = np.nanmin(np.where(ok, a/(2*np.sqrt((1 - EPS[:, None])*nu*np.where(ok, m, 1))), np.nan))
    r1_L2 = np.sqrt((r0 + Gs*r0**2)/nu)
    # envelope: y^2 <= min( (z + Gs z^2)/nu , min_{s,eps} (a z - m z^2)/((1-eps) nu) ), z in [0, r0]
    zs = np.linspace(0, r0, 4001)[1:]
    A_ = a[ok]; M_ = m[ok]; E_ = np.broadcast_to((1 - EPS[:, None]), m.shape)[ok]
    f = np.min((A_[None, :]*zs[:, None] - M_[None, :]*zs[:, None]**2)/(E_[None, :]*nu), axis=1)
    f = np.minimum(f, (zs + Gs*zs**2)/nu)
    return r0, min(r1_3L, r1_L2), np.sqrt(max(f.max(), 0))
ks = np.arange(20, 500)
R = np.array([bounds(k) for k in ks])
print("Om=%.4f proxy Gs=%.3f Cbar=%.3f" % (Om, Gs, Cb))
print("  k   rho0(3L)  rho1 85:min(3L,L2)  rho1 envelope (gain)")
for k in (40, 60, 80, 100, 130, 160, 200):
    r = R[k-20]; print("  %3d  %.4f    %.4f              %.4f (x%.3f)" % (k, r[0], r[1], r[2], r[1]/r[2]))
def KE(Ct, Gt, q, col):
    r0 = np.maximum.accumulate(R[::-1, 0])[::-1]; r1 = np.maximum.accumulate(R[::-1, col])[::-1]
    for i, K in enumerate(ks):
        if (1 + J/K)**alpha*(Ct*r1[i] + Gt*r0[i]) <= q: return K
    return None
print("K_E(q) [85 rho1 | envelope rho1], Om=%.3f:" % Om)
for Ct, Gt in ((0.25, 2.0), (0.4, 2.0), (0.5, 2.0), (0.6, 3.0), (0.8, 3.0), (0.8, 4.0), (1.0, 4.0), (1.2, 5.0)):
    print("  Ct=%.2f Gt=%.1f : q=1/2: %s | %s    q=3/4: %s | %s" % (Ct, Gt, KE(Ct, Gt, .5, 1), KE(Ct, Gt, .5, 2), KE(Ct, Gt, .75, 1), KE(Ct, Gt, .75, 2)))
