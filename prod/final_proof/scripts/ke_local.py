"""85 (A1 part 1): K_E from Thm 1 + the LOCALISED mean-flow energy lemma (85 Lemma 3L) on a proxy Ubar, INDICATIVE.
Lemma 3L: for L_k(Ubar) v = g, v in V:  m z <= sqrt(1+s^2)|g|,  y <= sqrt(1+s^2)|g| / (2 sqrt((1-eps) nu m)),
   m = m(s,eps,k) = s|k|Om - sup_x [ sigma(x) + s*gam(x) + s^2 u(x)^2/(4 eps nu) ],
   u=|Ubar|, gam=|omega_bar|/2 (antisymmetric part: Im v*.(gradU)v = Im v*.W v), sigma=|sym grad Ubar|_op (pointwise).  Lemma 2 (global): y <= sqrt((z + Gs z^2)/nu) per |g|=1.
Thm 1: theta(K) = (1+delta) (Ct*sup_{k>=K} rho1 + Gt*sup_{k>=K} rho0) <= q.
usage: python3 ke_local.py base.npz [Uff=1.0] [gff=0.02]
"""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ke_resolvent import fields
nu, Om, alpha = 2/65, 0.42, 0.5
z = np.load(sys.argv[1]); xi, th, PS, OM = z['xi'], z['th'], z['PS'], z['OM']
Uff = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0; gff = float(sys.argv[3]) if len(sys.argv) > 3 else 0.02
F = fields(xi, th, PS, OM); r = np.exp(xi)[:, None]; hx = xi[1]-xi[0]; hth = th[1]-th[0]
ur = F['pt']/r; ut = -F['px']/r
d_x = lambda A: np.gradient(A, hx, axis=0, edge_order=2)/r
d_t = lambda A: (np.roll(A, -1, 1) - np.roll(A, 1, 1))/(2*hth)/r
A11 = d_x(ur); A12 = d_t(ur) - ut/r; A21 = d_x(ut); A22 = d_t(ut) + ur/r
fro2 = A11**2 + A12**2 + A21**2 + A22**2; det = A11*A22 - A12*A21
gam = np.sqrt(np.maximum(0, (fro2 + np.sqrt(np.maximum(0, fro2**2 - 4*det**2)))/2))
sig = np.sqrt(((A11 - A22)/2)**2 + ((A12 + A21)/2)**2)
u = np.hypot(ur, ut)
gamop = gam.copy(); gam = np.abs(A21 - A12)/2
print("proxy: sup|omega|/2=%.3f; " % gam.max()); print("proxy: |div| max %.2e (FD)  sup u=%.3f sup gam=%.3f sup sigma=%.3f  wall tau max=%.3f" % (np.abs(A11 + A22).max(), u.max(), gam.max(), sig.max(), np.abs(OM[0]).max()))
# pointwise triples (+ far-field point for r > R_base)
P = np.c_[sig.ravel(), gam.ravel(), u.ravel()]; P = np.r_[P, [[gff/2, gff, Uff]]]
# prune dominated points (keeps sup exact)
P = P[np.lexsort((-P[:, 2], -P[:, 1], -P[:, 0]))]
def csup(s, eps):  # sup_x [sigma + s gam + s^2 u^2/(4 eps nu)]
    return (P[:, 0] + s*P[:, 1] + s*s*P[:, 2]**2/(4*eps*nu)).max()
Gb, Gsb, Cb = gamop.max(), sig.max(), max(u.max(), Uff)   # global Lemma 3 uses 59's Gbar = sup|grad U|_op
S = np.geomspace(1e-3, 30, 300); EPS = (0.5, 0.7, 0.85, 0.95)
CS = {e: np.array([csup(s, e) for s in S]) for e in EPS}
def rho_loc(k):
    best0, best1 = np.inf, np.inf
    for e in EPS:
        m = S*k*Om - CS[e]; ok = m > 0
        if not ok.any(): continue
        r0 = np.sqrt(1 + S[ok]**2)/m[ok]; r1 = np.sqrt(1 + S[ok]**2)/(2*np.sqrt((1 - e)*nu*m[ok]))
        # choose s minimising the theta proxy later: return the pareto set's best r0 and the r1 at that s, plus best r1
        best0 = min(best0, r0.min()); best1 = min(best1, r1.min())
    if not np.isfinite(best0): return np.inf, np.inf
    return best0, min(best1, np.sqrt((best0 + Gsb*best0**2)/nu))
def rho_glob(k):  # 59-type (global sups of the same proxy), Lemma 3
    best = np.inf
    for s in S:
        c = Gb + Gsb/s + s*Cb**2/(4*nu)
        if k*Om > c: best = min(best, np.sqrt(1+s*s)/(s*(k*Om - c)))
    return best, np.sqrt((best + Gsb*best**2)/nu)
print("sups used: Cbar=%.3f Gbar=%.3f Gs_bar=%.3f ; global c* = Gbar + Cbar sqrt(Gs/nu) = %.2f (k=%.0f)" % (Cb, Gb, Gsb, Gb + Cb*np.sqrt(Gsb/nu), (Gb + Cb*np.sqrt(Gsb/nu))/Om))
# localized threshold: smallest kOm with m>0 for some s,eps
kmin = next(k for k in range(1, 2000) if any((S*k*Om - CS[e] > 0).any() for e in EPS))
print("localized: L_k(Ubar) coercive-by-energy for k >= %d (kOm = %.2f)" % (kmin, kmin*Om))
ks = np.arange(4, 600)
R_loc = np.array([rho_loc(k) for k in ks]); R_glo = np.array([rho_glob(k) for k in ks])
for k in (10, 20, 30, 40, 60, 80, 120, 200):
    i = k - 4; print("  k=%3d  loc rho0=%.4f rho1=%.3f | glob rho0=%.4f rho1=%.3f | 1/(kOm)=%.4f" % (k, *R_loc[i], *R_glo[i], 1/(k*Om)))
def KE(R, Ct, Gt, q):
    # sup over k>=K of rho0, rho1 (suffix max)
    r0 = np.maximum.accumulate(R[::-1, 0])[::-1]; r1 = np.maximum.accumulate(R[::-1, 1])[::-1]
    for i, K in enumerate(ks):
        dl = (1 + 25/K)**alpha - 1
        if (1 + dl)*(Ct*r1[i] + Gt*r0[i]) <= q: return K
    return None
print("K_E table [loc = Lemma 3L (localized), glob = Lemma 3 (global sups of the same proxy)]:")
for Ct, Gt in ((0.25, 1.0), (0.25, 2.0), (0.4, 1.5), (0.4, 2.0), (0.5, 2.0), (0.5, 3.0)):
    print("  Ct=%.2f Gt=%.1f :  q=1/2: loc %s glob %s   q=3/4: loc %s glob %s" % (Ct, Gt, KE(R_loc, Ct, Gt, .5), KE(R_glo, Ct, Gt, .5), KE(R_loc, Ct, Gt, .75), KE(R_glo, Ct, Gt, .75)))
# bootstrap level-2 constant beta(k) = (1 + kOm rho0 + Cbar rho1 + Gbar rho0)/nu at the design K
for Ct, Gt, q in ((0.25, 2.0, .5), (0.5, 2.0, .5)):
    K = KE(R_loc, Ct, Gt, q)
    if K:
        i = K - 4; r0, r1 = R_loc[i]; tht = (1+((1+25/K)**alpha-1))*(Ct*r1 + Gt*r0)
        beta = max((1 + k*Om*R_loc[k-4, 0] + Cb*R_loc[k-4, 1] + Gb*R_loc[k-4, 0])/nu for k in range(K, 599))
        print("  design Ct=%.2f Gt=%.1f K_E=%d: theta=%.3f  z_E=rho0/(1-theta)=%.4f  y_E=%.3f  |wAv| per |wf| beta/(1-theta)=%.1f" % (Ct, Gt, K, tht, r0/(1-tht), r1/(1-tht), beta/(1-tht)))
# where is the localized sup attained at the design s (diagnostic)
k = 60; e = 0.85; m = S*k*Om - CS[e]; s = S[np.nanargmin(np.sqrt(1+S**2)/np.where(m > 0, m, np.nan))]
val = sig + s*gam + s*s*u**2/(4*e*nu); i, j = np.unravel_index(np.argmax(val), val.shape)
print("diagnostic k=60 eps=.85 s*=%.3f: sup attained at r=%.3f theta=%.1f deg (sigma=%.2f gam=%.2f u=%.2f); far-field term s^2 Uff^2/(4 eps nu)=%.2f" % (s, np.exp(xi[i]), np.degrees(th[j]), sig[i, j], gam[i, j], u[i, j], s*s*Uff**2/(4*e*nu)))
