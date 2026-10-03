"""336 route (B): absorb the actual base profile c(tau, eta) into the level-3 operator, FLOAT Galerkin (planning, NOT certified).
Level-3 M pairing (335 Part B convention): B_i(k) = <L(e P_i k), w>_w, w = Lk, P_1 k = c k, P_2 k = c' k, P_3 k = b k'.
Route B constant:  Lam(s) := sum_i sup_k |B_i^sym(k,k)| / Q(w)   per unit e   (>= sup_k sum_i |B_i| / Q: sign-agnostic, conservative
in the sum; but a Galerkin max is a LOWER bound of each sup -- certification needs the 307/314 tail + H->w transfer, NOT done).
Also: g_c = inf_k [Q(w) - e sum_i B_i(k,k)] / ||w||^2 with the unit signs (+,+,+) and (-,-,-) (indicative only).
c(s) = A_eff(h_{1+xi} - G) + sum_n A_eff a_n e^{-n s/2} G^(n)  (330 pod fit, x_v 29.9), b = int_0 c_tau.
usage: python3 routeb336.py [NHERM] [NBUMP]   -> routeb336.json
"""
import math, json, os, sys
import numpy as np
from numpy.polynomial import hermite_e as He
HERE = os.path.dirname(os.path.abspath(__file__))
NH = int(sys.argv[1]) if len(sys.argv) > 1 else 24; NB = int(sys.argv[2]) if len(sys.argv) > 2 else 30
tr = json.load(open(os.path.join(HERE, '..', 'a327', 'trace_R300_ledger.json')))
nu = 2/65; Aeff = float(tr['D'])/math.sqrt(4*math.pi*nu); xv, R0 = 29.9, 300.0; e0 = R0**-0.5
MODES = {4: .4949, 6: .6395, 8: .2206, 10: .02878, 12: .00126}
def Gn(n, e):
    c = np.zeros(n+1); c[n] = 1; return (-1)**n*2**(-n/2)*He.hermeval(e/math.sqrt(2), c)*np.exp(-e**2/4)
hh = float(os.environ.get('H336', '0.01')); EM = float(os.environ.get('EMAX336', '150'))
eta = np.arange(-EM, EM + hh/2, hh); ae = np.abs(eta); Rr, cc = 7.0, 1.73
s_ = np.where(ae > Rr, np.sqrt(np.maximum(eta**2/16 - cc, 0)), 0.0)
mp = np.where(ae > Rr, ae/4 - s_, ae/4)
i0 = len(eta)//2; m = np.zeros_like(eta); hc = np.cumsum((mp[i0:][1:] + mp[i0:][:-1])/2)*hh
m[i0+1:] = hc; m[:i0] = hc[::-1][:i0]
wt = np.exp(2*m - 2*m[i0 + int(Rr/hh)])
d1 = lambda f: np.gradient(f, hh, axis=-1); Lop = lambda f: d1(d1(f)) + eta/2*d1(f) + f
def coeffs(s):
    xi = (xv/R0)*math.exp(-s); t = 1 + xi
    h = t**-0.5*np.exp(-eta**2/(4*t)); G = np.exp(-eta**2/4)
    c = Aeff*(h - G); b = -xi*Aeff*(-eta/(2*t))*h
    for n, a in MODES.items():
        dec = Aeff*a*math.exp(-n*s/2); c = c + dec*Gn(n, eta); b = b - n/2*dec*(Gn(n-1, eta) - Gn(n-1, np.zeros(1)))
    return c, d1(c), b
# ---- basis: odd, flux-free (int eta k = 0) ----
G1 = Gn(1, eta); em = np.exp(-(m - m[i0 + int(Rr/hh)]))
def ff(f): return f - np.sum(eta*f)/np.sum(eta*G1)*G1
B = [Gn(n, eta) for n in range(3, 2*NH + 2, 2)]
for c0 in np.geomspace(4, 120, NB):
    l = max(1.0, 0.25*c0); t = (ae - c0)/l; B.append(ff(np.where(np.abs(t) < 1, (1 - t*t)**4, 0.0)*np.sign(eta)*em))
K = np.array(B); W = Lop(K); LW = Lop(W)
ip = lambda A, C: (A*wt)@C.T*hh
Qm = -ip(LW, W); Qm = (Qm + Qm.T)/2; Xm = ip(W, W); Xm = (Xm + Xm.T)/2
# orthonormalise in Q (drop near-null directions)
Dg = 1/np.sqrt(np.diag(Qm)); Qm = Qm*Dg[:, None]*Dg[None]; Xm = Xm*Dg[:, None]*Dg[None]
ev, U = np.linalg.eigh(Qm); keep = ev > ev.max()*1e-13; T = Dg[:, None]*U[:, keep]/np.sqrt(ev[keep])
Xm = ip(W, W); Xm = (Xm + Xm.T)/2
gmin = np.linalg.eigvalsh(T.T@Xm@T).max(); g_num = 1/gmin
def lam(s):
    c, c1, b = coeffs(s); out = []; Ss = []
    for P in (c[None]*K, c1[None]*K, b[None]*d1(K)):
        Bm = ip(Lop(P), W); S = T.T@((Bm + Bm.T)/2)@T; Ss.append(S); out.append(float(np.abs(np.linalg.eigvalsh(S)).max()))
    gc = []
    for sg in (1, -1):   # gap of L_c with unit signs: inf [Q - e sg sum B]/||w||^2
        A = np.eye(T.shape[1]) - e0*sg*sum(Ss); Xt = T.T@Xm@T
        lo = np.linalg.eigvalsh(np.linalg.solve(np.linalg.cholesky(Xt), np.linalg.solve(np.linalg.cholesky(Xt), A).T)).min()
        gc.append(float(lo))
    return out, gc
res = dict(NH=NH, NB=NB, dim=int(keep.sum()), g_num=float(g_num), h=hh, emax=EM, grid={})
print('336 route B FLOAT Galerkin | basis Hermite %d + tail bumps %d (Q-rank %d) | numeric gap inf Q/||w||^2 = %.5f (cert g 0.9709)' % (NH, NB, keep.sum(), g_num))
for s in [0.0, 0.05, 0.0953, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]:
    l, gc = lam(s); res['grid'][repr(s)] = dict(lam=l, Lam=sum(l), Da3=e0*sum(l), gc=gc)
    print('  s %.4f: per-unit-e |B_i|max  ck %.5f  c\'k %.5f  bk\' %.5f  -> Lam %.5f, e0 Lam = %.6f | g_c/g_num (+,-) %.5f %.5f'
          % (s, *l, sum(l), e0*sum(l), gc[0], gc[1]))
json.dump(res, open(os.path.join(HERE, 'routeb336_%d_%d.json' % (NH, NB)), 'w'), indent=1)
# ---- adversarial: test functions OUTSIDE the basis (narrow core bumps, oscillators, straddlers, random mixes) ----
rng = np.random.default_rng(336); c, c1, b = coeffs(0.0); worst = (0, ''); n = 0
def ratio(k):
    w = Lop(k); Q = -float(np.sum(Lop(w)*w*wt)*hh)
    return sum(abs(float(np.sum(Lop(P)*w*wt)*hh)) for P in (c*k, c1*k, b*d1(k)))/Q
tests = {}
for c0 in np.arange(0.5, 14, 0.75):
    for l in (0.4, 1.0, 2.5):
        t = (ae - c0)/l; tests['bump %.2f/%.1f' % (c0, l)] = ff(np.where(np.abs(t) < 1, (1 - t*t)**4, 0.0)*np.sign(eta))
for kk in (0.5, 1, 2, 3, 5, 8, 12, 20):
    for sc in (4, 16, 64): tests['sin %g e^-eta^2/%d' % (kk, sc)] = ff(np.sin(kk*eta)*np.exp(-eta**2/sc))
for j in range(200): tests['rand %d' % j] = ff(sum(rng.normal()*Gn(nn, eta)*rng.uniform(0.2, 1) for nn in range(3, 30, 2)))
for nm, k in tests.items():
    r = ratio(k); worst = max(worst, (r, nm))
print('ADV (s=0, %d tests outside the basis): max sum_i |B_i|/Q per unit e = %.5f [%s]  vs Galerkin Lam(0) %.5f -> %s'
      % (len(tests), worst[0], worst[1], res['grid']['0.0']['Lam'], 'ok' if worst[0] <= res['grid']['0.0']['Lam']*1.001 else 'VIOLATION'))
