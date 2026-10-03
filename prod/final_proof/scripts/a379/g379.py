"""379 = 371r made rigorous: G bound for the L-free chain of 368 add.2 by Schur tests on NONNEGATIVE separable cell majorants.
All 1-D cell sups by interval arithmetic (mpmath.iv); kernels in closed form (H1 exact); cells [0,40] h=0.01 + [40,400] h=0.5;
tail beyond 400 bounded analytically; Schur sums in float with a 1e-9 relative pad (N*eps ~ 1e-12)."""
import numpy as np
from flint import arb, ctx
ctx.prec = 80
e0 = 0.16716
ed = np.concatenate([np.arange(0, 12, 0.004), np.arange(12, 40, 0.02), np.arange(40, 400.0001, 0.5)]); a0, a1 = ed[:-1], ed[1:]; nc = len(a0); dl = a1 - a0
def ivsup(fn, sub=4):
    """rigorous sup |fn| on each cell: arb ball evaluation on sub sub-balls (subdivision tightens dependency blow-up)"""
    out = np.empty(nc)
    for i in range(nc):
        best = 0.0
        for t in range(sub):
            lo = a0[i] + dl[i]*t/sub; hi = a0[i] + dl[i]*(t+1)/sub
            x = arb((lo+hi)/2, (hi-lo)/2*(1+1e-15)); v = fn(x)
            best = max(best, float(abs(v).upper()))
        out[i] = best
    return out*(1 + 1e-12)
G = lambda x: (-(x*x)/4).exp()
pD = lambda x: x*G(x)/2
pDp = lambda x: (1 - x**2/2)*G(x)/2
SQPI = arb.pi().sqrt()
H1 = lambda x: x**3*G(x)/2 + x*G(x) - SQPI*(x/2).erf()            # = int_0^x rho^2 G (1 - rho^2/4) drho  (closed form)
print("interval cell sups ...", flush=True)
S_G = ivsup(G); S_pDp = ivsup(pDp); S_xpD = ivsup(lambda x: x*pD(x)); S_H1 = ivsup(H1)
S_f1 = ivsup(lambda x: x*G(x)*(2 - x**2/2))
# weights: w increasing => sup sqrt(w) at a1, inf at a0; v = w on [0,2], w(2)(5/(1+x^2))^1.5 beyond (decreasing)
def wpt(x): return np.exp(x**2/4) if x <= 6 else np.exp(9)*(x/6)**6.92
import os
VE=float(os.environ.get('VE','2')); VP=float(os.environ.get('VP','1.5'))
def vpt(x): return wpt(x) if x <= VE else wpt(VE)*((1+VE**2)/(1 + x**2))**VP
sqw_hi = np.array([np.sqrt(wpt(b)) for b in a1])*(1+1e-12); isqw_hi = np.array([1/np.sqrt(wpt(a)) for a in a0])*(1+1e-12)
vhi = np.array([max(vpt(a), vpt(b)) if not (a < VE < b) else wpt(VE) for a, b in zip(a0, a1)])
vlo = np.array([min(vpt(a), vpt(b)) for a, b in zip(a0, a1)])
sqv_hi = np.sqrt(vhi)*(1+1e-12); isqv_hi = 1/np.sqrt(vlo)*(1+1e-12)
E_hi = a1; ind_gt = (a1[None, :] > a0[:, None]).astype(float); ind_lt = (a0[None, :] < a1[:, None]).astype(float)
MIN = np.minimum.outer(a1, a1)
below = (a1[None, :] <= a0[:, None]); above = (a0[None, :] >= a1[:, None]); strad = ~(below | above)   # rows eta=I, cols sigma=J
def mat(K, wo, wi): return np.sqrt(dl)[:, None]*(wo[:, None]*K*wi[None, :])*np.sqrt(dl)[None, :]
def norm(M):
    M = M + 1e-300; q = np.ones(M.shape[1])
    for _ in range(400): p = M @ q; p /= p.max(); q = M.T @ p; q /= q.max()
    p = np.maximum(M @ q, 1e-300); q = np.maximum(q, 1e-300)
    return np.sqrt(((M @ q)/p).max()*((M.T @ p)/q).max())*(1 + 1e-9)
def multsup(s, wo, wi): return (s*wo*wi).max()
# kernels (separable majorants on cells)
KX = np.where(below, S_f1[None, :], 0) + np.where(above, 2*E_hi[:, None]*S_pDp[None, :], 0) + np.where(strad, np.maximum(S_f1[None, :], 2*E_hi[:, None]*S_pDp[None, :]), 0)
S_H1eta = S_H1[:, None]; S_xpDeta = S_xpD[:, None]
KSN = MIN*S_G[None, :] + np.where(below | strad, S_H1[None, :], 0) + np.where(above | strad, S_H1eta + E_hi[:, None]*(S_xpD[None, :] + S_xpDeta), 0)
KB = (E_hi/2)[:, None]*ind_gt
print("Schur norms ...", flush=True)
X = multsup(S_G, sqv_hi, isqv_hi) + norm(mat(KX, sqv_hi, isqv_hi))
BSN = multsup(np.ones(nc), sqv_hi, isqw_hi) + norm(mat(KB + e0*KSN, sqv_hi, isqw_hi))
Nn = multsup(S_G, sqw_hi, isqw_hi) + norm(mat((ivsup(lambda x: x*G(x)/2 + x*pDp(x)/2)[:, None] + (E_hi/2*S_pDp)[:, None])*ind_gt, sqw_hi, isqw_hi))
pdvw = multsup(S_pDp, sqw_hi, isqv_hi)
Kn = norm(mat(S_pDp[:, None]*MIN, sqw_hi, isqw_hi))
q = e0*X; KG = pdvw*BSN/(1 - q); muR = Nn + 0.25 + KG; cS = Kn/(1 - e0*(1 + Kn))
Gb = (1 + e0*cS)*(1 - e0)**-0.5*np.exp(2*e0*muR/(1 - e0))
tau = 0.188*1.006*Gb/1.00567; Z1 = 0.0851 + 0.03645*(tau - 0.188)
print(f"VE={VE} VP={VP} cells {nc}: eps0|X| {q:.4f}  |B+-eSN| {BSN:.4f}  |N| {Nn:.4f}  |pD'|_vw {pdvw:.4f}  |K| {Kn:.4f}  =>  KG {KG:.3f} muR {muR:.3f} cS {cS:.3f}  G <= {Gb:.2f}  Z1 <= {Z1:.4f}")

# ---- v2: nonnegative Neumann SUM  T = MP (I - e0 MX)^{-1} MB  (entrywise majorant of sum_n (-s e0)^n pD' X^n (B + s e0 SN))
import scipy.linalg as sl
MX = mat(KX, sqv_hi, isqv_hi) + np.diag(S_G*sqv_hi*isqv_hi)
MB = mat(KB + e0*KSN, sqv_hi, isqw_hi) + np.diag(np.ones(nc)*sqv_hi*isqw_hi)
mp_ = S_pDp*sqw_hi*isqv_hi
lu = sl.lu_factor(np.eye(nc) - e0*MX)
Tv = lambda x: mp_*sl.lu_solve(lu, MB @ x)
Tt = lambda y: MB.T @ sl.lu_solve(lu, mp_*y, trans=1)
q_ = np.ones(nc)
for _ in range(300):
    p_ = Tv(q_); p_ /= p_.max(); q_ = Tt(p_); q_ /= q_.max()
p_ = np.maximum(Tv(q_), 1e-300); q_ = np.maximum(q_, 1e-300)
KG2 = np.sqrt((Tv(q_)/p_).max()*(Tt(p_)/q_).max())*(1 + 1e-8)
minT = min(Tv(np.ones(nc)).min(), 0)
muR2 = Nn + 0.25 + KG2; G2 = (1 + e0*cS)*(1 - e0)**-0.5*np.exp(2*e0*muR2/(1 - e0))
tau2 = 0.188*1.006*G2/1.00567; Z12 = 0.0851 + 0.03645*(tau2 - 0.188)
print(f"v2 Neumann-sum: KG {KG2:.3f} (was {KG:.3f}) muR {muR2:.3f}  G <= {G2:.2f}  Z1 <= {Z12:.4f}  [min T 1 = {minT:.1e}]")
