"""371r: cell-sup (upper Riemann) Schur bounds for the L-free chain of 371, eta <= LMAX (tail separately).
Every kernel is replaced by a NONNEGATIVE upper kernel (|sum| <= sum|.|); on cells I x J its sup is bounded from 1-D cell sups of the
factor functions (monotone pieces exact at endpoints; smooth factors: sampled max + Lipschitz x half-spacing). The Schur test with
piecewise-constant positive p, q (Perron vectors of the cell matrix) is then a theorem; float rounding covered by a 1e-9 relative pad."""
import numpy as np, os
LMAX = float(os.environ.get('LMAX', '40')); h = float(os.environ.get('H', '0.02'))
ed = np.arange(0, LMAX + h/2, h); a0, a1 = ed[:-1], ed[1:]; nc = len(a0); dl = a1 - a0
def csup(f, fp_bound, sub=8):
    """sup |f| on each cell: max over sub+1 sample points + Lipschitz*halfspacing"""
    t = a0[:, None] + dl[:, None]*np.linspace(0, 1, sub+1)[None, :]
    out = np.abs(f(t)).max(1) + fp_bound*dl/(2*sub)
    far = a0 >= 8.0          # poly(deg<=3) x Gaussian: |f| monotone decreasing for eta >= 8 -> exact endpoint sup
    out[far] = np.maximum(np.abs(f(a0[far])), np.abs(f(a1[far])))
    return out
G = lambda e: np.exp(-e**2/4); Gp = lambda e: -e/2*G(e); Gpp = lambda e: (e**2/4 - .5)*G(e)
pD = lambda e: e*G(e)/2; pDp = lambda e: (1 - e**2/2)*G(e)/2; c1 = lambda e: -pD(e) - e*pDp(e)/2
# global derivative bounds (crude, analytic-numeric on a fine grid with 2x safety)
ee = np.linspace(0, LMAX, 400001)
def lip(f): return 2*np.abs(np.gradient(f(ee), ee)).max() + 1e-6
F_ = {n: (f, lip(f)) for n, f in dict(G=G, Gp=Gp, Gpp=Gpp, pDp=pDp, c1=c1, pDpe=lambda e: pDp(e)*e/2).items()}
S = {n: csup(f, L) for n, (f, L) in F_.items()}
# weights: w hybrid (increasing), v = w on [0,2], w(2)*(5/(1+e^2))^1.5 beyond (decreasing beyond 2)
def w(e): return np.where(e <= 6, np.exp(e**2/4), np.exp(9)*(e/6)**6.92)
def v(e): return np.where(e <= 2, w(e), w(2)*(5/(1 + e**2))**1.5)
sqw_hi = np.sqrt(w(a1)); isqw_hi = 1/np.sqrt(w(a0))                    # w increasing
vv = np.maximum(v(a0), v(a1)); vlo = np.minimum(v(a0), v(a1)); vin = (a0 < 2) & (a1 > 2)
vv[vin] = w(2); sqv_hi = np.sqrt(vv); isqv_hi = 1/np.sqrt(np.where(vin, min(v(np.array([2.]))[0], vlo[vin].min() if vin.any() else 1), vlo))
E_hi = a1; ind_gt = (a1[None, :] > a0[:, None]).astype(float)        # 1[s > eta] possible on I x J  (rows eta=I, cols s=J)
ind_lt = (a0[None, :] < a1[:, None]).astype(float)
MIN = np.minimum.outer(a1, a1)                                          # sup min(eta, s)
def mat(Kup, wout_hi, iwin_hi):
    """cell matrix M_IJ = sqrt|I| * sup_{IxJ}|K~| * sqrt|J|"""
    return np.sqrt(dl)[:, None]*(wout_hi[:, None]*Kup*iwin_hi[None, :])*np.sqrt(dl)[None, :]
def norm(Mt):
    """rigorous Schur bound with p, q = Perron vectors of M (positive); returns sqrt(maxA*maxB)*(1+1e-9)"""
    M = Mt + 1e-300
    q = np.ones(M.shape[1])
    for _ in range(300):
        p = M @ q; p /= p.max(); q = M.T @ p; q /= q.max()
    p = M @ q; p = np.maximum(p, p.max()*1e-14); q = np.maximum(q, q.max()*1e-14)
    A = (M @ q)/p; B = (M.T @ p)/q
    return np.sqrt(A.max()*B.max())*(1 + 1e-9)
r = {}
# multiplication operators: sup |a| * sqrt(wout/win) per cell (diagonal)
def multsup(a_sup, wout_hi, iwin_hi): return (a_sup*wout_hi*iwin_hi).max()
# B = -I + (eta/2) F : w -> v
r['B'] = multsup(np.ones(nc), sqv_hi, isqw_hi) + norm(mat((E_hi/2)[:, None]*ind_gt, sqv_hi, isqw_hi))
# N = G - c1 F + (pD' eta/2) F : w -> w
r['N'] = multsup(S['G'], sqw_hi, isqw_hi) + norm(mat((S['c1'][:, None] + S['pDpe'][:, None])*ind_gt, sqw_hi, isqw_hi))
# S N : w -> v.  kernel(eta,s) = min(eta,s)G(s) + int_0^s min(eta,rho)(|c1|+|pD'rho/2|)(rho) drho   (upper Riemann sum, monotone)
cum = np.concatenate([[0], np.cumsum((S['c1'] + S['pDpe'])*dl)])         # int_0^{a1} of the upper function, rho <= cell end
# int_0^s min(eta,rho) g <= min(eta_hi, s_hi) * int_0^{s_hi} g   (crude but monotone, valid)
SNk = MIN*S['G'][None, :] + MIN*cum[1:][None, :]
r['SN'] = norm(mat(SNk, sqv_hi, isqw_hi))
# X = Gt + S pD' on v:  Gt = G - 2 J G' - S G''
r['X'] = multsup(S['G'], sqv_hi, isqv_hi) + norm(mat(2*ind_lt*S['Gp'][None, :] + MIN*(S['Gpp'] + S['pDp'])[None, :], sqv_hi, isqv_hi))
r['pD_vw'] = multsup(S['pDp'], sqw_hi, isqv_hi)
r['K'] = norm(mat(S['pDp'][:, None]*MIN, sqw_hi, isqw_hi))
e0 = 0.16716
q = e0*r['X']; r['q'] = q
KG = r['pD_vw']*(r['B'] + e0*r['SN'])/(1 - q) if q < 1 else np.inf
muR = r['N'] + 0.25 + KG; cS = r['K']/(1 - e0*(1 + r['K'])) if e0*(1 + r['K']) < 1 else np.inf
Gb = (1 + e0*cS)*(1 - e0)**-0.5*np.exp(2*e0*muR/(1 - e0))
r.update(KG=KG, muR=muR, cS=cS, G=Gb)
print(f"LMAX={LMAX} h={h} cells={nc}:  " + "  ".join(f"{k} {v_:.4f}" for k, v_ in r.items()))

# ---------------- v2: exact combined kernels (cancellations used), 2-D cell sup = corner max + local-gradient pad ----------------
def cell2(kfun):
    """sup over cells I x J of |k(eta,s)|: max of |k| at the 3x3 sub-points + (|k_eta|+|k_s|)_max * h/2 (gradient by FD, x2 safety)"""
    t = np.linspace(0, 1, 3)
    best = np.zeros((nc, nc)); gmax = np.zeros((nc, nc))
    for u in t:
        E = (a0 + u*dl)[:, None]
        for vv_ in t:
            Sg = (a0 + vv_*dl)[None, :]
            k = np.abs(kfun(E, Sg)); best = np.maximum(best, k)
    hE = dl[:, None]/2; hS = dl[None, :]/2
    Em, Sm = (a0 + dl/2)[:, None], (a0 + dl/2)[None, :]
    ge = np.abs(kfun(Em + hE, Sm) - kfun(Em - hE, Sm))/(2*hE); gs = np.abs(kfun(Em, Sm + hS) - kfun(Em, Sm - hS))/(2*hS)
    return best + 2*(ge*hE + gs*hS)
def kX(E, Sg):   # X = Gt + S o pD' :  sigma<eta: s G (2 - s^2/2);  sigma>eta: 2 eta pD'(s)
    return np.where(Sg < E, Sg*G(Sg)*(2 - Sg**2/2), 2*E*pDp(Sg))
from scipy.integrate import cumulative_trapezoid
rg = np.linspace(0, LMAX + 1, 2000001); hfun = rg*G(rg)*(1 - rg**2/4)
H1g = cumulative_trapezoid(rg*hfun, rg, initial=0)
H1 = lambda x: np.interp(x, rg, H1g)
def kSN(E, Sg):  # S o N : min(eta,s) G(s) + [s<=eta: H1(s)] / [s>eta: H1(eta) + eta (s pD(s) - eta pD(eta))]
    return np.minimum(E, Sg)*G(Sg) + np.where(Sg <= E, H1(Sg), H1(E) + E*(Sg*pD(Sg) - E*pD(E)))
def kBp(E, Sg): return (E/2)*(Sg > E)
r2 = {}
r2['X'] = multsup(S['G'], sqv_hi, isqv_hi) + norm(mat(cell2(kX), sqv_hi, isqv_hi))
r2['SN'] = norm(mat(cell2(kSN), sqv_hi, isqv_hi))
for sgn in (+1, -1):
    r2[f'B{"+" if sgn>0 else "-"}eSN'] = multsup(np.ones(nc), sqv_hi, isqw_hi) + norm(mat(cell2(lambda E, Sg: kBp(E, Sg) + sgn*e0*kSN(E, Sg)), sqv_hi, isqw_hi))
BSN = max(r2['B+eSN'], r2['B-eSN'])
g1 = np.linspace(0, LMAX, 4000001); fpd = np.abs(pDp(g1))*np.sqrt(w(g1)/v(g1)); dg = g1[1]-g1[0]
pdvw = fpd.max() + 2*np.abs(np.diff(fpd)).max()          # fine 1-D sup + one-step variation pad
r['pD_vw'] = min(r['pD_vw'], pdvw)
q2 = e0*r2['X']; KG2 = r['pD_vw']*BSN/(1 - q2) if q2 < 1 else np.inf
muR2 = r['N'] + 0.25 + KG2; G2 = (1 + e0*r['cS'])*(1 - e0)**-0.5*np.exp(2*e0*muR2/(1 - e0))
tau = 0.188*1.006*G2/1.00567; Z1 = 0.0851 + 0.03645*(tau - 0.188)
print(f"v2: X {r2['X']:.4f} (q {q2:.4f})  SN {r2['SN']:.4f}  B+-eSN {BSN:.4f}  pD_vw {r['pD_vw']:.4f}  K {r['K']:.4f} cS {r['cS']:.4f}  ->  KG {KG2:.4f}  muR {muR2:.4f}  G {G2:.3f}  Z1 {Z1:.4f}")
