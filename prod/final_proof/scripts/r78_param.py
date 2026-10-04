#!/usr/bin/env python3
"""84 (r78) -- 78 §4-§8 redone PARAMETRICALLY in the exterior harmonic norm and the time-tail weight alpha.
FLOAT, INDICATIVE.  Formulas: 84_TTAIL_PARAM.md.  Imports 78's a4b_ttail (unmodified).

Exterior norms (REFEREE 78-79; 79 §3.4):
   'L1'    : 12 as is, sum_k (1+|k|) N(v_k)                          (rho = 1; C_s = 1)
   'S0.75' : weighted l2, (sum_k (1+|k|)^{2s} N(v_k)^2)^{1/2}, s = 3/4 (algebra constant C_s = 2.90)
   'S1'    : same, s = 1 (C_s = 2.14)
Time-tail weight w_k = |k|^alpha on E-hat (|k| >= K_E), l2 in k (59/72/78).

Changes vs 78 (each flagged in 84):
  * C_TA (e<-t): per-harmonic min(route (i), route (ii)) at Lambda_P = 6.025 with 79's corrected Lambda_R(k), Lambda_c(k);
    aggregated l2_k -> exterior norm (79 item 4 / referee (i): K_T = K_E).
  * E_x (e<-g): per harmonic k >= K_E, min(route (i) [78 §6], route (ii) for E-hat [84 §3, 79 §1.2 identity + single layer]),
    aggregated l2_k(w_k) -> exterior norm (sup for S_s, Cauchy-Schwarz sum for L1; 'inf' if divergent).
  * g<-P~ : trace constant c_tr (84 §2) -- option (b); option (a) (Q_DD) gives 0.
  * reverse edges z_ce, c_GammaXi x sqrt(sum_{|k|<K}(1+|k|)^{2(1-s)}) (referee 79 (a)).
  * T-row Lip rows re-booked in the exterior norm (84 §5).
Run: python3 scripts/r78_param.py > scripts/r78_param.log    (~2-4 min)
"""
import sys, os, json, math
import numpy as np
if not hasattr(np, 'trapz'): np.trapz = np.trapezoid
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import a4b_ttail as A
import ttail_KE as TK

_band_T0 = A.band_T
def _band_T(K, P, I, nb=8):
    return _band_T0(K, P, I, nb=min(nb, max(1, (K - 26)//25)))   # K = 200: only 6 bands above k = 25 (78 used 8 at K = 290)
A.band_T = _band_T

nu, Om = 2/65, 0.42
LAM = 6.025; LAM_H = 33.34; VBAR = 0.25; GA = 0.15; LR0 = 292.5
P_MAIN = (12.0, 12.0, 1.75, 0.25, 2.0)
NORMS = {'L1': (1.0, 1.0, 'l1'), 'S0.75': (0.75, 2.90, 'l2'), 'S1': (1.0, 2.14, 'l2'),
         'SP0.75': (0.75, 1.501, 'split'), 'SP1': (1.0, 1.502, 'split')}   # s, C_s, type
# 'split' (A0 / 83 extnorm_choice.json): l1_k weight (1+|k|) on |k| < K_E (= core), weighted l2_k with weight
# (1+K_E)^(1-s)(1+|k|)^s on |k| >= K_E; C_alg from extn_scan.log [1]; reverse edge factor r_c = 1.
def tside(norm): return 'l1' if NORMS[norm][2] in ('l1', 'split') else 'l2'
def eweight(kk, K, norm):
    s, Cs, typ = NORMS[norm]
    if typ == 'l1': return (1+kk)
    if typ == 'split': return (1+K)**(1-s)*(1+kk)**s
    return (1+kk)**s
ALPHAS = (0.5, 0.75, 1.0, 1.25, 1.5, 1.75)
KES = (130, 200, 290, 340)

# ---------------------------------------------------------------- 79's corrected kernel tables (a1b_kernel logs; IND)
KT = np.array([0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 400], float)
LRT = np.array([292.5, 239.6, 219.0, 167.1, 110.8, 72.6, 48.7, 34.5, 25.1, 18.2, 14.8])
LCT = np.array([188.6, 159.1, 134.1, 97.3, 50.3, 12.4, 2.96, 1.49, 0.75, 0.37, 0.24])
def LamR(k):
    """step-conservative (value at largest tabulated k' <= k); k > 400: 1.06 * 14.8 sqrt(400/k) (79: within 6% of k^-1/2)."""
    k = np.asarray(k, float)
    i = np.clip(np.searchsorted(KT, k, side='right') - 1, 0, len(KT)-1)
    v = LRT[i]
    return np.where(k > 400, np.minimum(1.06*14.8*np.sqrt(400/np.maximum(k, 1)), 14.8), v)
def LamC(k):
    k = np.asarray(k, float)
    i = np.clip(np.searchsorted(KT, k, side='right') - 1, 0, len(KT)-1)
    return np.where(k > 400, 0.24*400/np.maximum(k, 1), LCT[i])

# Lambda_S(k): 78's flat estimate, tabulated on a log grid and interpolated (log-log)
_LSK = np.unique(np.round(np.logspace(np.log10(50), 7, 26)))
_LSV = None
def LamS(k):
    global _LSV
    if _LSV is None: _LSV = np.array([A.LamS_est(float(x))[0] for x in _LSK])
    return np.exp(np.interp(np.log(np.asarray(k, float)), np.log(_LSK), np.log(_LSV)))

# ---------------------------------------------------------------- C_TA (e <- t)
def CTA_k(k, Lam=LAM):
    k = np.asarray(k, float); R = LamR(k); C = LamC(k)
    r1 = R*(k*Om/Lam**2 + 1/Lam + nu + 2*VBAR/Lam + GA/Lam**2)
    r2 = LAM_H/Lam**2 + R*(1/Lam**2 + 2*nu/Lam + nu/(98*Lam**2) + 2*VBAR/Lam + GA/Lam**2) + nu*C*(2**0.5 + 1)/Lam
    return np.minimum(r1, r2), r1, r2

def agg_tail(ck, K, norm):
    """l2_k (|k| < K) -> exterior norm.  ck: array over k = 0..K-1."""
    s, Cs, typ = NORMS[norm]; k = np.arange(K, dtype=float)
    mult = np.where(k == 0, 1.0, 2.0)
    if tside(norm) == 'l1': return math.sqrt(np.sum(mult*((1+k)*ck)**2))
    return float(np.max((1+k)**s*ck))

def C_TA(K, norm, Lam=LAM):
    return agg_tail(CTA_k(np.arange(K), Lam)[0], K, norm)

# ---------------------------------------------------------------- E_x (e <- g), per harmonic, both routes
KG_FAC = np.unique(np.concatenate([np.linspace(1, 3, 21), np.logspace(np.log10(3), 6, 70)]))
def Ex_k(k, g, P, alpha, cD):
    G, Gs, CU, Cosc, Gosc = P
    K = g['K']; k = np.asarray(k, float)
    a0 = 1/np.sqrt(g['s0']*Om*k)
    a1 = np.minimum(nu**-0.5, 1/np.sqrt(g['lam']*g['s2']*Om*k))
    a2 = g['a2']; w = k**alpha
    tr = np.sqrt((4/A.R1)*a1**2 + 2*a1*(A.C_B*a2 + 2*A.ETA1*a1 + A.ETA2*a0))/w
    lay = LamS(k)*nu*tr
    R, C = LamR(k), LamC(k)
    rhoR = np.sqrt(Om/g['s0'])*k**(0.5-alpha) + (nu*cD*a2 + CU*a1 + G*a0)/w
    r1 = R*rhoR + lay
    r2 = (LAM_H*a0 + R*(a0*(1 + nu/98 + GA) + a1*(2*nu + 2*VBAR)) + nu*C*(2**0.5+1)*a1)/w + lay
    return np.minimum(r1, r2), r1, r2, rhoR

def agg_E(fk, kk, norm):
    """l2_k over |k| >= K of per-harmonic constants fk (on grid kk) -> exterior norm; inf if divergent."""
    s, Cs, typ = NORMS[norm]
    h = (1+kk)**(1.0 if typ == 'l1' else s)*fk
    if typ == 'l2':
        return math.inf if sup_growth(h) else float(np.max(h))
    # l1: Cauchy-Schwarz: (2 sum_{k>=K} h_k^2)^{1/2}; integrate on the grid (h^2 dk), divergence test on the tail
    return l1sum(h, kk)

def l1sum(h, kk):
    """(2 sum_{k>=K} h_k^2)^{1/2} by the trapezoid rule on the grid plus the analytic power-law tail; inf if the tail exponent >= -1."""
    f2 = h**2
    p = math.log(f2[-1]/f2[-4])/math.log(kk[-1]/kk[-4])
    if p > -1.02: return math.inf
    tot = 2*(np.trapz(f2, kk) + f2[0] + f2[-1]*kk[-1]/(-p-1))
    return math.sqrt(tot)

def sup_growth(h):
    """True if h is still growing at the end of the grid (sup not attained)."""
    return h[-1] > 1.001*h[-5]

def E_x(K, g, P, alpha, cD, norm):
    kk = K*KG_FAC
    f, r1, r2, _ = Ex_k(kk, dict(g, K=K), P, alpha, cD)
    s, Cs, typ = NORMS[norm]
    if typ != 'l1':
        W = eweight(kk, K, norm); h = W*f
        return (math.inf if sup_growth(h) else float(h.max())), (float((W*r1).max()) if not sup_growth(W*r1) else math.inf)
    return agg_E(f, kk, norm), agg_E(r1, kk, norm)

# ---------------------------------------------------------------- g <- P~ trace constants (84 §2)
def trace_consts(R98=98.0, R99=99.0, ms=None):
    """per mode m: E_disc(m) = min Dirichlet energy on 1<r<98 with trace 1 at 98 (free at 1) = 2 pi m tanh(m ln 98);
    E_A(m) = min energy on 98<r<99 with trace 1 at 98, 0 at 99.  Option (b): c_tr = sup_m sqrt(E_disc/E_A) (<= 1);
    option (a) derived-trace constant c_H = sup_m sqrt(E_A/E_disc) (m >= 1)."""
    if ms is None: ms = [1, 2, 3, 5, 10, 20, 50, 98, 200, 603, 1000, 5000, 1e5]
    out = []
    for m in ms:
        m = float(m)
        Ed = 2*math.pi*m*math.tanh(m*math.log(R98))
        # f = a r^m + b r^-m, f(98) = 1, f(99) = 0; energy = 2 pi [r f f']_{98}^{99} = -2 pi 98 f'(98)
        x = m*math.log(R99/R98)
        # f(r) = sinh(m ln(99/r))/sinh(m ln(99/98));  f'(98) = -m cosh(x)/(98 sinh(x))
        EA = 2*math.pi*m/math.tanh(x)
        out.append((m, math.sqrt(Ed/EA), math.sqrt(EA/Ed)))
    return out

# ---------------------------------------------------------------- design + entries at (alpha, K, norm)
def gnorm_a(K, P, sig, lam, s0, s2, alpha, cD):
    g = A.gnorm(K, P, sig, lam, s0, s2, alpha, cD)
    if g: g['K'] = K
    return g

def design(K, P, I, sig, cD, resp, norm):
    al = I['alpha']
    def val(g):
        Ex = E_x(K, g, P, al, cD, norm)[0]
        if not math.isfinite(Ex): Ex = 1e12
        return g['Gam']*(Ex + 10*A.lip_proxy(g, K, al))
    best = None
    for lam in np.logspace(-6, -1, 11):
        for s0 in np.logspace(-2.5, 1, 8):
            for s2 in np.logspace(-2.5, 1.5, 9):
                g = gnorm_a(K, P, sig, lam, s0, s2, al, cD)
                if g is None or g['q'] > 0.9: continue
                f = val(g)
                if best is None or f < best[0]: best = (f, g)
    if best is None: return None, None
    f0, g0 = best
    def F(p):
        lam = min(max(math.exp(p[0]), 1e-6), 1e-1)
        g = gnorm_a(K, P, sig, lam, math.exp(p[1]), math.exp(p[2]), al, cD)
        if g is None or g['q'] > 0.9: return 1e99
        return val(g)
    r = minimize(F, np.log([g0['lam'], g0['s0'], g0['s2']]), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-6, maxiter=400))
    if r.fun < f0:
        g0 = gnorm_a(K, P, sig, min(max(math.exp(r.x[0]), 1e-6), 1e-1), math.exp(r.x[1]), math.exp(r.x[2]), al, cD)
    return g0, A.entries(K, P, I, g0, resp)

def Mfac(K, alpha, norm):
    """weight-conversion factors for the T-row Lip rows (84 §5)."""
    s, Cs, typ = NORMS[norm]
    kt = np.arange(K, dtype=float); mult = np.where(kt == 0, 1.0, 2.0)
    kk = K*KG_FAC
    gscr = eweight(kk, K, norm)*(K/kk)**alpha*LamR(np.maximum(kk-25, 0))/LR0
    g0 = eweight(kk, K, norm)*(K/kk)**alpha
    if typ == 'split':
        Mt0 = math.sqrt(np.sum(mult*(1+kt)**2))
        Mt = math.sqrt(np.sum(mult*((1+kt)*LamR(kt)/LR0)**2))
        Mg = math.inf if sup_growth(gscr) else float(gscr.max())
        Mg0 = math.inf if sup_growth(g0) else float(g0.max())
        rev_c = rev_t = 1.0
    elif typ == 'l1':
        Mt0 = math.sqrt(np.sum(mult*(1+kt)**2))
        Mt = math.sqrt(np.sum(mult*((1+kt)*LamR(kt)/LR0)**2))
        Mg, Mg0 = l1sum(gscr, kk), l1sum(g0, kk)
        rev_c = rev_t = 1.0
    else:
        Mt0 = (1+K)**s
        Mt = float(np.max((1+kt)**s*LamR(kt)/LR0))
        Mg = math.inf if sup_growth(gscr) else float(gscr.max())
        Mg0 = math.inf if sup_growth(g0) else float(g0.max())
        rev_c = math.sqrt(np.sum(np.where(np.arange(26) == 0, 1, 2)*(1+np.arange(26.))**(2*(1-s))))
        rev_t = math.sqrt(np.sum(mult*(1+kt)**(2*(1-s))))
    return dict(Mt0=Mt0, Mt=Mt, Mg=Mg, Mg0=Mg0, Cs=Cs, rev_c=rev_c, rev_t=rev_t)

def MP(K, alpha, norm):
    """g<-P~ weight factor sup_{k>=K} k^alpha / w_P(k) (P~ slot in the exterior norm), and the T-side factor sup_{k<K} 1/w_P = 1."""
    s, Cs, typ = NORMS[norm]
    kk = K*KG_FAC; W = eweight(kk, K, norm); h = kk**alpha/W
    return (math.inf if sup_growth(h) else float(h.max())), float(np.max(kk**alpha/np.maximum(W, kk**alpha)))

def lip_rows_param(K, g, P, I, e, norm, cD):
    """78 lip_rows with the T-row (S_*) rows re-booked in the exterior norm."""
    L = A.lip_rows(K, g, P, I, e)
    M = Mfac(K, I['alpha'], norm); al = I['alpha']; wm = K**al; Cg = I['C_grad']; Cs = M['Cs']
    unit_gg = 2*LR0*g['cinf']*g['a1']/wm
    unit_gc = 2*LR0*(A.CUJ*g['a1'] + g['a0']*Cg/math.sqrt(2))/wm
    unit_gt = 2*LR0*(g['cinf']/LAM + A.PI12*g['a1']/(LAM*wm))
    unit_Jt = L['S_Jt']
    unit_tt = L['S_tt']/math.sqrt(2*K)
    L['S_gg'] = unit_gg*M['Mg0']**2*Cs
    L['S_gc'] = unit_gc*M['Mg']*Cs
    L['S_gt'] = unit_gt*M['Mg0']*M['Mt0']*Cs
    L['S_Jt'] = unit_Jt*M['Mt']*Cs
    L['S_tt'] = unit_tt*M['Mt0']**2*Cs
    if NORMS[norm][2] == 'split' and NORMS[norm][0] == 1.0 and I['alpha'] >= 1.0:   # needs sup_l (1+l)(K/l)^alpha = Mg0 finite
        # 84 §5.2 (sharper, PROVED elementary): (1+|j+l|) <= (1+|j|) + (1+|l|) and Young.
        #  T x T : X(a*a) <= sum_k (1+|k|)|(a*a)_k| <= 2 ||(1+j)a||_l1 ||a||_l1 <= 2 Mt0 sqrt(2K) ||a||_l2^2
        #  T x E : X(a*b) <= (1 + sqrt(2K)) ||(1+|k|)(a*b)||_l2 <= (1 + sqrt(2K)) (Mt0 sup_l (K/l)^a + sqrt(2K) Mg0)
        sq = math.sqrt(2*K)
        L['S_tt'] = unit_tt*min(M['Mt0']**2*Cs, 2*M['Mt0']*sq)
        L['S_gt'] = unit_gt*min(M['Mg0']*M['Mt0']*Cs, (1 + sq)*(M['Mt0'] + sq*M['Mg0']))
    kt = np.arange(K, dtype=float)
    cOm = np.minimum(LamR(kt)*kt/LAM**2, CTA_k(kt)[2]/Om)
    L['S_Om_t'] = 2*agg_tail(cOm, K, norm)
    kk = K*KG_FAC
    fk, r1, r2, _ = Ex_k(kk, dict(g, K=K), P, al, cD)
    oth = np.minimum(LamR(kk)*np.sqrt(1/(g['s0']*Om))*kk**(0.5-al), r2/Om)
    s, _, typ = NORMS[norm]
    if typ != 'l1':
        h = eweight(kk, K, norm)*oth; L['S_Om_g'] = 2*(math.inf if sup_growth(h) else float(h.max()))
    else:
        L['S_Om_g'] = 2*agg_E(oth, kk, norm)
    L['M'] = M
    return L

def run(alpha, K, norm, P=P_MAIN, I_over=None, cache={}):
    key = (alpha, K, norm, P, tuple(sorted((I_over or {}).items())))
    if key in cache: return cache[key]
    cD = A.cDelta('DA'); sD = A.sigma_eff(P[0], P[2], 'DA')
    I = dict(A.BASE); I['alpha'] = alpha
    if I_over: I.update(I_over)
    I['LamR_K'] = float(LamR(K)); I['LamR_kmax'] = float(np.max(LamR(np.arange(K))*np.arange(K)))
    rk = ('resp', K, alpha, P)
    if rk not in cache: cache[rk] = A.E_resp(K, P, sD, cD, alpha)
    resp = cache[rk]
    if not resp: cache[key] = None; return None
    g, e = design(K, P, I, sD, cD, resp, norm)
    if g is None: cache[key] = None; return None
    g['K'] = K
    L = lip_rows_param(K, g, P, I, e, norm, cD)
    Ex, Ex_i = E_x(K, g, P, alpha, cD, norm)
    lt = ('lift',)
    if lt not in cache: cache[lt] = A.lift_consts(0.018, [0, 1, 2, 5] + [int(x) for x in np.logspace(1, 5, 41)])
    Gl = A.G_ell(K, 0.018, P, alpha, cache[lt])[0]
    rhoP_t = float(LamR(0)*0 + (K*Om/LAM**2 + 1/LAM + nu + 2*VBAR/LAM + GA/LAM**2))     # ||L_k u||_A / ||Delta u|| at K (66)
    rhoP_g = float(Ex_k(np.array([float(K)]), g, P, alpha, cD)[3][0])                   # ||L_k v||_A / ||v||_g at K (78 rho_R)
    out = dict(alpha=alpha, K=K, norm=norm, g=g, e=e, L=L, E_x=Ex, E_x_route_i=Ex_i, C_TA=C_TA(K, norm), G_l=Gl,
               MP=MP(K, alpha, norm), rhoP_t=rhoP_t, rhoP_g=rhoP_g, resp=resp)
    cache[key] = out
    return out

if __name__ == '__main__':
    print("84 r78_param.py -- 78 §4-§8 parametric in (alpha, exterior norm, K_E). FLOAT, INDICATIVE.")
    print("\n[1] C_TA per harmonic at Lambda_P = 6.025 (min of route (i), (ii)); 79 check: route (ii) k=0 at Lambda 6.03 -> 39.7")
    for k in (0, 1, 16, 128, 256, 400):
        c, r1, r2 = CTA_k(np.array([float(k)]))
        print(f"   k={k:4d}: route (i) {r1[0]:.4g}  route (ii) {r2[0]:.4g}  -> {c[0]:.4g}")
    print("   aggregated C_TA (e<-t) over |k| < K:")
    print("   " + "  ".join(f"{'K':>5s}" if False else "" for _ in []) + "K     " + "  ".join(f"{n:>9s}" for n in NORMS))
    for K in (100, 130, 200, 287, 290, 340):
        print(f"   {K:4d}  " + "  ".join(f"{C_TA(K, n):9.4g}" for n in NORMS) + f"   (L1 at Lambda=4: {C_TA(K, 'L1', 4.0):.4g}; S1 at Lambda=4: {C_TA(K, 'S1', 4.0):.4g})")
    print("\n[2] g<-P~ trace constants per mode (option (b) c_tr = sqrt(E_disc/E_A); option (a) c_H = sqrt(E_A/E_disc))")
    tc = trace_consts()
    for m, ct, cH in tc: print(f"   m={m:8.0f}: c_tr = {ct:.5f}   c_H = {cH:.4f}")
    print(f"   sup c_tr = {max(t[1] for t in tc):.5f} (-> 1 as m -> inf; m = 0 term vanishes: flux);  sup_(m>=1) c_H = {max(t[2] for t in tc):.4f} (m = 1)")
    print("\n[3] Lambda_S(k) (78 flat estimate): " + ", ".join(f"k={int(k)}: {v:.3g}" for k, v in zip(_LSK[::5], LamS(_LSK[::5]))))
    print("\n[3b] smallest K with an admissible E-hat design (q <= 0.9 on 78's design grid, lam >= 1e-6), main row")
    cD = A.cDelta('DA'); sD = A.sigma_eff(P_MAIN[0], P_MAIN[2], 'DA')
    def feas(K, al):
        return any((lambda g: g is not None and g['q'] <= 0.9)(A.gnorm(K, P_MAIN, sD, lam, s0, s2, al, cD))
                   for lam in np.logspace(-6, -1, 11) for s0 in np.logspace(-2.5, 1, 15) for s2 in np.logspace(-2.5, 1.5, 17))
    Kmin = {}
    for al in (0.5, 1.0, 1.5):
        lo, hi = 100, 200
        while hi - lo > 2:
            m = (lo + hi)//2
            if feas(m, al): hi = m
            else: lo = m
        Kmin[al] = hi
        print(f"   alpha={al}: K_min(q<=0.9) = {hi}")
    res = {'Kmin': Kmin}
    print("\n[4] entries over (alpha, K_E, norm), main row G = 12; composites as 78 (c_nn = 1, kappa_PB = 0.1, lam_tcB = 0.5)")
    for K in KES:
        for alpha in ALPHAS:
            for norm in NORMS:
                r = run(alpha, K, norm)
                tag = f"a={alpha} K={K} {norm}"
                if r is None:
                    print(f"   {tag:22s}: no E-hat design with q <= 0.9"); res[tag] = None; continue
                g, e, L = r['g'], r['e'], r['L']
                print(f"   {tag:22s}: q={g['q']:.3f} lam={g['lam']:.2g} Gam={g['Gam']:.3g} c_inf={g['cinf']:.3g} rho^={e['rho']:.3g} d={e['d']:.3g} "
                      f"A_c={e['A_c']:.4g} A_t={e['A_t']:.4g} A_g={e['A_g']:.4g} | C_TA={r['C_TA']:.4g} E_x={r['E_x']:.4g} (route i only {r['E_x_route_i']:.4g}) "
                      f"G_l={r['G_l']:.3g} MP(ext wt)={r['MP'][0]:.3g}/(omega_P)={r['MP'][1]:.3g} | S_gg={L['S_gg']:.3g} S_gt={L['S_gt']:.3g} S_tt={L['S_tt']:.3g} S_Om_g={L['S_Om_g']:.3g} S_Om_t={L['S_Om_t']:.3g} E_cc={L['E_cc']:.3g}", flush=True)
                res[tag] = dict(q=g['q'], lam=g['lam'], Gam=g['Gam'], cinf=g['cinf'], rho=e['rho'], d=e['d'], A_c=e['A_c'], A_t=e['A_t'], A_g=e['A_g'],
                                C_TA=r['C_TA'], E_x=r['E_x'], E_x_route_i=r['E_x_route_i'], G_l=r['G_l'], MP=r['MP'],
                                lip={k: v for k, v in L.items() if k != 'M'}, M=L['M'])
    with open(os.path.join(HERE, 'r78_param.json'), 'w') as f:
        json.dump(dict(res=res, trace=tc), f, indent=1, default=lambda x: None if not math.isfinite(x) else float(x))
    print("\nwrote r78_param.json")
