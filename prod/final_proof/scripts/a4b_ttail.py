#!/usr/bin/env python3
"""78 (A4b) -- time-tail coupling entries redone in the UNIFIED conventions:
   (i)  Stokes pairing b(x,y) = <L x, A y>, A = -P Delta (72), T-norm ||Delta u||, ||T|| <= 73.1 (71 N71-3);
   (ii) Schur gluing of the WHOLE tail T^ = T (+) E-hat against the certified core, with the SAME C (62 §4 / 75 / referee 69-(v));
   (iii) global Lambda_P = 6.025 (61 P4 with M = 603, 71 T1/T3; 54's Lambda_min);
   (iv) E-hat := {v in H^2(D), div v = 0, v = 0 on dD} at |k| >= K_E (psi''(R1) FREE, flux free; 78 §2 F1) with strong rows.
Float, INDICATIVE (orbit sups ASSUMED as in 37/47/59/69).  Formulas: 78_TTAIL_UNIFIED.md.
Run: python3 scripts/a4b_ttail.py > scripts/a4b_ttail.log      (~3-6 min on 2 cores)
Writes scripts/a4b_ttail.json (per-unit values used by z0z2_inputs_a4b.json).
"""
import sys, os, json, math
import numpy as np
from functools import lru_cache
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ttail_KE as TK
from a4b_pressure_DA import gammas
from scipy.optimize import minimize
from scipy import integrate, special

nu, Om = 2/65, 0.42
R1 = 100.0
PI12 = math.pi**-0.5
W_INV_L2 = 8.52          # ||W^-1||_{L2(D)} (47 §3)
I_W = 1.584              # 47 §3
KAPPA_R = 142.48         # sup_D W (06)
CUJ = 1 + 2**-0.5        # 69 §5
LAM_R0 = 292.5           # 66 Lambda_R at k = 0 (float)

# ------------------------------------------------------------------ pressure constants (72 / a4b_pressure_DA)
@lru_cache(None)
def gtab():
    ms = [1, 2, 3, 4, 5, 10, 20, 50, 100, 264]
    return {m: tuple(float(x) for x in gammas(m)[:2]) for m in ms}
def cDelta(space='DA'):
    i = 1 if space == 'DA' else 0
    return max((1 - g[i])**-0.5 for g in gtab().values())
def tau(m, space='DA'):
    g = gtab()[m][1 if space == 'DA' else 0]; return math.sqrt(g/(1-g))

@lru_cache(None)
def sigma_eff(G, CU, space='DA'):
    """sup_m sigma_m tau_m (72 P2); sigma_m from a7_pressure (V-profile of pi; plug-in for D(A)), tau from the space."""
    from a7_pressure import sigma as _s
    best = 0.0
    for m in (1, 2, 3, 5, 10, 20):
        best = max(best, float(_s(m, G, CU))*tau(m, space))
    return best

# ------------------------------------------------------------------ E-hat quadratic form (72 §5 + boundary term, 78 §2)
C_B = 1 + 2**-0.5        # 1 + sup_m tau_loc(m; r0 = R/4) (a4b_pressure_DA: tau_loc^2 = m/(2m+2) -> 1/2)
ETA1, ETA2 = 15/(8*25), 10/(3**0.5*25**2) + 15/(8*25)/25   # quintic cutoff on [R/4, R/2]: sup|eta'|, sup|Delta eta|
def form_Ahat(K, G, Gs, CU, Cosc, Gosc, sig, lam, s0, s2, alpha=0.5, Uout=1.25, cD=5.69, bdry=True):
    d = (1+25/K)**alpha - 1 if alpha > 0 else 0.0
    good = np.zeros(3); bad = np.zeros((3, 3))      # x = ||w A v||, y = ||w grad v||, z = ||w v||
    good[1] += nu; bad[2, 2] += Gs + d*Gosc; bad[1, 2] += d*Cosc                       # Re0
    good[2] += s0*Om*K; bad[1, 2] += s0*(CU + d*Cosc); bad[2, 2] += s0*(G + d*Gosc)     # s0 Im0
    good[0] += lam*nu                                                                   # Re2
    bad[1, 1] += lam*G; bad[0, 2] += lam*(G + sig + d*Gosc); bad[0, 1] += lam*d*Cosc
    if bdry:   # outflow term 1/2 oint U_n|d_n v|^2 <= Uout[C_B x y + (2/R + 2 eta') y^2 + |Delta eta| y z]  (78 §2.3, localised D^2)
        bad[0, 1] += lam*Uout*C_B; bad[1, 1] += lam*Uout*(2/R1 + 2*ETA1); bad[1, 2] += lam*Uout*ETA2
    good[1] += lam*s2*Om*K                                                              # s2 Im2 (direct C-S)
    bad[0, 1] += lam*s2*(CU + d*Cosc); bad[0, 2] += lam*s2*(G + d*Gosc)
    l = np.array([lam*np.hypot(1, s2), 0.0, np.hypot(1, s0)])
    M = np.diag(good) - np.diag(np.diag(bad))
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        M[i, j] -= bad[i, j]/2; M[j, i] -= bad[i, j]/2
    return M, good, l

def best_q(K, P, sig, bdry=True, cD=5.69):
    bq, bp = 9, None
    for lam in TK.grid_l:
        for s0 in TK.grid_s:
            for s2 in TK.grid_s:
                M, Dg, _ = form_Ahat(K, *P, sig, lam, s0, s2, bdry=bdry, cD=cD)
                q = TK.qval(M, Dg)
                if q < bq: bq, bp = q, (lam, s0, s2)
    f = lambda p: TK.qval(*form_Ahat(K, *P, sig, *np.exp(p), bdry=bdry, cD=cD)[:2])
    r = minimize(f, np.log(bp), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-5, maxiter=400))
    if r.fun < bq: bq, bp = r.fun, tuple(np.exp(r.x))
    return bq, bp

def K_of_q(P, sig, qt, bdry=True, cD=5.69):
    lo, hi = 14, 6000
    if best_q(hi, P, sig, bdry, cD)[0] > qt: return None
    while hi - lo > 1:
        m = (lo+hi)//2
        if best_q(m, P, sig, bdry, cD)[0] <= qt: hi = m
        else: lo = m
    return hi

@lru_cache(None)
def ksum(K, p, kmax=400000):
    k = np.arange(K, kmax, dtype=float)
    return 2*np.sum(k**(-p)) + 2*(kmax**(1-p))/(p-1)

def gnorm(K, P, sig, lam, s0, s2, alpha, cD, bdry=True):
    M, Dg, _ = form_Ahat(K, *P, sig, lam, s0, s2, alpha, cD=cD, bdry=bdry)
    q = TK.qval(M, Dg)
    if not (q < 1): return None
    rho0, rho2 = math.hypot(1, s0), math.hypot(1, s2)
    a0 = 1/math.sqrt(s0*Om*K)
    a1 = min(1/math.sqrt(nu), 1/math.sqrt(lam*s2*Om*K))
    a2 = 1/math.sqrt(lam*nu)                     # ||w A v|| <= a2 ||v||_g ;  ||w Delta v|| <= cD a2
    Gam = math.sqrt(rho0**2/(s0*Om*K) + lam*rho2**2/nu)/(1-q)
    Sa, Sb = ksum(int(K), round(2*alpha+0.5, 9)), ksum(int(K), round(2*alpha+1, 9))
    sq = math.sqrt(cD)                           # Agmon on H^1_0 (58, c_E = 1) with ||Delta v_k|| <= cD ||A v_k||
    cinf = PI12*sq*2**-0.5*(s0*lam*nu*Om)**-0.25*math.sqrt(Sa)
    wl2inf = PI12*sq*2**-0.5*K**-0.25*(s0*Om*lam*nu)**-0.25
    l1grad = math.sqrt(Sb)*(lam*s2*Om)**-0.5
    return dict(q=q, a0=a0, a1=a1, a2=a2, Gam=Gam, cinf=cinf, wl2inf=wl2inf, l1grad=l1grad, lam=lam, s0=s0, s2=s2)

# ------------------------------------------------------------------ E-hat responses (exact ellipsoid maxima, 59 §2.4 method)
def E_resp(K, P, sig, cD, alpha=0.5):
    """smallest bounds x_A, y, z per unit ||w f|| over all admissible (lam, s0, s2) (design-free operator constants)."""
    best = {}
    for lam in np.logspace(-6, 0, 13):
        for s0 in TK.grid_s:
            for s2 in np.logspace(-2.5, 1.5, 13):
                M, Dg, l = form_Ahat(K, *P, sig, lam, s0, s2, alpha, cD=cD)
                if np.linalg.eigvalsh(M)[0] <= 0: continue
                b = TK.bounds(M, l)
                for i, key in enumerate('xyz'):
                    if b[i] < best.get(key, 1e99): best[key] = b[i]
    return best

# ------------------------------------------------------------------ Lemma 78-T (band-recursive, A-pairing)
def band_T(K, P, I, nb=8):
    """top-band outputs of Sigma_tt^-1 per unit ||f||_{Y_T}: Y_n := ||grad u|| on the top n+1 bands of 25 harmonics.
    Y_n^2 <= (X/(k_n Om)) (1 + C_U Y_{n+1} + G Z_{n+1} + kappa_P^B X),  Z_n <= Y_n / Lam,  X = g_T,  k_n = K - 25(n+1).
    Start: Y_nb = X / Lam (61 P4)."""
    G, Gs, CU, Cosc, Gosc = P
    X, Lam = I['gT'], I['Lam_P']
    Y = [0.0]*(nb+1); Y[nb] = X/Lam
    for n in range(nb-1, -1, -1):
        kn = K - 25*(n+1)
        Y[n] = min(X/Lam, math.sqrt((X/(kn*Om))*(1 + CU*Y[n+1] + G*Y[n+1]/Lam + I['kappa_PB']*X)))
    # non-recursive (single pairing, 69-T style) for comparison
    cX = CU/Lam + G/Lam**2 + I['kappa_PB']
    Y1shot = min(X/Lam, math.sqrt(X*(1 + cX*X)/((K-25)*Om)))
    return Y, Y1shot

# ------------------------------------------------------------------ unified Schur entries (78 §3-§4)
def entries(K, P, I, g, resp):
    G, Gs, CU, Cosc, Gosc = P
    al = I['alpha']; Cp, Gp = Cosc/2, Gosc/2
    wp, wm = (K+24)**al, K**al
    Lam, gT = I['Lam_P'], I['gT']
    Kb = K - 25
    kap0 = W_INV_L2/Kb
    kapg = W_INV_L2/math.sqrt(Kb) + math.sqrt(math.pi*I['M_e'])/Kb             # Lemma 69-G (pairing-free)
    ell_gcX = wp*(Cp*kapg + Gp*kap0)                                            # ||w L_gc||_{X_S -> Y_E}
    ell_tg_g = (Cp*g['a1'] + Gp*g['a0'])/wm                                     # ||L_tg||_{g -> Y_T}
    ell_tg_Y = (Cp*resp['y'] + Gp*resp['z'])/wm                                 # ||L_tg L_gg^-1||_{Y_E -> Y_T} (ellipsoid)
    ell_cg_b = (Cp*I['Lam3'] + Gp)*g['a0']/wm
    ell_cg = min(ell_tg_g, ell_cg_b)
    Yb, Y1shot = band_T(K, P, I)
    m_gt = wp*(Cp*Yb[0] + Gp*Yb[0]/Lam)                                         # ||w L_gt Sigma_tt^-1||_{Y_T -> Y_E}
    cnn = I['c_nn']
    kQ1, kQ0 = cnn/math.sqrt(nu*Kb*Om), cnn/(Kb*Om)                             # band core response (ASSUMED heuristic)
    band_c = wp*(Cp*kQ1 + Gp*kQ0)                                               # ||w L_gc C (.)|| per band L2 datum (heur.)
    kappa_gct_h = band_c*(CU*Yb[1] + G*Yb[1]/Lam)                                # ||w L_gc C L_ct Sigma_tt^-1|| (heuristic composite)
    kappa_gct_np = ell_gcX*I['kappa_ctB']*gT                                    # norm-product fallback
    kappa_gct = kappa_gct_h if I['composite'] else kappa_gct_np
    s_gc_h = band_c*ell_tg_Y                                                    # ||L_gc C L_cg L_gg^-1||_{Y_E} (core path, heur.)
    s_gc_np = ell_gcX*I['kappa_QB']*min(ell_tg_Y, (Cp*I['Lam3'] + Gp)*resp['z']/wm)
    s_gc = s_gc_h if I['composite'] else s_gc_np
    Gh = g['Gam']/(1 - s_gc) if s_gc < 1 else math.inf
    mh_gt = m_gt + kappa_gct
    lY = ell_tg_Y*(1 + I['lam_tcB'])/(1 - s_gc) if s_gc < 1 else math.inf       # ||Sigma_tg Sigma_gg^-1||_{Y_E -> Y_T}
    rho = mh_gt*lY
    d = 1/(1 - rho) if rho < 1 else math.inf
    kappa_cg = I['kappa_QB']*ell_cg
    b, kct, ltc, lgc = I['beta'], I['kappa_ct'], I['lam_tc'], I['lam_gc']
    A_c = 1 + d*(kct*gT*b + kct*gT*lY*ell_gcX + kappa_cg*Gh*mh_gt*b + kappa_cg*Gh*ell_gcX)
    A_t = d*gT*(b + lY*ell_gcX)
    A_g = d*Gh*(mh_gt*b + ell_gcX)
    blocks = dict(SS_add=d*(kct*gT*ltc + kct*gT*lY*lgc + kappa_cg*Gh*mh_gt*ltc + kappa_cg*Gh*lgc),
                  ST=d*(kct*gT + kappa_cg*Gh*mh_gt), SG=d*(kct*gT*lY + kappa_cg*Gh),
                  TS=d*gT*(ltc + lY*lgc), TT=gT*d, TG=gT*lY*d, GS=d*Gh*(mh_gt*ltc + lgc), GT=Gh*mh_gt*d, GG=Gh*d)
    # 69-style comparisons: crude (norm-conversion) loop and the 69 single-pairing band output
    rho_69style = g['Gam']*wp*(Cp*Y1shot + Gp*Y1shot/Lam)*ell_tg_g*(1 + I['lam_tcB'])
    return dict(kap0=kap0, kapg=kapg, ell_gcX=ell_gcX, ell_tg_g=ell_tg_g, ell_tg_Y=ell_tg_Y, ell_cg=ell_cg, ell_cg_b=ell_cg_b,
                Yb=Yb, Y1shot=Y1shot, m_gt=m_gt, kappa_gct=kappa_gct, kappa_gct_h=kappa_gct_h, kappa_gct_np=kappa_gct_np,
                s_gc=s_gc, s_gc_h=s_gc_h, s_gc_np=s_gc_np, Gh=Gh, mh_gt=mh_gt, lY=lY, rho=rho, d=d, band_c=band_c,
                kappa_cg=kappa_cg, A_c=A_c, A_t=A_t, A_g=A_g, blocks=blocks, rho_69style=rho_69style)

# ------------------------------------------------------------------ e <- g and the design
def Ex_row(K, g, P, alpha, cD, LamR, LamS):
    """e_ext <- g per unit ||v||_g at the worst single harmonic (k = K): Lambda_R ||R_g|| + Lambda_S nu ||d_n v||_Gamma."""
    G, Gs, CU, Cosc, Gosc = P
    wk = K**alpha
    rhoR = math.sqrt(Om/g['s0'])*K**(0.5-alpha) + (nu*cD*g['a2'] + CU*g['a1'] + G*g['a0'])/wk
    tr = math.sqrt((4/R1)*g['a1']**2 + 2*g['a1']*(C_B*g['a2'] + 2*ETA1*g['a1'] + ETA2*g['a0']))/wk
    return LamR*rhoR + LamS*nu*tr, rhoR, tr

def lip_proxy(g, K, alpha):
    wm = K**alpha
    return g['cinf']*g['a1']/wm + g['wl2inf']*g['l1grad']

def design(K, P, I, sig, cD, resp, LamR, LamS):
    """objective: Gam_E * (E_x + 10 * lip_proxy)  (the theta_g-free products of rows g/e in Z0 and of a_GG x Lip_E in Z2)."""
    def val(g):
        Ex = Ex_row(K, g, P, I['alpha'], cD, LamR, LamS)[0]
        return g['Gam']*(Ex + 10*lip_proxy(g, K, I['alpha']))
    best = None
    for lam in np.logspace(-5, -1, 9):
        for s0 in np.logspace(-2.5, 1, 8):
            for s2 in np.logspace(-2.5, 1.5, 9):
                g = gnorm(K, P, sig, lam, s0, s2, I['alpha'], cD)
                if g is None or g['q'] > 0.9: continue
                f = val(g)
                if best is None or f < best[0]: best = (f, g)
    if best is None: return None, None
    f0, g0 = best
    def F(p):
        lam = min(max(math.exp(p[0]), 1e-5), 1e-1)
        g = gnorm(K, P, sig, lam, math.exp(p[1]), math.exp(p[2]), I['alpha'], cD)
        if g is None or g['q'] > 0.9: return 1e99
        return val(g)
    r = minimize(F, np.log([g0['lam'], g0['s0'], g0['s2']]), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-7, maxiter=800))
    if r.fun < f0:
        g0 = gnorm(K, P, sig, min(max(math.exp(r.x[0]), 1e-5), 1e-1), math.exp(r.x[1]), math.exp(r.x[2]), I['alpha'], cD)
    return g0, entries(K, P, I, g0, resp)

# ------------------------------------------------------------------ g <- e: lift profiles (66 §4.2) at |k| >= K_E (78 §5)
def hermite_profiles(delta):
    """quintic profiles l_j on [R-delta, R], l_j^(i)(R) = delta_ij (i,j<=2), vanishing to 2nd order at R-delta.
    l(s) = s^3 (a + b s + c s^2), s = r - (R - delta)."""
    D = delta
    A = np.array([[D**3, D**4, D**5], [3*D**2, 4*D**3, 5*D**4], [6*D, 12*D**2, 20*D**3]])
    return [np.linalg.solve(A, np.eye(3)[:, j]) for j in range(3)]

def profile_grams(delta, m, which=(0, 1), nq=60):
    co = hermite_profiles(delta)
    x, w = np.polynomial.legendre.leggauss(nq)
    s = (x+1)/2*delta; wq = w*delta/2; r = R1 - delta + s
    def ders(c):
        a, b, cc = c
        l = s**3*(a + b*s + cc*s**2)
        l1 = 3*a*s**2 + 4*b*s**3 + 5*cc*s**4
        l2 = 6*a*s + 12*b*s**2 + 20*cc*s**3
        l3 = 6*a + 24*b*s + 60*cc*s**2
        return l, l1, l2, l3
    F = [ders(co[j]) for j in which]
    n = len(which)
    Gu = np.zeros((n, n)); Gg = np.zeros((n, n)); GD = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            li, l1i, l2i, l3i = F[i]; lj, l1j, l2j, l3j = F[j]
            Gu[i, j] = np.sum(wq*r*(l1i*l1j + m*m*li*lj/r**2))
            Gg[i, j] = np.sum(wq*r*(l2i*l2j + 2*m*m*(l1i/r - li/r**2)*(l1j/r - lj/r**2)
                                    + (l1i/r - m*m*li/r**2)*(l1j/r - m*m*lj/r**2)))
            oi = l2i + l1i/r - m*m*li/r**2; oj = l2j + l1j/r - m*m*lj/r**2
            doi = l3i + l2i/r - l1i/r**2 - m*m*l1i/r**2 + 2*m*m*li/r**3
            doj = l3j + l2j/r - l1j/r**2 - m*m*l1j/r**2 + 2*m*m*lj/r**3
            GD[i, j] = np.sum(wq*r*(doi*doj + m*m*oi*oj/r**2))
    return Gu, Gg, GD

def gen_max(A, B):
    from scipy.linalg import eigh
    return float(eigh(A, B, eigvals_only=True)[-1])

def lift_consts(delta, ms=None):
    """c0(m) = sup ||u||/||Delta u||, c1(m) = sup ||grad u||/||Delta u|| over span{l0, l1} e^{im th} (m = 0: l1 only)."""
    if ms is None: ms = list(range(0, 40)) + list(range(40, 2001, 20))
    out = []
    for m in ms:
        which = (1,) if m == 0 else (0, 1)
        Gu, Gg, GD = profile_grams(delta, m, which)
        out.append((m, math.sqrt(gen_max(Gu, GD)), math.sqrt(gen_max(Gg, GD))))
    return out

def G_ell(K, delta, P, alpha, table=None):
    """sup_m w_K * ||L_K l||/||Delta l||, ||L_k l|| <= nu||Delta l|| + (|k| Om + G) ||l|| + C_U ||grad l||."""
    G, Gs, CU, Cosc, Gosc = P
    tab = table or lift_consts(delta)
    best = (0, None)
    for m, c0, c1 in tab:
        v = K**alpha*(nu + (K*Om + G)*c0 + CU*c1)
        if v > best[0]: best = (v, (m, c0, c1))
    return best

# ------------------------------------------------------------------ e <- g: Lemma 3' for E-hat (78 §6)
def I_plancherel(k):
    """||E_k||^2_{L2(R^2)} = (1/4pi^2) int dxi / (nu^2|xi|^4 + (k Om + xi_1)^2)  (Oseen tensor, P^perp projector, |.|_F^2 = 1)."""
    kO = k*Om
    def inner(rho):
        f = lambda ph: 1.0/(nu**2*rho**4 + (kO + rho*np.cos(ph))**2)
        v, _ = integrate.quad(f, 0, 2*np.pi, limit=200, points=[np.pi] if rho >= kO else None)
        return rho*v
    # split rho at kO (near-resonant ring where kO + rho cos(ph) = 0 for rho >= kO)
    pts = sorted(set([kO*0.5, kO, kO*2, 1/nu, math.sqrt(kO/nu)]))
    tot = 0.0; a = 0.0
    for b in pts + [np.inf]:
        v, _ = integrate.quad(inner, a, b, limit=400)
        tot += v; a = b
    return tot/(4*np.pi**2)

def W(x1, x2):
    r = math.hypot(x1, x2); return math.sqrt((1+r)*(1+r-x1))

def LamS_est(k):
    """single-layer constant sup_x W(x) ||E_k(x-.)||_{L2(|y|=100)}, flat near-diagonal estimate (IND):
    |E_k| ~ sqrt2 * |K0(mu s)| e^{s/(2 nu)} / (2 pi nu), mu = sqrt(1/(4nu^2) + i k Om/nu)."""
    mu = np.sqrt(1/(4*nu**2) + 1j*k*Om/nu)
    f = lambda s: abs(special.kv(0, mu*s))**2*np.exp(s/nu)
    v1, _ = integrate.quad(f, 0, 1e-3, limit=200); v2, _ = integrate.quad(f, 1e-3, 5, limit=400)
    L2 = math.sqrt(2*(v1+v2))*math.sqrt(2)/(2*math.pi*nu)
    return W(-101, 0)*L2, L2


# ------------------------------------------------------------------ Lip rows and Omega x E (78 §7)
def lip_rows(K, g, P, I, e):
    G, Gs, CU, Cosc, Gosc = P
    al = I['alpha']; Lam = I['Lam_P']; Cg = I['C_grad']; wm = K**al; sq = math.sqrt(2*K)
    LR, LRK, LRk_k = LAM_R0, I['LamR_K'], I['LamR_kmax']
    Cp, Gp = Cosc/2, Gosc/2
    rows = dict(
        T_gg=2*g['cinf']*g['a1']/wm,                                           # /th_g^2
        T_gc=2*(CUJ*g['a1'] + g['a0']*Cg/math.sqrt(2))/wm,                     # /th_g
        T_gt=2*(g['cinf']/Lam + PI12*sq*g['a1']/(Lam*wm)),                     # /(th_g th_T)
        T_Om_t=2*K/Lam**2,                                                     # /th_T   (NEW: Omega x T -> Y_T)
        E_cc=2*(2*K)**al*I_W*Cg,
        E_gc=4*(Cg*g['a0']/math.sqrt(2) + CUJ*g['a1']),                        # /th_g
        E_gg=2*2**al*(g['cinf']*g['a1'] + g['wl2inf']*g['l1grad']),            # /th_g^2
        E_gt=4*(g['wl2inf']*sq/Lam + PI12*sq*g['a1']/Lam),                     # /(th_g th_T)
        E_tt=2*(2*K)**al*PI12*sq/Lam**2,                                       # /th_T^2
        E_ct=2*(2*K)**al*(CUJ/Lam + Cg/(math.sqrt(2)*Lam**2)),                 # /th_T
        S_Jt=2*LR*((1/Lam + Cg/Lam**2) + (1/Lam + 1/Lam**2))/math.sqrt(99),   # /th_T  (66 (J,t) at Lambda = 6.025)
        S_Om_t=2*LRk_k/Lam**2,                                                 # /th_T  (66 (c,t) Omega-class, screened Lambda_R(k) k)
        S_tt=2*math.sqrt(2*K)*LR*2**-0.5*Lam**-2*(1 + 3/Lam)**0.5,             # /th_T^2
        S_gg=2*LR*g['cinf']*g['a1']/wm,                                        # /th_g^2
        S_gc=2*LR*(CUJ*g['a1'] + g['a0']*Cg/math.sqrt(2))/wm,                  # /th_g
        S_gt=2*LR*(g['cinf']/Lam + PI12*sq*g['a1']/(Lam*wm)),                  # /(th_g th_T)
        S_Om_g=2*LRK*math.sqrt(1/(g['s0']*Om))*K**(0.5-al),                    # /th_g  (per-harmonic sup; F3)
    )
    # Omega x E (F2): block form  (Sigma^^-1)_gg (i k v) = (1/Om)[v - (Sigma^^-1)_gg (Sigma^eff_gg - i k Om) v]
    lt = (Cp*g['a1'] + Gp*g['a0'])/wm
    Xi = 1 + e['Gh']*e['d']*(nu*g['a2'] + CU*g['a1'] + G*g['a0'] + (e['mh_gt']*(1 + I['lam_tcB']) + e['band_c'])*lt)
    rows['Xi_Om'] = Xi
    rows['z2x_g'] = 2*Xi/Om                                                    # Z2 row g extra (theta-free)
    rows['z2x_t'] = 2*I['gT']*(1 + I['lam_tcB'])*lt*Xi/Om                      # x theta_T/theta_g
    rows['z2x_S'] = 2*(I['kappa_ct']*I['gT']*(1 + I['lam_tcB'])*lt + e['kappa_cg'])*Xi/Om   # / theta_g
    return rows

BASE = dict(alpha=0.5, Lam_P=6.025, gT=73.1/0.85, M_e=390, Lam3=30.0, c_nn=1.0, kappa_PB=0.1, lam_tcB=0.5,
            kappa_ctB=2.0, kappa_QB=1000.0, kappa_ct=2.0, beta=1.0, lam_tc=1.0, lam_gc=1.0, C_grad=10.0, composite=1,
            LamR_K=None, LamR_kmax=None)
MAIN = ("G12 mid", (12.0, 12.0, 1.75, 0.25, 2.0))
SCEN = [MAIN, ("G11.22 mid", (11.22, 11.22, 1.75, 0.25, 2.0)), ("G10 wallGs", (10.0, 5.0, 1.75, 0.25, 2.0)),
        ("G12 pess", (12.0, 12.0, 2.10, 0.50, 6.0))]

def LamR_screened(k):
    return LAM_R0 if k == 0 else min(LAM_R0, W(-101, 0)*math.sqrt(I_plancherel(k)))

def run_case(K, P, I, cDA, resp, LamS, label, show=True):
    sD = sigma_eff(P[0], P[2], 'DA')
    g, e = design(K, P, I, sD, cDA, resp, I['LamR_K'], LamS)
    if g is None:
        if show: print(f"   {label}: no design with q <= 0.9")
        return None
    L = lip_rows(K, g, P, I, e)
    Ex, rhoR, tr = Ex_row(K, g, P, I['alpha'], cDA, I['LamR_K'], LamS)
    if show:
        print(f"  {label}: q={g['q']:.3f} (lam,s0,s2)=({g['lam']:.3g},{g['s0']:.3g},{g['s2']:.3g}) Gam_E={g['Gam']:.3g} a0={g['a0']:.3g} a1={g['a1']:.3g} a2={g['a2']:.3g} c_inf={g['cinf']:.3g}")
        print(f"      E-hat responses per ||wf||: x_A={resp['x']:.3g} y={resp['y']:.3g} z={resp['z']:.3g} | ell_tg: g-norm {e['ell_tg_g']:.3g}, Y-side {e['ell_tg_Y']:.3g} | ell_gcX={e['ell_gcX']:.3g}")
        print(f"      Lemma 78-T top bands Y_0..Y_3 = " + ", ".join(f"{y:.3g}" for y in e['Yb'][:4]) + f" (single pairing {e['Y1shot']:.3g}; crude g_T/Lam = {I['gT']/I['Lam_P']:.3g}); m_gt={e['m_gt']:.3g}")
        print(f"      kappa_gct heur {e['kappa_gct_h']:.3g} / np {e['kappa_gct_np']:.3g}; s_gc heur {e['s_gc_h']:.3g} / np {e['s_gc_np']:.3g}; "
              f"m^_gt={e['mh_gt']:.3g} lY={e['lY']:.3g} => rho^={e['rho']:.3g} d={e['d']:.3g}  (69-style loop {e['rho_69style']:.3g})")
        print(f"      Gam^_E={e['Gh']:.3g} | Z0 per eps: A_c={e['A_c']:.4g} A_t={e['A_t']:.4g} A_g={e['A_g']:.4g}   (75: A_c = 1 + kct g beta = {1+BASE['kappa_ct']*BASE['gT']*BASE['beta']:.4g}, A_t = g beta = {BASE['gT']:.3g})")
        print(f"      blocks: " + ", ".join(f"{k}={v:.3g}" for k, v in e['blocks'].items()))
        print(f"      e<-g: E_x = {Ex:.4g} (rho_R={rhoR:.3g}, trace={tr:.3g}; Lambda_R(K)={I['LamR_K']:.3g}, Lambda_S={LamS:.3g})")
        print("      Lip: " + ", ".join(f"{k}={v:.3g}" for k, v in L.items()), flush=True)
    return dict(K=K, g=g, e=e, lip=L, Ex=Ex, rhoR=rhoR, tr=tr, resp=resp)

if __name__ == '__main__':
    out = {}
    print("78 a4b_ttail.py -- unified time-tail entries (A-pairing, Schur on T(+)E-hat, Lambda_P = 6.025). FLOAT, INDICATIVE.")
    cDA, cV = cDelta('DA'), cDelta('V')
    print(f"\n[1] pressure: c_Delta(V) = {cV:.4f} (72), c_Delta(D(A)) = {cDA:.4f}; Agmon factor sqrt: {cV**.5:.4f} -> {cDA**.5:.4f}; outflow-trace constant C_B = 1 + sup tau_loc = {C_B:.4f}")
    print("\n[2] K_E: 72 form (E in V) vs E-hat (psi'' free; outflow term Uout[C_B x y + %.3f y^2 + %.4f y z], Uout = 1.25)" % (2/R1 + 2*ETA1, ETA2))
    KE = {}
    for name, P in SCEN:
        sV, sD = sigma_eff(P[0], P[2], 'V'), sigma_eff(P[0], P[2], 'DA')
        k72 = K_of_q(P, sV, 0.5, bdry=False, cD=cV); kE = K_of_q(P, sD, 0.5, bdry=True, cD=cDA)
        KE[name] = (k72, kE, sV, sD)
        print(f"   {name:11s} P={P}: sigma V/DA = {sV:.3g}/{sD:.3g};  K_E(q<=1/2): 72 {k72} -> E-hat {kE}", flush=True)
    P = MAIN[1]; sD = KE[MAIN[0]][3]
    print("   main row at K = 290, min q over (s0, s2) for fixed lam (the level-2 weight lam sets c_inf ~ lam^-1/4, a2 = (lam nu)^-1/2):")
    for lam in (1e-3, 3e-4, 1e-4, 1e-5):
        q72 = min(TK.qval(*form_Ahat(290, *P, KE[MAIN[0]][2], lam, s0, s2, cD=cV, bdry=False)[:2]) for s0 in np.logspace(-2.5, 1, 15) for s2 in np.logspace(-2.5, 1.5, 17))
        qE = min(TK.qval(*form_Ahat(290, *P, sD, lam, s0, s2, cD=cDA, bdry=True)[:2]) for s0 in np.logspace(-2.5, 1, 15) for s2 in np.logspace(-2.5, 1.5, 17))
        print(f"      lam = {lam:.0e}: 72 form q = {q72:.3f};  E-hat q = {qE:.3f}")
    out['KE'] = {k: list(v) for k, v in KE.items()}

    print("\n[4] Lambda_R(k) <= W(-101,0) ||E_k||_{L2(R^2)} (Plancherel; IND: |x| > 101 tail not bounded) and Lambda_S(k) (flat estimate; IND)")
    for k in (1, 10, 50, 100, 200, 265, 290, 400, 1000):
        I0 = math.sqrt(I_plancherel(k)); ls, l2 = LamS_est(k)
        print(f"   k={k:5d}: ||E_k||_L2 = {I0:.4g} (asympt (8 nu k Om)^-1/2 = {(8*nu*k*Om)**-0.5:.4g}) -> Lambda_R(k) <= {W(-101,0)*I0:.4g};  Lambda_S(k) ~ {ls:.4g}")
    kmax = max(range(0, 291, 5), key=lambda k: LamR_screened(k)*k)
    LRkk = LamR_screened(kmax)*kmax
    C_TA = max(LamR_screened(k)*(k*Om/6.025**2 + 1/6.025 + nu + 2*0.25/6.025 + 0.15/6.025**2) for k in range(0, 291, 5))
    print(f"   max_k<K Lambda_R(k) k = {LRkk:.4g} at k = {kmax} (k=0 kernel: {LAM_R0*290:.4g});  C_TA^R (Lambda=6.025, screened) = {C_TA:.4g} (66 k=0 only: 83)")
    out['LRkk'] = LRkk; out['C_TA'] = C_TA

    print("\n[3] unified entries, glue design (min Gam_E (E_x + 10 lip-proxy), lam in [1e-5, 1e-1], q <= 0.9)")
    for K in (290,):
        LamS = LamS_est(K)[0]; LRK = LamR_screened(K)
        for name, P in SCEN:
            sD = sigma_eff(P[0], P[2], 'DA')
            resp = E_resp(K, P, sD, cDA)
            I = dict(BASE); I['LamR_K'] = LRK; I['LamR_kmax'] = LRkk
            rec = run_case(K, P, I, cDA, resp, LamS, f"K={K} {name:11s}")
            if rec: out[f"K={K}|{name}"] = rec
    rec = out[f"K=290|{MAIN[0]}"]; resp = rec['resp']; LamS = LamS_est(290)[0]

    print("\n[5] g <- e (lift l0,l1 at |k| >= K_E -> E-hat rows): G_l = sup_m w_K (nu + (K Om + G) c0(m) + C_U c1(m)), m in [0, 1e5]")
    MS_L = [0, 1, 2, 5] + [int(x) for x in np.logspace(1, 5, 41)]
    lifttab = {}
    for delta in (0.018, 0.1, 0.5, 0.9):
        tab = lift_consts(delta, MS_L); lifttab[delta] = tab
        v, (m, c0, c1) = G_ell(290, delta, MAIN[1], 0.5, tab)
        v2 = G_ell(580, delta, MAIN[1], 0.5, tab)[0]
        print(f"   delta={delta:5.3f}: G_l(290) = {v:.4g} at m={m} (c0={c0:.3g}, c1={c1:.3g}; nu w_K = {nu*290**.5:.3g});  G_l(580)/G_l(290) = {v2/v:.3g}")
    Gl = G_ell(290, 0.018, MAIN[1], 0.5, lifttab[0.018])[0]
    e = rec['e']
    print(f"   => g<-l = theta_g/theta_l * Gam^_E d G_l = {e['Gh']*e['d']*Gl:.3g} theta_g/theta_l;  t<-l = theta_T/theta_l * g_T lY d G_l = {BASE['gT']*e['lY']*e['d']*Gl:.3g};"
          f"  c<-l = {e['d']*(BASE['kappa_ct']*BASE['gT']*e['lY'] + e['kappa_cg']*e['Gh'])*Gl:.3g}/theta_l")
    rec['G_l'] = Gl

    print("\n[7] alpha dependence (main row, K = 290)")
    P = MAIN[1]; sD = sigma_eff(P[0], P[2], 'DA')
    for al in (0.3, 0.5, 0.75, 1.0):
        I = dict(BASE); I['alpha'] = al; I['LamR_K'] = LamR_screened(290); I['LamR_kmax'] = LRkk
        r_ = E_resp(290, P, sD, cDA, al)
        g, e = design(290, P, I, sD, cDA, r_, I['LamR_K'], LamS)
        L = lip_rows(290, g, P, I, e); Ex = Ex_row(290, g, P, al, cDA, I['LamR_K'], LamS)[0]
        Gl_ = G_ell(290, 0.018, P, al, lifttab[0.018])[0]
        print(f"   alpha={al}: Gam={g['Gam']:.3g} c_inf={g['cinf']:.3g} rho^={e['rho']:.3g} A_g={e['A_g']:.3g} E_x={Ex:.3g} G_l={Gl_:.3g} "
              f"T_gg={L['T_gg']:.3g} E_gg={L['E_gg']:.3g} E_cc={L['E_cc']:.3g} Xi={L['Xi_Om']:.3g}; per-harmonic e<-g bounded: {al >= 0.5}; l1 in k (screened): {al > 1}")

    print("\n[7b] K_E raised (main row): the outflow term lets lam grow, which shrinks a2 and hence e<-g")
    for Kx in (330, 400, 500):
        I = dict(BASE); I['LamR_K'] = LamR_screened(Kx); I['LamR_kmax'] = LRkk
        r_ = E_resp(Kx, P, sD, cDA); LS = LamS_est(Kx)[0]
        g, e = design(Kx, P, I, sD, cDA, r_, I['LamR_K'], LS)
        Ex = Ex_row(Kx, g, P, 0.5, cDA, I['LamR_K'], LS)[0]
        print(f"   K={Kx}: lam={g['lam']:.3g} q={g['q']:.3f} Gam={g['Gam']:.3g} a2={g['a2']:.3g} c_inf={g['cinf']:.3g} rho^={e['rho']:.3g} A_g={e['A_g']:.3g} A_c={e['A_c']:.4g} E_x={Ex:.4g}")

    print("\n[8] sensitivities (main row, K = 290): rho^, d, A_c, A_t, A_g")
    for k, v in [('kappa_PB', 0.0), ('kappa_PB', 0.5), ('kappa_PB', 1.0), ('c_nn', 3.0), ('c_nn', 10.0), ('lam_tcB', 0.0), ('lam_tcB', 2.0),
                 ('composite', 0), ('kappa_QB', 4.0), ('kappa_QB', 30.0), ('kappa_ct', 0.1), ('beta', 0.1), ('beta', 10.0), ('Lam_P', 4.0), ('gT', 73.1)]:
        I = dict(BASE); I[k] = v; I['LamR_K'] = LamR_screened(290); I['LamR_kmax'] = LRkk
        g, e = design(290, P, I, sD, cDA, resp, I['LamR_K'], LamS)
        if g is None: print(f"   {k}={v}: no design"); continue
        print(f"   {k}={v}: rho^={e['rho']:.3g} d={e['d']:.3g} s_gc={e['s_gc']:.3g} A_c={e['A_c']:.4g} A_t={e['A_t']:.4g} A_g={e['A_g']:.4g}")

    main = out[f"K=290|{MAIN[0]}"]
    js = dict(K=290, g={k: v for k, v in main['g'].items()}, e={k: v for k, v in main['e'].items() if k not in ('Yb',)},
              Yb=main['e']['Yb'], lip=main['lip'], Ex=main['Ex'], resp=main['resp'], G_l=main['G_l'], C_TA=out['C_TA'],
              LRkk=out['LRkk'], KE=out['KE'], LamR_K=LamR_screened(290), LamS=LamS)
    with open(os.path.join(HERE, 'a4b_ttail.json'), 'w') as f:
        json.dump(js, f, indent=1, default=float)
    print("\nwrote a4b_ttail.json (main row, K = 290)")
