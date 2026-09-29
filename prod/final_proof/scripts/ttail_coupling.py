#!/usr/bin/env python3
"""69 -- time-tail (GP-E) coupling entries for the energy-route NK (docs 59, 63, 64).
Float, INDICATIVE (orbit sups ASSUMED, as in 37/47/59/60).  Formulas: 69_TTAIL_COUPLING.md §1-§6.
Run:  python3 scripts/ttail_coupling.py > scripts/ttail_coupling.log      (~1-2 min)

g-norm (69 §1.2):  ||v||_g^2 = s0 N0^2 + nu Y^2 + lam (s2 N1^2 + nu X^2),  w_k = |k|^alpha,
  N_l^2 = sum w^2 |k| Om ||grad^l v_k||^2,  Y = ||w grad v||,  X = ||w Lap v||.
Inverse (69 §1.3):  ||v||_g <= Gam_E ||w f||,  Gam_E = sqrt(rho0^2/(s0 Om K) + lam rho2^2/nu)/(1-q).
Conversions: ||w v|| <= a0 ||v||_g, ||w grad v|| <= a1 ||v||_g, ||w Lap v|| <= a2 ||v||_g.
"""
import sys, os, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ttail_KE import form_E, qval, K_of_q          # 59's quadratic form (weight commutator included)
from scipy.optimize import minimize

nu, Om = 2/65, 0.42
PI12 = math.pi**-0.5                                 # Agmon constant (58: c_E = 1 on H^1_0 with Lap in L^2)
W_INV_L2 = 8.52                                      # ||W^-1||_{L2(D)}   (47 §3, float quadrature)
I_W = 1.584                                          # ||W^-2||_{L2(D)}   (47 §3)
KAPPA_R = 142.48                                     # sup_D W            (06, PROVED)
CUJ = 1 + 2**-0.5                                    # sum_k sup|u_{c,k}| per ||x||_XS (a0 + e slots; 69 §5)

# cutoff chi(r) = eta((r-50)/48), eta = 3s^2 - 2s^3 (W^{2,inf}); chi = 1 on r >= 98, 0 on r <= 50 (69 §4.2)
C1_CHI = 1.5/48                                      # ||grad chi||_inf
C2_CHI = 6/48**2 + 1.5/(48*50)                       # ||Lap chi||_inf = sup|chi'' + chi'/r|

from functools import lru_cache
@lru_cache(maxsize=None)
def ksum(K, p, kmax=400000):
    k = np.arange(K, kmax, dtype=float)
    return 2*np.sum(k**(-p)) + 2*(kmax**(1-p))/(p-1)   # both signs, tail integral

def gnorm(K, P, lam, s0, s2, alpha):
    M, Dg, l, idx = form_E(K, *P, lam, s0, s2, alpha, True)
    q = qval(M, Dg)
    if not (q < 1): return None
    rho0, rho2 = math.hypot(1, s0), math.hypot(1, s2)
    a0 = 1/math.sqrt(s0*Om*K)
    a1 = min(1/math.sqrt(nu), 1/math.sqrt(lam*s2*Om*K))
    a2 = 1/math.sqrt(lam*nu)
    Gam = math.sqrt(rho0**2/(s0*Om*K) + lam*rho2**2/nu)/(1-q)
    Sa, Sb = ksum(int(K), round(2*alpha+0.5, 9)), ksum(int(K), round(2*alpha+1, 9))
    cinf = PI12*2**-0.5*(s0*lam*nu*Om)**-0.25*math.sqrt(Sa)          # sum_k ||v_k||_inf / ||v||_g
    # cutoff variant (69 §4.2): sum_k ||chi v_k||_inf
    cchi = PI12*(2**-0.5*(s0*lam*nu*Om)**-0.25*math.sqrt(Sa)
                 + math.sqrt(2*C1_CHI)*2**-0.5*(s0*Om*nu)**-0.25*math.sqrt(Sa)
                 + math.sqrt(C2_CHI)*(s0*Om)**-0.5*math.sqrt(Sb))
    # l2 of (w_k ||v_k||_inf):  <= PI12 2^-1/2 K^-1/4 (s0 Om lam nu)^-1/4
    wl2inf = PI12*2**-0.5*K**-0.25*(s0*Om*lam*nu)**-0.25
    # l1 of ||grad v_k||: <= sqrt(sum w^-2 |k|^-1) (lam s2 Om)^-1/2
    l1grad = math.sqrt(Sb)*(lam*s2*Om)**-0.5
    return dict(q=q, a0=a0, a1=a1, a2=a2, Gam=Gam, cinf=cinf, cchi=cchi, wl2inf=wl2inf, l1grad=l1grad,
                lam=lam, s0=s0, s2=s2)

def T_band(K, P, I):
    """band outputs of the spatial tail T per unit ||f||_{Y_T} (69 §3.2).
    crude: y = ||T||/Lam, z = ||T||/Lam^2.  kOm-aware (Lemma 69-T, PROVED given D1-b): Hilbert pairings
      N1^2 <= X + (2G/Lam^2 + CU(1+2/Lam)/Lam) X^2,  N0^2 <= (X/Lam^2)(1 + CU X/Lam + G X/Lam^2),  X = ||T||,
      band: y = N1/sqrt((K-25) Om), z = N0/sqrt((K-25) Om)."""
    G, Gs, CU, Cosc, Gosc = P
    Lam, X = I['Lam_P'], 1/(nu*(1-I['q2']))
    N1 = math.sqrt(X + (2*G/Lam**2 + CU*(1+2/Lam)/Lam)*X**2)
    N0 = math.sqrt((X/Lam**2)*(1 + CU*X/Lam + G*X/Lam**2))
    kb = math.sqrt((K-25)*Om)
    yk, zk = N1/kb, N0/kb
    return dict(y_cr=X/Lam, z_cr=X/Lam**2, y=min(yk, X/Lam), z=min(zk, X/Lam**2), N1=N1, N0=N0)

def entries(K, P, I, g):
    """per-unit coupling entries (69 §2-§6), Gauss-Seidel A (c,t first, then g); thetas applied in JSON."""
    G, Gs, CU, Cosc, Gosc = P
    al = I['alpha']; Cp, Gp = Cosc/2, Gosc/2
    wp, wm = (K+24)**al, K**al
    Lam, T = I['Lam_P'], 1/(nu*(1-I['q2']))
    Kb = K - 25
    kap0 = W_INV_L2/Kb                                                     # PROVED (e slot)
    kapg = W_INV_L2/math.sqrt(Kb) + math.sqrt(2*math.pi*I['M_e'])/(math.sqrt(2)*Kb)   # PROVED (d1/2 + e slots, Lemma 69-G)
    kapg_old = W_INV_L2*10.0                                               # 59-style C_grad = 10 plug-in (for comparison)
    ell_gc = wp*(Cp*kapg + Gp*kap0)                                        # ||w L_gc x_c||_{Y_E} per ||x_c||_XS
    ell_cg_a = (Cp*g['a1'] + Gp*g['a0'])/wm                                # ||L_cg v||_{l2L2(B-)} per ||v||_g
    ell_cg_b = (Cp*I['Lam3'] + Gp)*g['a0']/wm                              # Riesz route
    ell_cg = min(ell_cg_a, ell_cg_b)
    ell_tg = ell_cg_a
    ell_gt = wp*(Cp/Lam + Gp/Lam**2)                                       # ||w L_gt u_t|| per ||u_t||_T
    tb = T_band(K, P, I)
    beta_gc = g['Gam']*ell_gc
    beta_gt = g['Gam']*ell_gt
    kappa_cg = I['kappa_QB']*ell_cg                                        # fallback bound of the composite
    # S_g = L_gg^-1 L_{g,ct} A_ct L_{ct,g}  (69 §2.5): core path + T path (with chain -L_tc C L_cg)
    Sg_core = g['Gam']*wp*(Cp*I['kQ1'](K) + Gp*I['kQ0'](K))*ell_cg_a
    Sg_T_cr = g['Gam']*wp*(Cp*tb['y_cr'] + Gp*tb['z_cr'])*(ell_tg + I['kappa_tcQ']*ell_cg_a)
    Sg_T    = g['Gam']*wp*(Cp*tb['y'] + Gp*tb['z'])*(ell_tg + I['kappa_tcQ']*ell_cg_a)
    zeg1 = I['z_eI']*KAPPA_R*g['cinf']
    Cg = I['C_grad']; sq = math.sqrt(2*K)
    lip = dict(
        T_gg = 2*g['cinf']*g['a1']/wm,
        T_gc = 2*(CUJ*g['a1'] + g['a0']*Cg/math.sqrt(2))/wm,
        T_gt = 2*(g['cinf']/Lam + PI12*sq*g['a1']/(Lam*wm)),
        E_cc = 2*(2*K)**al*I_W*Cg,
        E_gc = 4*(Cg*g['a0']/math.sqrt(2) + CUJ*g['a1']),
        E_gg = 2*2**al*(g['cinf']*g['a1'] + g['wl2inf']*g['l1grad']),
        E_gt = 4*(g['wl2inf']*sq/Lam + PI12*sq*g['a1']/Lam),
        E_tt = 2*(2*K)**al*PI12*sq/Lam**2,
        E_ct = 2*(2*K)**al*(CUJ/Lam + Cg/(math.sqrt(2)*Lam**2)),
        S_gI = 2*KAPPA_R**2*g['cinf'],
    )
    return dict(kap0=kap0, kapg=kapg, kapg_old=kapg_old, ell_gc=ell_gc, ell_cg_a=ell_cg_a, ell_cg_b=ell_cg_b,
                ell_tg=ell_tg, ell_gt=ell_gt, beta_gc=beta_gc, beta_gt=beta_gt, kappa_cg=kappa_cg, T=T,
                Sg_core=Sg_core, Sg_T_cr=Sg_T_cr, Sg_T=Sg_T, Sg=Sg_core+Sg_T, tb=tb, zeg1=zeg1, lip=lip,
                win=kappa_cg*beta_gc)

def design(K, P, I, obj='glue'):
    """(lam, s0, s2): 'q' = 59 min-q; 'glue' = min ||S_g|| + beta_gc*ell_cg*kappa_QB/1e3 + 1e-3*c_inf (lam in [1e-3, 1e-1])."""
    def val(g, e):
        return g['q'] if obj == 'q' else e['Sg'] + e['beta_gc']*e['ell_cg_a'] + 1e-3*g['cinf']
    best = None
    for lam in np.logspace(-3, -1, 5):
        for s0 in np.logspace(-2.5, 1, 8):
            for s2 in np.logspace(-2.5, 1, 8):
                g = gnorm(K, P, lam, s0, s2, I['alpha'])
                if g is None or g['q'] > 0.9: continue
                e = entries(K, P, I, g)
                f = val(g, e)
                if best is None or f < best[0]: best = (f, g)
    f0, g0 = best
    def F(p):
        lam = min(max(math.exp(p[0]), 1e-3), 1e-1)
        g = gnorm(K, P, lam, math.exp(p[1]), math.exp(p[2]), I['alpha'])
        if g is None or g['q'] > 0.9: return 1e99
        return val(g, entries(K, P, I, g))
    r = minimize(F, np.log([g0['lam'], g0['s0'], g0['s2']]), method='Nelder-Mead',
                 options=dict(xatol=1e-3, fatol=1e-7, maxiter=600))
    if r.fun < f0:
        g0 = gnorm(K, P, min(max(math.exp(r.x[0]), 1e-3), 1e-1), math.exp(r.x[1]), math.exp(r.x[2]), I['alpha'])
    return g0, entries(K, P, I, g0)

BASE = dict(alpha=0.5, Lam_P=4.0, q2=0.3, C_grad=10.0, kappa_QB=1000.0, beta_tc=1.0, Lam3=30.0, z_eI=2.6e3,
            M_e=390, kappa_tcQ=0.5,
            kQ1=lambda K: 1/math.sqrt(nu*(K-25)*Om), kQ0=lambda K: 1/((K-25)*Om))   # c_nn = 1 heuristics (ASSUMED)

SCEN = [  # name, (G, Gs, CU, Cosc, Gosc), K_E
    ("G10 mid",   (10.0, 10.0, 1.75, 0.25, 2.0), 290),
    ("G12 mid",   (12.0, 12.0, 1.75, 0.25, 2.0), 290),
    ("G12 mid",   (12.0, 12.0, 1.75, 0.25, 2.0), 340),
    ("G10 wallGs",(10.0,  5.0, 1.75, 0.25, 2.0), 290),
    ("G12 pess",  (12.0, 12.0, 2.10, 0.50, 6.0), 340),
    ("G12 pess",  (12.0, 12.0, 2.10, 0.50, 6.0), 290),
]

if __name__ == '__main__':
    print(f"nu={nu:.5f} Om={Om}  69 ttail_coupling.py  (INDICATIVE; sups ASSUMED; D1-b pressure term = 0 as in 59)")
    print(f"cutoff chi: ||grad chi|| = {C1_CHI:.5f}, ||Lap chi|| <= {C2_CHI:.6f};  C_u^J = {CUJ:.4f}")
    print("\n[0] K_E(q<=1/2), K_E(q<=3/4) at alpha = 1/2 for the scenario sups (59 form incl. G_osc commutator)")
    for name, P, K in [SCEN[0], SCEN[1], SCEN[3], SCEN[4]]:
        print(f"  {name:10s} P={P}: K_E(1/2) = {K_of_q(P, 0.5)}   K_E(3/4) = {K_of_q(P, 0.75)}")
    out = {}
    for obj in ('q', 'glue'):
        print(f"\n[1:{obj}] per-unit entries (Gauss-Seidel A), design objective = {obj}")
        for name, P, K in SCEN:
            g, e = design(K, P, BASE, obj)
            out[f"{name}|K{K}|{obj}"] = dict(g=g, e={k: v for k, v in e.items() if k not in ('lip', 'tb')}, tb=e['tb'], lip=e['lip'], P=P, K=K)
            tb = e['tb']
            print(f"  {name:10s} K_E={K} q={g['q']:.3f} (lam,s0,s2)=({g['lam']:.3g},{g['s0']:.3g},{g['s2']:.3g}) Gam_E={g['Gam']:.3g} "
                  f"a0={g['a0']:.3g} a1={g['a1']:.3g} a2={g['a2']:.3g} c_inf={g['cinf']:.3g} c_chi={g['cchi']:.3g}")
            print(f"      kap0={e['kap0']:.3g} kapg={e['kapg']:.3g} (59-style {e['kapg_old']:.3g}) | ell_gc={e['ell_gc']:.3g} "
                  f"ell_cg(a/b)={e['ell_cg_a']:.3g}/{e['ell_cg_b']:.3g} ell_tg={e['ell_tg']:.3g} ell_gt={e['ell_gt']:.3g}")
            print(f"      beta_gc={e['beta_gc']:.3g} beta_gt={e['beta_gt']:.3g} kappa_cg(kQB=1e3)={e['kappa_cg']:.3g} window kappa_cg*beta_gc={e['win']:.3g} | "
                  f"T band y/z crude {tb['y_cr']:.3g}/{tb['z_cr']:.3g} kOm {tb['y']:.3g}/{tb['z']:.3g}")
            print(f"      ||S_g||: core {e['Sg_core']:.3g} + T {e['Sg_T']:.3g} (crude T {e['Sg_T_cr']:.3g}) = {e['Sg']:.3g} | c_tg(1)={e['T']*e['ell_tg']:.3g}+beta_tc*kappa_cg | z_eg(1)[design I]={e['zeg1']:.3g}")
            print("      Lip: " + ", ".join(f"{k}={v:.3g}" for k, v in e['lip'].items()))
    print("\n[2] window product kappa_cg*beta_gc vs kappa_QB (G12 mid, K_E=290, glue design); need kappa_cg*beta_gc*||E^p|| << 1")
    P = SCEN[1][1]
    for kq in (4, 30, 1e2, 1e3, 1.2e4):
        I = dict(BASE); I['kappa_QB'] = kq
        g, e = design(290, P, I, 'glue')
        print(f"  kappa_QB={kq:8.3g}: kappa_cg={e['kappa_cg']:.3g} beta_gc={e['beta_gc']:.3g} product={e['win']:.3g}")
    print("\n[3] alpha dependence (G12 mid, K_E=290, glue design): alpha > 1/4 needed (c_inf, Lip)")
    for al in (0.3, 0.5, 0.75, 1.0, 1.5):
        I = dict(BASE); I['alpha'] = al
        g, e = design(290, P, I, 'glue')
        print(f"  alpha={al}: q={g['q']:.3f} Gam_E={g['Gam']:.3g} c_inf={g['cinf']:.3g} ||S_g||={e['Sg']:.3g} beta_gc={e['beta_gc']:.3g} "
              f"Lip T_gg={e['lip']['T_gg']:.3g} E_gg={e['lip']['E_gg']:.3g} E_cc={e['lip']['E_cc']:.3g}")
    print("\n[4] Lam_P dependence (G12 mid, K_E=290): 61 global Lam vs 54 Lam_min vs element-local")
    for Lam in (4.0, 6.03, 10.0, 34.5):
        I = dict(BASE); I['Lam_P'] = Lam
        g, e = design(290, P, I, 'glue')
        print(f"  Lam_P={Lam}: ||S_g|| = {e['Sg']:.3g} (T path {e['Sg_T']:.3g}, crude {e['Sg_T_cr']:.3g}); beta_gt={e['beta_gt']:.3g}")
    print("\n[5] c_nn (core non-normality) in the S_g core path (G12 mid, K_E=290)")
    for c in (1, 3, 10, 30):
        I = dict(BASE); I['kQ1'] = lambda K, c=c: c/math.sqrt(nu*(K-25)*Om); I['kQ0'] = lambda K, c=c: c/((K-25)*Om)
        g, e = design(290, P, I, 'glue')
        print(f"  c_nn={c}: S_g core path {e['Sg_core']:.3g}, total {e['Sg']:.3g}")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ttail_coupling.json'), 'w') as f:
        json.dump(out, f, indent=1, default=float)
