"""231: exterior E_{e->c} with the TRUE time-dependent exterior coefficients (231 §1-3). Adapted from sweep222.py.
Cases (per unit B, Omega_lo):
  M   : 222 model (pol_k16 [1,100] constants used as if they were the exterior field's).
  A   : X_A = high-k G3 inverse of L_{U^flat}, U^flat = orbit U on r>=1 (all r, incl. far field), 0 in r<1 (div-free W^{1,inf}).
        constants = max over regions (Lemma W' pointwise Schur): [1,100] R=200 s1_k16 certified (U 1.43, g_f 8.5798, g_sym 4.2924),
        Lambda1/1' on [1,100] = pol_k16 1.7767/3.194 (STAND-IN), [100,200] 0.175/0.116, r>200 Oseenlet + street (symbolic, must not exceed).
  A2  : as A, ring sups on S2 conservative (g_S = 2.5508 away-from-wall sup, U_ring = 1.43; G_omega S2 pol_k16 1.1731 kept).
  B   : 105-literal X = Oseen about e1 (U=1, g=0, Lambda=0) + E_ce's chi2 B_w u2 1_{r<rho_b} term T4 on [20, 34.7].
  Ls  : A with a street excess: Lambda1 -> max(1.7767, Ls), Lambda1' -> max(3.194, 1.8*Ls)  (sensitivity).
usage: OMP_NUM_THREADS=1 python3 sweep231.py [Omega=0.4355]"""
import sys, numpy as np
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4355
nu = 2/65; J = 16
D0S = np.geomspace(1e-7, 0.1, 600)
LAM_A = np.sqrt(((34.7**2)*(2*np.log(34.7)-1) - (20**2)*(2*np.log(20)-1))/4)   # log-Poincare on [20,34.7], v(1)=0
def steps(K, c):
    Uinf, gf, gsym, L1, L1p = c['U'], c['gf'], c['gs'], c['L1'], c['L1p']
    th = lambda s: s*(1 + J/K)**(s + 1); Omp = Om - gf/K
    aa = Uinf/np.sqrt(K); c1 = th(0.5)*L1/K**1.5; c2 = (gsym + th(0.5)*L1p/K)/K
    f = lambda Y: nu*Y*Y - (lambda T: T + c1*T*Y + c2*T*T)((1 + aa*Y)/Omp)
    lo, hi = 0.0, 1.0
    while f(hi) < 0: hi *= 2
    for _ in range(200):
        mid = (lo+hi)/2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    Y = hi; T = (1 + aa*Y)/Omp; U1 = Uinf + th(1.0)*L1/K; b1 = T + 1/Om
    P = 2*U1*K**-0.75*(b1 + 1/Om); Q = nu*K**-0.5*b1/Om; X = (P + np.sqrt(P*P + 4*Om*Q))/(2*Om)
    return T, Y, X
CORE = dict(U=1.3895, gf=8.2634, gs=4.1304, L1=1.7767, L1p=3.194)
def block(K, which, c, CX, LAM, MU=0.0):
    T, Y, X = steps(K, c)
    if which == 'core':
        S, gS, Gw, Ur, al, ga, bh = (37., 50.), 0.33650, 0.51649, c['U'], 26.05, 13.56, 14.50
        t1 = min(CX*(Om*al*K**-0.25*d**-0.5*X + Om*ga*d**1.5*K**0.5*Y + bh*np.sqrt(d)*MU) for d in D0S)
    else:
        S, gS, Gw, Ur, al, bh = (20., 24.), c['gS'], c['Gw'], c['Ur'], 10.28, 5.72
        t1 = min(CX*(Om*al*K**-0.25*d**-0.5*X + Om*bh*np.sqrt(2)*d*K**0.25*np.sqrt(T*Y)) for d in D0S)
    a, b = S; L = np.log(b/a)
    c1s, hess, lap, dlap = 1.5/(a*L), (6/L + 1.5)/(a*a*L), 6/(a*L)**2, (12/L + 12)/(a**3*L**2)
    Psi0 = t1/(Om*CX*K); gu = Y/np.sqrt(K); uS = T/K
    T2 = nu*((2*c1s + np.sqrt(2)*CX)*gu + (2*hess + lap)*uS + dlap*Psi0)
    T3 = Ur*(2*c1s*uS + lap*Psi0) + uS*(Ur*c1s + (gS*c1s + Ur*hess)*LAM) + LAM*c1s*Gw*Psi0
    T4 = LAM_A*(c.get('Bw_U', 0)*gu + c.get('Bw_g', 0)*uS) if which == 'ext' else 0.0
    return t1 + T2 + T3 + T4, t1, T2, T3, T4
ext_ring = dict(gS=0.55212, Gw=1.1731)            # pol_k16 S2 ring sups (209 table) -- stand-in
CASES = {
 'M (222 model)': dict(U=1.3895, gf=8.2634, gs=4.1304, L1=1.7767, L1p=3.194, Ur=1.3895, **ext_ring),
 'A (true U-flat)': dict(U=1.43, gf=8.5798, gs=4.2924, L1=1.7767, L1p=3.194, Ur=1.43, **ext_ring),
 'A2 (ring conserv.)': dict(U=1.43, gf=8.5798, gs=4.2924, L1=1.7767, L1p=3.194, Ur=1.43, gS=2.5508, Gw=1.1731),
 'B (Oseen e1 + Bw)': dict(U=1.0, gf=0.0, gs=0.0, L1=0.0, L1p=0.0, Ur=1.43, Bw_U=2.43, Bw_g=2.5508, **ext_ring),
}
for Ls in (3.0, 10.0):
    CASES[f'A, street Lam1={Ls}'] = dict(CASES['A (true U-flat)'], L1=max(1.7767, Ls), L1p=max(3.194, 1.8*Ls))
CASES['A, street U+0.5'] = dict(CASES['A (true U-flat)'], U=1.93, Ur=1.43)
coreE = lambda K, mu=0.0: block(K, 'core', CORE, 1.1936, 46.213, mu)[0]
print(f"Lambda_A[20,34.7] = {LAM_A:.4f}")
Ks = [120, 960, 7680, 122880, 1e6, 1e7]
for nm, c in CASES.items():
    print(nm)
    for K in Ks:
        e, t1, t2, t3, t4 = block(K, 'ext', c, 4.1300, 16.497)
        print(f"  K={K:>8g} E={e:.4g} (T1 {t1:.3g} T2 {t2:.2g} T3 {t3:.2g} T4 {t4:.2g}) xy(W2)={coreE(K)*e:.4g}")
def thresh(c, target, mu):
    g = lambda K: coreE(K, mu)*block(K, 'ext', c, 4.1300, 16.497)[0] - target
    lo, hi = 120.0, 1e10
    for _ in range(80):
        mid = np.sqrt(lo*hi); lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    return hi
for nm, c in CASES.items():
    k25w2, k25w0 = thresh(c, 2.5, 0.0), thresh(c, 2.5, 1.0)
    kk = np.geomspace(k25w0, 1e9, 200); v = [coreE(K, 1.0)*block(K, 'ext', c, 4.13, 16.497)[0] for K in kk]
    print(f"{nm}: xy<=2.5: K>={k25w2:.3e} (W2) {k25w0:.3e} (W0); xy<=2.0: {thresh(c,2.0,0.0):.3e} / {thresh(c,2.0,1.0):.3e}; mono {all(np.diff(v)<0)}")
