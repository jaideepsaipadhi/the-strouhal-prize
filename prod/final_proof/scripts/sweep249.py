"""249 (= sweep241 + the 249 per-mode L2->Y_c split factor 12.8852 rigorous / 10.75 IND). 241 §2: exterior threshold with (i) the certified Pi_1 factor c1 on the ring part T1-T3 (241 §1) and (ii) the X_A K-split
leakage term that replaces the B_w term of E_ce on the tail |k| >= K (241 §2):
    z_K = chi2 (1-Q)[(U~.grad)u2 + (u2.grad)U~] 1_{r<rho_b},  U~ = U - U_0 (tau-oscillating part; U_0 couples k -> k only)
    ||z_K||_{L2} <= Lam0o ||grad u2|| + Lam0po ||u2|| <= Lam0o K^{-1/2} Y + Lam0po T/K      (pointwise Schur in x, j != 0)
  c-row: ||Pi_1 z_K||_{Yc} <= Lam(rho_b) * cchi * ||z_K||_{L2}   (Lam(rho_b): log-Poincare on (1, 34.7), v(1)=0; cchi: 182 L2 constant)
  variants: 'split' = cchi*Lam(rho_b) (rigorous route), 'nosplit' = Lam_A[20,34.7] only (ignores the partition; reference).
Everything else = sweep231 case A (true U-flat coefficients, pol_k16 stand-ins). Float, IND evaluation.
usage: OMP_NUM_THREADS=1 python3 sweep241.py [Omega=0.4355]"""
import sys, numpy as np
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4355
nu = 2/65; J = 16
D0S = np.geomspace(1e-7, 0.1, 600)
lp = lambda a, b: np.sqrt(((b**2)*(2*np.log(b)-1) - (a**2)*(2*np.log(a)-1))/4)
LAM_A, LAM_B = lp(20, 34.7), lp(1, 34.7)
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
EXTA = dict(U=1.43, gf=8.5798, gs=4.2924, L1=1.7767, L1p=3.194, Ur=1.43, gS=0.55212, Gw=1.1731)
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
    return t1 + T2 + T3, gu, uS
coreE = lambda K, mu=0.0: block(K, 'core', CORE, 1.1936, 46.213, mu)[0]
def ext(K, c1, lk, L0, L0p):
    ring, gu, uS = block(K, 'ext', EXTA, 4.1300, 16.497)
    zK = L0*gu + L0p*uS
    return c1*ring + lk*zK, c1*ring, lk*zK
CCHI = 5.8239
VARS = {
 "c1=1.3424 + zK split 249 (rig., C2 cut)": (1.3424, 12.8852, 0.8837, 0.9070),
 "c1=1.3424 + zK split 249 (rig., C1 cut)": (1.3424, 12.8348, 0.8837, 0.9070),
 "c1=1.3424 + zK split 249 exact-dist (IND)": (1.3424, 10.75, 0.8837, 0.9070),
 '231 A (c1=1, no leak)':          (1.0,    0.0, 0, 0),
 'c1=1.3424, no leak':             (1.3424, 0.0, 0, 0),
 'c1=1.3424 + zK nosplit':         (1.3424, LAM_A, 0.8837, 0.9070),
 'c1=1.3424 + zK split (rig.)':    (1.3424, CCHI*LAM_B, 0.8837, 0.9070),
 'c1=1.3424 + zK split, S2-only Lam0': (1.3424, CCHI*LAM_B, 0.8837, 0.9070),
 '231 B-literal + c1 + split':     None,
}
del VARS['c1=1.3424 + zK split, S2-only Lam0'], VARS['231 B-literal + c1 + split']
print(f"Lam_A[20,34.7] = {LAM_A:.4f}, Lam(1,34.7) = {LAM_B:.4f}, cchi*Lam = {CCHI*LAM_B:.2f}")
for nm, v in VARS.items():
    print(nm)
    for K in (120, 7680, 1.23e5, 1e6, 1e7, 1e8):
        e, r, z = ext(K, *v); print(f"   K={K:>8g}: x={e:.4g} (ring {r:.4g}, zK {z:.3g}, zK share {z/e:.1%})  xy(W2)={coreE(K)*e:.4g}")
def thresh(v, target, mu):
    g = lambda K: coreE(K, mu)*ext(K, *v)[0] - target
    lo, hi = 120.0, 1e12
    for _ in range(90):
        mid = np.sqrt(lo*hi); lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    return hi
for nm, v in VARS.items():
    k0 = thresh(v, 2.5, 1.0); kk = np.geomspace(k0, 1e10, 200); vals = [coreE(K, 1.0)*ext(K, *v)[0] for K in kk]
    print(f"{nm}: xy<=2.5: {thresh(v,2.5,0.0):.3e} (W2) {k0:.3e} (W0); xy<=2.0: {thresh(v,2.0,0.0):.3e} / {thresh(v,2.0,1.0):.3e}; mono {all(np.diff(vals)<0)}")
