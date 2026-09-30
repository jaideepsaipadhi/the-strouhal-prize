"""230 (from sweep222): exterior block with the Pi_2-leakage factor c1 = sup_m ||Pi_1||_{Yc, S2-supported} multiplying E_{e->c}.
usage: python3 sweep230.py Omega c1 [c1b ...]
222: exterior ring block E_{e->c} resweep with the decided test space (core H^{-1}(D2): C_chi, Lambda_S with v(1)=0)
and the fallback (whole-plane dual: 9.062 / 24); T1 in the 214 trace form; certified 214 scale constants (no pin203b).
Core block E_c re-evaluated with certified alpha/gamma/bhat (26.05/13.56/14.50). x.y := ||E_c||*||E_{e->c}|| (209 convention).
Float (IND) evaluation of closed-form bounds; orbit constants pol_k16 (209). usage: python3 sweep222.py [Omega=0.4355]"""
import sys, numpy as np
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4355
C1S = [float(a) for a in sys.argv[2:]] or [1.0, 1.3415, 1.4079, 2.4956, 2.6303]
nu = 2/65; J = 16
Uinf, gf, gsym, L1, L1p = 1.3895, 8.2634, 4.1304, 1.7767, 3.194
D0S = np.geomspace(1e-7, 0.1, 600)
def steps(K):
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
def block(K, which, CX, LAM, MU=0.0):
    T, Y, X = steps(K)
    if which == 'core':
        S, gS, Gw, al, ga, bh = (37., 50.), 0.33650, 0.51649, 26.05, 13.56, 14.50
        t1 = min(CX*(Om*al*K**-0.25*d**-0.5*X + Om*ga*d**1.5*K**0.5*Y + bh*np.sqrt(d)*MU) for d in D0S)
    else:   # exterior: whole-plane X, Lemma T trace form (214 §4), W2 (mu = 0)
        S, gS, Gw, al, bh = (20., 24.), 0.55212, 1.1731, 10.28, 5.72
        t1 = min(CX*(Om*al*K**-0.25*d**-0.5*X + Om*bh*np.sqrt(2)*d*K**0.25*np.sqrt(T*Y)) for d in D0S)
    a, b = S; L = np.log(b/a)
    c1s, hess, lap, dlap = 1.5/(a*L), (6/L + 1.5)/(a*a*L), 6/(a*L)**2, (12/L + 12)/(a**3*L**2)
    Psi0 = t1/(Om*CX*K); gu = Y/np.sqrt(K); uS = T/K
    T2 = nu*((2*c1s + np.sqrt(2)*CX)*gu + (2*hess + lap)*uS + dlap*Psi0)
    T3 = Uinf*(2*c1s*uS + lap*Psi0) + uS*(Uinf*c1s + (gS*c1s + Uinf*hess)*LAM) + LAM*c1s*Gw*Psi0
    return t1 + T2 + T3, t1, T2, T3
core = lambda K, mu=0.0: block(K, 'core', 1.1936, 46.213, mu)[0]
ext = lambda K: block(K, 'ext', 4.1300, 16.497)[0]
def thresh(c1, target, mu):
    g = lambda K: core(K, mu)*c1*ext(K) - target
    lo, hi = 120.0, 1e10
    for _ in range(90):
        mid = np.sqrt(lo*hi); lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    return hi
for c1 in C1S:
    print(f"c1={c1:.4f}: x.y at K=120/7680/1e6/1e7 (W2): " + " ".join(f"{core(K)*c1*ext(K):.4g}" for K in (120, 7680, 1e6, 1e7)))
    print(f"   x.y<=2.5: K>= {thresh(c1,2.5,0.0):.3e} (W2) {thresh(c1,2.5,1.0):.3e} (W0);  x.y<=2.0: {thresh(c1,2.0,0.0):.3e} (W2) {thresh(c1,2.0,1.0):.3e} (W0)")
    k0 = thresh(c1, 2.5, 1.0); kk = np.geomspace(k0, 1e10, 200); v = [core(K,1.0)*c1*ext(K) for K in kk]
    print(f"   W0 on [K*,1e10]: max {max(v):.4g}, monotone {all(np.diff(v) < 0)}", flush=True)
