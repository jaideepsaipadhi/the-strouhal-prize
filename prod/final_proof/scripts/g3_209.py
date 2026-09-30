"""209 item 1 (G3): time-dependent high-k ring-decay bound on the tail block |k| >= K (bandwidth-J orbit coefficients).
Weighted Step 1 (s=1/2) -> T=||d_tau u||, Y=||grad u||_{1/2};  weighted Step 3 (s=3/4) -> X=||u1||_{-1,5/4};
Lemma P per harmonic with delta_k = delta0 sqrt(K/k);  T1+T2+T3 as in 203 with sup_(tau,x) constants.
Constants: certified (usup209 / gs_sup / tail209) except the pinning scale constants alpha, gamma, bhat (pin203b, IND).
usage: python3 g3_209.py [Omega=0.4355] [mu=1 (W0) or 0 (W2)] [core|ext]"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from pin203b import pin
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4355; MU = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
which = sys.argv[3] if len(sys.argv) > 3 else 'core'
nu = 2/65; J = 16
Uinf, gf, gsym, L1, L1p = 1.3895, 8.2634, 4.1304, 1.7767, 3.194          # usup209 (pol_k16), gs_sup (164)
if which == 'core':
    R, S, CX, LAM, gS, Gw = 100.0, (37., 50.), 1.1936, 46.213, 0.33650, 0.51649
else:
    R, S, CX, LAM, gS, Gw = 1000.0, (20., 24.), 4.1300, 16.497, 0.55212, 1.1731
a, b = S; L = np.log(b/a)
sup = dict(c1=1.5/(a*L), hess=max((6/L + 1.5)/(a*a*L), 1.5/(a*a*L)), lap=6/(a*L)**2, dlap=(12/L + 12)/(a**3*L**2))
def ell(d): return (2*d/np.pi)*np.sqrt(2*(1+d))
# pinning scale constants on delta <= delta0 (IND, pin203b, m <= 12; m >= 13 tail by tail209)
DG = np.geomspace(1e-6, 0.1, 21); rows = []
for d in DG:
    A_, B_, _ = pin(R, S, d, mmax=12); rows.append((d, A_, B_))
def scal(d0):
    sel = [x for x in rows if x[0] <= d0*(1+1e-9)]
    return (max(np.sqrt(x[0])*x[1] for x in sel), max(x[2]*ell(x[0])/x[0]**1.5 for x in sel), max(x[2]/np.sqrt(x[0]) for x in sel))
print(f"[{which}] Om={Om} mu={MU} pin scale (alpha, gamma, bhat) at delta0=0.1: {scal(0.1)}")
def bound(K):
    th = lambda s: s*(1 + J/K)**(s + 1)
    Omp = Om - gf/K
    if Omp <= 0: return None
    aa = Uinf/np.sqrt(K); c1 = th(0.5)*L1/K**1.5; c2 = (gsym + th(0.5)*L1p/K)/K
    # T <= (1 + aa Y)/Omp ; nu Y^2 <= T + c1 T Y + c2 T^2  (B = 1)
    f = lambda Y: nu*Y*Y - (lambda T: T + c1*T*Y + c2*T*T)((1 + aa*Y)/Omp)
    if f(1e6) <= 0: return None
    lo, hi = 0.0, 1.0
    while f(hi) < 0: hi *= 2
    for _ in range(200):
        mid = (lo+hi)/2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    Y = hi; T = (1 + aa*Y)/Omp
    U1 = Uinf + th(1.0)*L1/K; b1 = T + 1/Om
    P = 2*U1*K**-0.75*(b1 + 1/Om); Q = nu*K**-0.5*b1/Om; X = (P + np.sqrt(P*P + 4*Om*Q))/(2*Om)
    best = None
    for d0 in DG[DG <= 0.1]:
        al, ga, bh = scal(d0)
        t1 = CX*(Om*al*K**-0.25*d0**-0.5*X + Om*ga*d0**1.5*K**0.5*Y + bh*np.sqrt(d0)*MU)
        if best is None or t1 < best[0]: best = (t1, d0)
    T1, d0 = best
    Psi0 = T1/(Om*CX*K)                   # ||psi_1||_S (unweighted) <= ||d_tau psi_1||_S / K
    gu = Y/np.sqrt(K); uS = T/K
    T2 = nu*((2*sup['c1'] + np.sqrt(2)*CX)*gu + (2*sup['hess'] + sup['lap'])*uS + sup['dlap']*Psi0)
    T3 = Uinf*(2*sup['c1']*uS + sup['lap']*Psi0) + uS*(Uinf*sup['c1'] + (gS*sup['c1'] + Uinf*sup['hess'])*LAM) + LAM*sup['c1']*Gw*Psi0
    return dict(K=K, T=T, Y=Y, X=X, d0=d0, T1=T1, T2=T2, T3=T3, E=T1 + T2 + T3)
for K in [64, 120, 240, 960, 7680, 122880, 1e6, 1e7, 1e8]:
    r = bound(K)
    if r is None: print(f"  K={K}: Step 1 (weighted) does not close"); continue
    print(f"  K={K:>9g} T={r['T']:.3e} Y={r['Y']:.3e} X={r['X']:.3e} d0={r['d0']:.2e} T1={r['T1']:.3g} T2={r['T2']:.3g} T3={r['T3']:.3g} E<={r['E']:.3g}", flush=True)
