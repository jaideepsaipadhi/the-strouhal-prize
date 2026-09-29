#!/usr/bin/env python3
"""93 (QF v2), part 2 -- route P: model estimate of ||(I-Q)F(xbar_G)|| per harmonic vs the discretisation (p_e, M, K).
FLOAT, INDICATIVE (a MODEL orbit, not the orbit).  Run: OMP_NUM_THREADS=2 python3 scripts/qf2_model.py [case] > scripts/qf2_model_<case>.log
cases: base (rho 0.30, sigma0 0.5, Oseen streamwise decay ON)   pess (rho 0.38, sigma0 0.35, decay ON)
       frozen (rho 0.30, sigma0 0.5, NO streamwise decay: frozen Gaussian cores; worst case of 35)

Model vorticity harmonic k >= 1 (Cartesian x = r cos th, y = r sin th; Omega = pi*St = 0.438, c = 0.85, kappa = Omega/c):
  street: A1 rho^(k-1) on(x) D_k(x) (sigma0/sigma) [G(y - b/2) + (-1)^(k+1) G(y + b/2)] exp(-i k kappa x)
          on = erf ramp at x0 = 3 (w 1.5); xi+ = the 35 erf-ramp g(x) (analytic x_+); sigma^2 = sigma0^2 + 2 nu xi+/c;
          D_k = exp(-nu k^2 kappa^2 xi+/c) (Oseen streamwise decay = Gaussian-core harmonic factor); b = 2 + 0.02 xi+.
          A1 = 0.39 (05 / ledger v9 near-wake max|om_1|), rho from ledger v9 (0.24-0.38).
  wall:   0.33 (1/28)^(k-1) exp(-(r-1)/delta_k) [bumps at th = +-1.0, width 0.4],  delta_k = sqrt(2 nu/(k Omega))
          (FreeFEM wall |om_k| 0.33, 1.2e-2, 5.9e-4, 2e-5 -> ratio ~1/28; ledger v11).
Per element of 80 §3.4 (28 elements, M = 603): 2-D Chebyshev (Lobatto, p_e + 160) x Fourier (N_th = 2048) coefficients; the
L2(element) tail beyond (p, M) is ~ sqrt(pi r_mid h Sum_tail |c|^2) (IND normalisation).
Residual model: ||(I-Q)F_k|| ~ sqrt(Sum_e (C_r T_r(p_e))^2 + (C_th T_th(M))^2), C = k Omega + |U| xi + nu xi^2, xi_r = p_e/h_e, xi_th = M/a_e,
|U| = 1 (quasi-optimal Galerkin: the residual of the truncated true solution; operator factor at the cut wavenumber).
Time cut: ||(I-Q)F|| from harmonics K < k <= 2K ~ sqrt(Sum (2 k Omega ||om_k||)^2) (the omitted harmonic balances i k Omega om_k).
"""
import sys, os, numpy as np
from scipy.special import erf
from scipy.fft import dct, fft

case = sys.argv[1] if len(sys.argv) > 1 else 'base'
PAR = dict(base=(0.30, 0.5, True), pess=(0.38, 0.35, True), frozen=(0.30, 0.5, False))[case]
rho, sig0, decay = PAR
nu, Om, c = 2/65, 0.438, 0.85; kap = Om/c; x0, wd = 3.0, 1.5; A1 = 0.39
EL = [(1.0,1.1447,44),(1.1447,1.3104,44),(1.3104,1.5,44),(1.5,1.8251,64),(1.8251,2.2206,64),(2.2206,2.7019,64),(2.7019,3.2875,64),
      (3.2875,4.0,64),(4.0,4.8593,64),(4.8593,5.9031,64),(5.9031,7.1712,64),(7.1712,8.7116,64),(8.7116,10.583,64),(10.583,12.856,64),
      (12.856,15.618,64),(15.618,18.973,64),(18.973,23.049,64),(23.049,28.0,64),(28.0,34.117,64),(34.117,41.571,64),(41.571,49.571,57),
      (49.571,57.571,48),(57.571,65.571,42),(65.571,73.571,37),(73.571,81.571,33),(81.571,89.571,30),(89.571,94.786,19),(94.786,100.0,18)]
M0 = 603; NTH = 2048; EXTRA = 120
KMAX = int(os.environ.get("QF2_KMAX", 24))

def pre(r, th):
    x = r*np.cos(th); y = r*np.sin(th)
    u = (x - x0)/wd
    xp = wd*(u*(1 + erf(u))/2 + np.exp(-u*u)/(2*np.sqrt(np.pi)))
    on = (1 + erf(u))/2
    s2 = sig0**2 + 2*nu*xp/c; b = 2.0 + 0.02*xp
    Gp = np.exp(-(y - b/2)**2/(2*s2)); Gm = np.exp(-(y + b/2)**2/(2*s2))
    base = A1*on*(sig0/np.sqrt(s2))
    B = sum(np.exp(-(th - t0)**2/(2*0.16)) for t0 in (1.0, -1.0, 1.0 + 2*np.pi, -1.0 + 2*np.pi, 1.0 - 2*np.pi, -1.0 - 2*np.pi))
    return dict(x=x, xp=xp, Gp=Gp, Gm=Gm, base=base, B=B, r=r)

def field(k, P):
    Dk = np.exp(-nu*(k*kap)**2*P['xp']/c) if decay else 1.0
    f = rho**(k-1)*P['base']*Dk*(P['Gp'] + (-1)**(k+1)*P['Gm'])*np.exp(-1j*k*kap*P['x'])
    dk = np.sqrt(2*nu/(k*Om))
    return f + 0.33*(1/28)**(k-1)*np.exp(-(P['r'] - 1)/dk)*P['B']

def cheb_coef(vals):          # vals on Lobatto points x_j = cos(pi j/N), axis 0
    N = vals.shape[0] - 1
    c = dct(vals, type=1, axis=0)/N
    c[0] /= 2; c[-1] /= 2
    return c

import pickle
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), f'qf2_model_{case}_K{KMAX}.pkl')
out = {}   # (e,k) -> (Tr curve over p, Tth curve over M, total norm)
print(f"qf2_model case={case}: rho={rho} sigma0={sig0} streamwise decay={'ON' if decay else 'OFF'}; N_th={NTH}, radial p_e+{EXTRA}")
for ei, (a, bb, p) in (enumerate(EL) if not os.path.exists(CACHE) else []):
    nth = NTH if a >= 12 else 1024   # near body: |m| <= 511 (tail at 511 >= tail at 603: conservative)
    th = 2*np.pi*np.arange(nth)/nth; mabs = np.abs(np.fft.fftfreq(nth, 1/nth)).astype(int)
    N = p + EXTRA; xj = np.cos(np.pi*np.arange(N+1)/N); r = (a + bb)/2 + (bb - a)/2*xj
    R, TH = np.meshgrid(r, th, indexing='ij')
    h = (bb - a)/2; wgt = np.pi*(a + bb)/2*h
    P = pre(R, TH)
    for k in range(1, KMAX+1):
        f = field(k, P)
        C = cheb_coef(fft(f, axis=1)/nth)
        E = np.abs(C)**2*wgt
        rowE = E.sum(1)                       # per radial degree n
        colE = np.bincount(mabs, weights=E.sum(0), minlength=nth//2+1)   # per |m|
        tot = E.sum()
        # tails by REVERSE cumsum (v2 fix: tot - cumsum cancels at ~1e-8*||om_k||, which faked a 1e-5 floor)
        Tr = np.sqrt(np.append(np.cumsum(rowE[::-1])[::-1][1:], 0.0))    # tail n > p  (index p)
        Tth = np.sqrt(np.append(np.cumsum(colE[::-1])[::-1][1:], 0.0))   # tail |m| > M (index M)
        out[(ei, k)] = (Tr, Tth, np.sqrt(tot))
if os.path.exists(CACHE): out = pickle.load(open(CACHE, 'rb'))
else: pickle.dump(out, open(CACHE, 'wb'))
FLOOR = 1e-15
def req(curve, tol):
    idx = np.nonzero(curve <= tol)[0]
    return int(idx[0]) if len(idx) else 10**9

def Cop(k, xi): return k*Om + xi + nu*xi**2

def resid_k(k, pscale=None, dp=0, M=M0):
    s = 0.0
    for ei, (a, bb, p) in enumerate(EL):
        Tr, Tth, _ = out[(ei, k)]; h = (bb - a)/2
        pe = min(p + dp, len(Tr) - 1)
        s += (Cop(k, pe/h)*Tr[pe])**2 + (Cop(k, M/a)*Tth[min(M, len(Tth)-1)])**2
    return np.sqrt(s)

norms = np.array([np.sqrt(sum(out[(ei, k)][2]**2 for ei in range(len(EL)))) for k in range(1, KMAX+1)])
print("\n(1) model harmonic L2 norms ||om_k|| (whole disc) and the time-cut residual R_time(K) ~ sqrt(sum_{K<k<=2K}(2 k Om ||om_k||)^2)")
for k in [q for q in (1, 2, 4, 8, 12, 16, 20, 24, 28, 32) if q <= KMAX]: print(f"   k={k:2d} ||om_k||={norms[k-1]:.3e}")
def Rtime(K):
    # beyond KMAX: geometric extrapolation with the last measured ratio
    q = norms[-1]/norms[-2]
    nk = lambda kk: norms[kk-1] if kk <= KMAX else norms[-1]*q**(kk-KMAX)
    return np.sqrt(sum((2*kk*Om*nk(kk))**2 for kk in range(K+1, 2*K+1)))
for K in (8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30):
    if True: print(f"   K={K:2d}: R_time={Rtime(K):.3e}")

print("\n(2) spatial residual per harmonic on the 80 §3.4 layout (p_e as tabulated, M = 603), and the binding element")
Ksp = []
for k in range(1, KMAX+1):
    rk = resid_k(k)
    worst = max(range(len(EL)), key=lambda ei: max(Cop(k, EL[ei][2]/((EL[ei][1]-EL[ei][0])/2))*out[(ei,k)][0][EL[ei][2]],
                                                  Cop(k, M0/EL[ei][0])*out[(ei,k)][1][min(M0, len(out[(ei,k)][1])-1)]))
    Tr, Tth, _ = out[(worst, k)]
    Ksp.append(rk)
    if k <= 12 or k % 4 == 0:
        print(f"   k={k:2d}: R_sp={rk:.3e}  worst element #{worst+1} [{EL[worst][0]}, {EL[worst][1]}] p={EL[worst][2]}: T_r={Tr[EL[worst][2]]:.2e}, T_th(603)={Tth[min(M0,len(Tth)-1)]:.2e}")
Ksp = np.array(Ksp)
print(f"   aggregate l2 over k<=32: {np.sqrt((Ksp**2).sum()):.3e}")

print("\n(3) resolution needed per element for a per-element/per-harmonic share: tol_e = B/sqrt(28*K_eff), K_eff = 12, for budgets B")
for B in (5e-11, 5.2e-12, 3.4e-12, 1.9e-12, 3.4e-14, 1.7e-14):
    tol = B/np.sqrt(28*12)
    need_p = []; need_M = 0
    for ei, (a, bb, p) in enumerate(EL):
        h = (bb - a)/2; pn = 0
        for k in range(1, KMAX+1):
            Tr, Tth, _ = out[(ei, k)]
            # smallest p with C_op(p) T_r(p) <= tol
            ok = np.nonzero(Cop(k, np.arange(len(Tr))/h)*Tr <= tol)[0]
            pn = max(pn, int(ok[0]) if len(ok) else 10**4)
            okm = np.nonzero(Cop(k, np.arange(len(Tth))/a)*Tth <= tol)[0]
            need_M = max(need_M, int(okm[0]) if len(okm) else 10**4)
        need_p.append(pn)
    short = [(ei+1, need_p[ei], EL[ei][2]) for ei in range(len(EL)) if need_p[ei] > EL[ei][2]]
    print(f"   B={B:.1e}: need M={need_M} (layout 603); Sum p_need={sum(need_p)} (layout {sum(e[2] for e in EL)}); elements short (#, need, have): {short}")
    print(f"      p_need per element: {need_p}")
    for K in range(5, 40):
        if Rtime(K) <= B/2: print(f"      time cut: K >= {K} for R_time <= B/2"); break
    else: print("      time cut: K > 32 (beyond model range)")

print("\n(4) uniform radial margin dp (all elements, M = 603): max_k R_sp(k)")
for dp in (0, 8, 16, 24, 32, 48, 64):
    print(f"   dp={dp:3d}: max_k R_sp={max(resid_k(k, dp=dp) for k in range(1, KMAX+1)):.3e}")
