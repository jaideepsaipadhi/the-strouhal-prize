"""322 interior prototype (IND, float): k = 1 LINEAR (QOFF) envelope equation of 312 on the FINITE interval s in [0, S],
affine Chebyshev (CGL, n+1 nodes incl. both ends), BS block evaluated SPECTRALLY through the exact separable form of the kernel:
   (S y)(x) = sum_xi w Q(x,xi) x * 1/2 [R_xi(x) - L_xi(x)],   F = P(x',xi) y(x')/x'
   L' = -(xi + i th) L + F, L(0) = L0_xi (inner data; 0 here = 312's source cut at R0)
   R' = +(xi - i th) R - F, R(S) = n_xi  (exterior DtN data; 0 here = truncated operator)
Rows: y' + gam y + C (S y - ell y) = 0, y(0) = a1.  Residual of the n-solution on the 2n grid, diagonal-propagated (Y_K analogue).
Purpose: show the 312/319 plateau is RESOLUTION of the induced e^{-i th s} component, and that on [0,S] it converges spectrally.
env: S (1200) NS ("64,128,...") as well as street312 env (TRACE_JSON, ...)."""
import os, numpy as np, math, json
from base322 import M
k = 1; g = M.gam(k); t = M.th(k); nu = M.nu; R0 = M.R0; a1 = M.aj(1)
S = float(os.environ.get('S', 1200)); DTN = os.environ.get('DTN', 'zero'); NO2N = int(os.environ.get('NO2N', 0)); PV = float(os.environ.get('PV', 1.0)); VOFF = float(os.environ.get('VOFF', 0.0))   # induced envelope (( X-VOFF)/(x-VOFF))^PV
NS = [int(v) for v in os.environ.get('NS', '64,128,192,256,384').split(',')]
def cheb(n, S):
    j = np.arange(n+1); tt = np.cos(np.pi*j/n)[::-1]; c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j
    c = c[::-1]*((-1)**n)   # weights for ascending order (sign pattern consistent)
    T = tt[:, None]-tt[None, :]; D = (c[:, None]/c[None, :])/(T+np.eye(n+1)); D -= np.diag(D.sum(1))
    s = S*(1+tt)/2; return s, D*2/S, tt, c
def bary(tn, tp):
    n = len(tn)-1; w = (-1.0)**np.arange(n+1); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1; Mx = w[None, :]/d; Mx /= Mx.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); Mx[r] = 0; Mx[r, c_] = 1; return Mx
def ops(n):
    s, D, tt, c = cheb(n, S); x = R0+s; I = np.eye(n+1)
    Mm = np.array([[1, 1], [-g, -1j*t-PV/(R0+S-VOFF)]], complex); Mi = np.linalg.inv(Mm); e_ = np.zeros(n+1); e_[-1] = 1
    cu = Mi[0, 0]*e_+Mi[0, 1]*D[-1]; cV = Mi[1, 0]*e_+Mi[1, 1]*D[-1]
    X_ = R0+S; it_ = -1j*t
    M3 = np.array([[1, 1, 1], [-g, it_-1/X_, it_-2/X_], [g*g, it_**2+2*it_*(-1/X_)+2/X_**2, it_**2+2*it_*(-2/X_)+6/X_**2]], complex)
    M3i = np.linalg.inv(M3); D2r = (D@D)[-1]; c3 = [M3i[i, 0]*e_+M3i[i, 1]*D[-1]+M3i[i, 2]*D2r for i in range(3)]; Sop = np.zeros((n+1, n+1), complex); ell = np.zeros(n+1, complex)
    for q, wq in zip(M.xi, M.wxi):
        b2 = nu*x; Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*q*q/2)*(.5+b2*q*q/2); P = 2*np.sqrt(np.pi*b2)*np.exp(-b2*q*q)
        AL = D+(q+1j*t)*I; AL[0] = 0; AL[0, 0] = 1                    # L(0) = 0
        AR = D-(q-1j*t)*I; AR[-1] = 0; AR[-1, -1] = 1                 # R(S) = 0
        BL = np.diag(P/x).astype(complex); BL[0] = 0; BR = -np.diag(P/x).astype(complex); BR[-1] = 0
        Lm = np.linalg.solve(AL, BL); Rm = np.linalg.solve(AR, BR)
        Sop += wq*(Q*x)[:, None]*.5*(Rm-Lm); ell += wq*Q*P*(1j*t/(t*t+q*q))
        if DTN == 'match2':  # + second induced term e^{-i t d}(X/x)^2, matched to (y, y', y'')(S)
            X = R0+S; d = np.concatenate([np.linspace(0, 200, 4001), 200*np.exp(np.linspace(0, math.log(1e5), 6001))[1:]]); xe = X+d
            Pe = 2*np.sqrt(np.pi*nu*xe)*np.exp(-nu*xe*q*q)
            I1 = np.trapezoid(np.exp(-(q-1j*t+g)*d)*Pe/xe, d); I2 = np.trapezoid(np.exp(-q*d)*(X/xe)*Pe/xe, d); I3 = np.trapezoid(np.exp(-q*d)*(X/xe)**2*Pe/xe, d)
            hom = np.exp(-(q-1j*t)*(S-s))
            Sop += wq*(Q*x)[:, None]*.5*np.outer(hom, I1*c3[0]+I2*c3[1]+I3*c3[2])
        if DTN == 'match':   # exterior ansatz y = a_u e^{-g(s-S)} + a_V e^{-i t (s-S)} (X/x)^PV, (a_u, a_V) matched to (y(S), y'(S))
            X = R0+S; d = np.concatenate([np.linspace(0, 200, 4001), 200*np.exp(np.linspace(0, math.log(1e5), 6001))[1:]]); xe = X+d
            Pe = 2*np.sqrt(np.pi*nu*xe)*np.exp(-nu*xe*q*q)
            Iu = np.trapezoid(np.exp(-(q-1j*t+g)*d)*Pe/xe, d); IV = np.trapezoid(np.exp(-q*d)*((X-VOFF)/(xe-VOFF))**PV*Pe/xe, d)
            hom = np.exp(-(q-1j*t)*(S-s))                                 # R-ODE homogeneous solution with R(S) = n_xi
            Sop += wq*(Q*x)[:, None]*.5*np.outer(hom, Iu*cu+IV*cV)
    C = M.Mk(k, x)/np.abs(ell)
    A = D+g*I+C[:, None]*(Sop-np.diag(ell)); A[0] = 0; A[0, 0] = 1
    fx = np.zeros(n+1, complex)
    if DTN == 'fixed':   # Schwarz step: exterior moments n_xi = R_xi(S) of the MARCHED exterior (file NXIFILE), as data
        nx = np.load(os.environ['NXIFILE'])
        for iq, (q, wq) in enumerate(zip(M.xi, M.wxi)):
            b2 = nu*x; Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*q*q/2)*(.5+b2*q*q/2)
            fx += wq*Q*x*.5*np.exp(-(q-1j*t)*(S-s))*nx[iq]
        fx = -C*fx; fx[0] = 0
    return dict(fx=fx, s=s, x=x, D=D, tt=tt, A=A, Sop=Sop, ell=ell, C=C)
res = []
for n in NS:
    O = ops(n); rhs = O['fx'].copy(); rhs[0] = a1; y = np.linalg.solve(O['A'], rhs)
    if NO2N:
        np.savez(f"sol322_S{int(S)}_n{n}_{DTN}.npz", s=O['s'], tt=O['tt'], y=y); print(f"S={S:.0f} n={n} DTN={DTN} solved |y(S)|={abs(y[-1]):.3e}", flush=True); continue
    O2 = ops(2*n); y2 = bary(O['tt'], O2['tt'])@y
    F2 = O2['A']@y2-O2['fx']; F2[0] -= a1
    Dg = O2['D']+g*np.eye(2*n+1); Dg[0] = 0; Dg[0, 0] = 1; F2[0] = 0
    e = np.linalg.solve(Dg, F2); W2 = (O2['x']/R0)**.25; Yk = np.abs(W2*e); im = int(np.argmax(Yk))
    hmax = float(np.max(np.diff(O['s'])))
    res.append(dict(n=n, S=S, Y_K=float(Yk.max()), at_s=float(O2['s'][im]), F2=float(np.max(np.abs(F2))), hmax=hmax, ysup=float(np.max(np.abs(y))),
                    y_at=[float(abs(np.interp(v, O['s'], y.real)+1j*np.interp(v, O['s'], y.imag))) for v in [0, 100, 300, 600, 1000, S]]))
    print(f"S={S:.0f} n={n:4d} h_max={hmax:6.2f} (carrier wavelength {2*math.pi/abs(t):.2f})  Y_K={Yk.max():.3e} at s={O2['s'][im]:.1f}  |F2|={np.max(np.abs(F2)):.2e}  |y(S)|={abs(y[-1]):.3e}", flush=True)
json.dump(res, open(f"interior322_S{int(S)}_{DTN}.json", 'w'), indent=1) if res else None
