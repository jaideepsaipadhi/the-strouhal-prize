"""343 (3): MEASURE fac = (1+Z_K)/(1-r) of Theorem 324 for the split problem, at the street329 pipeline solution (lab frame).
 Z_K : Sloan defect of the core approximate inverse.  Coarse resolved core (core329 construction, n_c) vs fine (n_f = 2 n_c):
       A = Pi A_c R + (I - Pi R)   (A_c = J_c^{-1} Ld_c; Pi/R = Chebyshev interpolation coarse<->fine per harmonic),
       Z_K = || I - A K_f ||_inf,  K_f = Ld_f^{-1} J_f   (W-sup units; the fine operator stands in for the continuum).
 z_Kr: || J_c^{-1} X_Kr ||_inf, X_Kr = cross-interface BS from the remainder r on [X, X+L] into the core rows (row-abs sums).
 z_rK: tail rows from core sources through the BS L-sweep, propagated by the exact tail diagonal inverse e^{-Re al (x-x'')}.
 q_r : tail self-coupling = linearised quadratic rows at the pipeline solution on [X, X+L], propagated the same way
       (k = 0 row: x y' + mu0 y, its exact inverse).  The tail BS self-part C(S-l) is inside A_r (piece 2) and NOT counted.
 r = Perron root of [[Z_K, z_Kr], [z_rK, q_r]] (tail harmonics |k| > K_c (q_T, c_in, n_T of 305) NOT included).
usage: NC=160 python3 fac343.py sol.npz        numpy float => IND."""
import os, sys, json, numpy as np
Z = np.load(sys.argv[1]); keys = [k for k in Z.files if k.startswith('ext_')]
KC = max(int(k.split('_')[1]) for k in keys); os.environ['KC'] = str(KC)
os.environ['MCH'] = str(max(abs(int(k.split('_')[2])) for k in keys if int(k.split('_')[1]) == 0))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'a329')); import street329 as P
S = float(Z['S']); ks = P.ks; R0 = P.R0; NCo = int(os.environ.get('NC', 160)); L = float(os.environ.get('LT', 2.0e4))
pos = {k: b for b, k in enumerate(ks)}
def lab_int(k, s):
    t, a = Z['t'], float(Z['a']); Lg = np.log1p(S/a); N1 = len(t); off = {b: i*N1 for i, b in enumerate(P.blocks)}
    T = P.bary(t, 2*np.log1p(s/a)/Lg-1); return sum(np.exp(-1j*P.om(k, m)*s)*(T@Z['w'][off[(k, m)]:off[(k, m)]+N1]) for m in P.chans[k])
def lab_ext(k, s):
    se = Z['sext']; return sum(np.exp(-1j*P.om(k, m)*s)*(np.interp(s, se, Z[f"ext_{k}_{m}"].real)+1j*np.interp(s, se, Z[f"ext_{k}_{m}"].imag)) for m in P.chans[k])
def cheb(n):
    j = np.arange(n+1); tt = np.cos(np.pi*j/n)[::-1]; c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j; c = c[::-1]*((-1)**n)
    TT = tt[:, None]-tt[None, :]; D = (c[:, None]/c[None, :])/(TT+np.eye(n+1)); D -= np.diag(D.sum(1)); return tt, D*2/S
def build(n):   # = core329 construction (verbatim logic)
    tt, D = cheb(n); s = S*(1+tt)/2; x = R0+s; W = P.Wf(x); I = np.eye(n+1); N1 = n+1
    y = {k: (lab_int(k, s) if k == 0 else lab_int(k, s)/W) for k in ks}
    def bsop(k):
        t = P.th(k); Qx, Px, _ = P.QP(k, x, P.xi); Sop = np.zeros((N1, N1), complex)
        for iq, (q, wq) in enumerate(zip(P.xi, P.wxi)):
            if np.max(np.abs(wq*Qx[iq]))*np.max(np.abs(Px[iq])) < 1e-24: continue
            AL = D+(q+1j*t)*I; AL[0] = 0; AL[0, 0] = 1; AR = D-(q-1j*t)*I; AR[-1] = 0; AR[-1, -1] = 1
            BL = np.diag(Px[iq]).astype(complex); BL[0] = 0; BR = -np.diag(Px[iq]).astype(complex); BR[-1] = 0
            Sop += wq*Qx[iq][:, None]*.5*(np.linalg.solve(AR, BR)-np.linalg.solve(AL, BL))
        return Sop
    Nt = len(ks)*N1; J = np.zeros((Nt, Nt), complex); Ld = np.zeros((Nt, Nt), complex)
    rowsc = {k: (np.sqrt(R0*x) if k == 0 else W) for k in ks}; Wk = {k: (np.ones(N1) if k == 0 else W) for k in ks}
    for k in ks:
        o = pos[k]*N1
        if k == 0: Bd = np.diag(x)@D+P.MU0*I; Bk = Bd.astype(complex)
        else:
            Bd = D+np.diag(P.gam(k)-1/(4*x)); Bk = Bd+(W*P.Ck(k, x))[:, None]*((bsop(k)-np.diag(P.ell(k, x)))@np.diag(1/W))
        J[o:o+N1, o:o+N1] = Bk; Ld[o:o+N1, o:o+N1] = Bd
    for k in ks:
        for jj in ks:
            l = k-jj
            if l not in pos or not P.beta(jj, l): continue
            v = 2*P.beta(jj, l)*np.exp(1j*(P.th(jj)+P.th(l)-P.th(k))*s)*y[jj]*rowsc[k]/Wk[l]
            o, p = pos[k]*N1, pos[l]*N1; J[o+np.arange(N1), p+np.arange(N1)] -= v
    for k in ks:
        o = pos[k]*N1; J[o] = 0; J[o, o] = 1; Ld[o] = 0; Ld[o, o] = 1
    return dict(tt=tt, s=s, x=x, W=W, J=J, Ld=Ld, N1=N1)
nrm = lambda Mx: float(np.max(np.abs(Mx).sum(1)))
c, f = build(NCo), build(2*NCo)
Pi1, R1 = P.bary(c['tt'], f['tt']), P.bary(f['tt'], c['tt']); Pi = np.kron(np.eye(len(ks)), Pi1); R = np.kron(np.eye(len(ks)), R1)
Ac = np.linalg.solve(c['J'], c['Ld']); Kf = np.linalg.solve(f['Ld'], f['J'])
Aop = Pi@Ac@R+np.eye(len(Pi))-Pi@R; ZK = nrm(np.eye(len(Pi))-Aop@Kf); ZK0 = nrm(np.eye(len(Pi))-Pi@Ac@R@Kf)
Ghat_c = nrm(Ac); Ghat_f = nrm(np.linalg.solve(f['J'], f['Ld']))
print(f"[343 fac] core n_c={NCo}/n_f={2*NCo}, K={KC}: Ghat_c={Ghat_c:.4g} Ghat_f={Ghat_f:.4g}  Z_K(Sloan A) = {ZK:.3e}   (plain Pi A_c R: {ZK0:.3e})")
# ---- tail mesh and cross couplings ----
xt = P.R0+S+np.concatenate([np.linspace(0, 200, 801), np.geomspace(200.25, L, 1200)]); wt = np.gradient(xt); Wt = P.Wf(xt)
xc, Wc = c['x'], c['W']; wc = np.zeros(c['N1']); th_ = np.pi*np.arange(c['N1'])/NCo   # Clenshaw-Curtis-ish weights via trapezoid in angle
wc = np.abs(np.gradient(xc))
Ac_full = np.linalg.inv(c['J']); zKr = 0.0; zrK = 0.0
for k in [k for k in ks if k > 0]:
    t = P.th(k); Qc, Pc, _ = P.QP(k, xc, P.xi); Qt, Pt, _ = P.QP(k, xt, P.xi)
    # core rows <- tail sources (R-sweep part from x' > X): (W C)(x) sum_q wq Q(x,q) 1/2 int e^{(-q+i t)(x'-x)} P(x',q) r(x')/W(x') dx'
    Xk = np.zeros((len(xc), len(xt)), complex); Yk = np.zeros((len(xt), len(xc)), complex); dX = xt[None, :]-xc[:, None]
    for iq, (q, wq) in enumerate(zip(P.xi, P.wxi)):
        if np.max(np.abs(wq*Qc[iq]))*np.max(np.abs(Pt[iq])) < 1e-24: continue
        Xk += wq*.5*np.outer(Qc[iq], Pt[iq])*np.exp((-q+1j*t)*dX); Yk += wq*.5*np.outer(Qt[iq], Pc[iq])*np.exp(-(q+1j*t)*dX.T)
    Xk = (Wc*P.Ck(k, xc))[:, None]*Xk*(wt/Wt)[None, :]
    Xk[0] = 0   # trace row
    print(f'   k={k}: raw ||X_Kr||_inf = {np.max(np.abs(Xk).sum(1)):.3e} (argmax s = {c["s"][np.argmax(np.abs(Xk).sum(1))]:.0f}),  C_k ell_k(X) = {abs(P.Ck(k, np.array([R0+S]))[0]*P.ell(k, np.array([R0+S]))[0]):.3e}')
    for kk in (k, -k):
        o = pos[kk]*c['N1']; zKr = max(zKr, float(np.max(np.abs(Ac_full[:, o:o+c['N1']]@Xk).sum(1))))
    # tail rows <- core sources (L-sweep from x' < X): -(W C)(x) sum_q wq Q 1/2 int e^{-(q+i t)(x-x')} P(x') y(x')/W(x') dx'
    Yk = (Wt*P.Ck(k, xt))[:, None]*Yk*(wc/Wc)[None, :]
    al = P.gam(k)-1/(4*xt); Pm = np.zeros_like(Yk); pmax = 0.0   # per core column: propagate (complex), abs AFTER the x'' integral
    for i in range(1, len(xt)):
        e = np.exp(-al[i]*(xt[i]-xt[i-1])); Pm[i] = Pm[i-1]*e+.5*(Yk[i]+Yk[i-1]*e)*(xt[i]-xt[i-1])
    prop = np.abs(Pm).sum(1); zrK = max(zrK, float(prop.max())); print(f"   k={k}: z_Kr row-max so far {zKr:.3e}, z_rK(k) = {prop.max():.3e}")
# q_r: linearised quadratic rows on the tail at the pipeline solution, propagated by the exact diagonal inverse
st = xt-R0; yt = {k: (lab_ext(k, st) if k == 0 else lab_ext(k, st)/Wt) for k in ks}; qr = 0.0
for k in [k for k in ks if k >= 0]:
    g = np.zeros(len(xt))
    for jj in ks:
        l = k-jj
        if l in pos and P.beta(jj, l): g += 2*abs(P.beta(jj, l))*np.abs(yt[jj])*(np.sqrt(R0*xt) if k == 0 else Wt)/(1.0 if l == 0 else Wt)
    prop = np.zeros_like(g)
    for i in range(1, len(xt)):
        h = xt[i]-xt[i-1]
        if k == 0: e = (xt[i-1]/xt[i])**P.MU0; prop[i] = prop[i-1]*e+.5*(g[i]/xt[i]+g[i-1]/xt[i-1]*e)*h
        else: e = np.exp(-(P.gam(k)-1/(4*xt[i]))*h); prop[i] = prop[i-1]*e+.5*(g[i]+g[i-1]*e)*h
    qr = max(qr, float(prop.max())); print(f"   k={k}: q_r(k) = {prop.max():.3e}")
Mm = np.array([[ZK, zKr], [zrK, qr]]); r = float(max(abs(np.linalg.eigvals(Mm)))); fac = (1+ZK)/(1-r) if r < 1 else float('inf')
print(f"[343 fac] Z_K = {ZK:.3e}, z_Kr = {zKr:.3e}, z_rK = {zrK:.3e}, q_r = {qr:.3e}  ->  r = {r:.3e},  fac = (1+Z_K)/(1-r) = {fac:.4f}  (324 assumed 1/0.9 = 1.1111)")
json.dump(dict(sol=sys.argv[1], KC=KC, nc=NCo, nf=2*NCo, Ghat_c=Ghat_c, Ghat_f=Ghat_f, Z_K=ZK, Z_K_plain=ZK0, z_Kr=zKr, z_rK=zrK, q_r=qr, r=r, fac=fac, L=L),
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"fac343_K{KC}_n{NCo}" + os.environ.get('TAGX', '') + ".json"), 'w'), indent=1)
