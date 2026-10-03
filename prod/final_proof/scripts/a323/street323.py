"""323: two-channel log-mapped Chebyshev discretisation of the linear street rows on the FINITE interval s in [0,S], S = X - R0.
   Y(s) = u(s) + e^{-i th_k s} v(s).
 * u: slow channel, carries the trace (u(0)+v(0) = a_k).  Its BS term is the LOCAL asymptotic (singularity-subtracted) form
      S_u[f] - ell f = sum_q w_q Qx_q sum_{m=1..M} kap_{m,q} D^m (P_q f/x'),  kap_{m,q} = 1/2 [ c'^{-(m+1)} - (-1)^m c^{-(m+1)} ],
      c = q + i th, c' = q - i th   (exact: the m = 0 term IS ell; the series is the slow solution of the two kernel ODEs).
 * v: boundary-wave channel.  Exact split L_q = Lam_q - e^{-c s} Lam_q(0): the R0 source cut emits
      e^{-i th s} * 1/2 sum_q w_q Qx_q e^{-q s} Lam_q[u](0)   (algebraic ~1/s, oscillating at th: the cause of the 312/319 plateau).
      v's BS kernel is NON-oscillatory (e^{-q|s-s'|}); it is applied by GL16 product integration with exact exponential scan.
      v sources are cut at s = S (beyond X: pieces 1-2 data, here 0); u beyond X: slow continuation (exact to e^{-gam S}).
 * Grid: CGL in t, s = a((1+S/a)^{(1+t)/2} - 1)  (exponential map, clusters at s = 0 where v has its 1/q layers).
 numpy float => IND.  env/args: K N S A M."""
import sys, time, math, numpy as np
from common323 import *
TAILMAX = env('TAILMAX', 1e6)
def hder(k, x, q, rmax):
    """d^r/dx^r of h_q(x) = P_q(x)/x, r = 0..rmax  (odd k: 2 sqrt(pi nu) x^-1/2 e^{-nu q^2 x}; even k: 2 sqrt(pi) nu q e^{-nu q^2 x})"""
    b = nu*q*q; E = np.exp(-b*x); out = []
    if k % 2 == 0:
        A = 2*np.sqrt(np.pi)*nu*q
        for r in range(rmax+1): out.append(A*(-b)**r*E)
    else:
        A = 2*np.sqrt(np.pi*nu); p = -0.5
        for r in range(rmax+1):
            acc = 0*x; ff = 1.0
            for j in range(r+1):
                acc = acc+math.comb(r, j)*ff*x**(p-j)*(-b)**(r-j)
                ff *= (p-j)
            out.append(A*acc*E)
    return out
def build(k, n, S, a=2.0, M=8, hmax=4.0, nu_=None, bu=0.0, tail=1):
    nu_ = nu_ or n; th_ = th(k)
    # ---------------- u grid: (mildly mapped) Chebyshev on [0,S]; unknown f = u/W
    tu, Dtu = cgl(nu_); tu = tu[::-1]; Dtu = Dtu[::-1, ::-1]
    if bu > 0: su = S*np.expm1(bu*(1+tu)/2)/np.expm1(bu); dsu = (su+S/np.expm1(bu))*bu/2
    else: su = S*(1+tu)/2; dsu = S/2+0*tu
    su[0] = 0.0; Du = Dtu/dsu[:, None]; xu = R0+su; Wu = Wf(xu); Nu = nu_+1
    Qxu, _, _ = QP(k, xu, xi); Cu = Ck(k, xu)
    Dp = [np.eye(Nu)]
    for m in range(M): Dp.append(Du@Dp[-1])
    c = xi+1j*th_; cp = xi-1j*th_; cfun = [np.zeros(Nu, complex) for _ in range(M+1)]   # local operator  sum_p c_p f^(p)
    e0 = np.zeros((len(xi), M+1), complex)                                          # Lam_q(0) = sum_p e0[q,p] f^(p)(0)
    for iq, (q, wq) in enumerate(zip(xi, wxi)):
        if np.max(np.abs(wq*Qxu[iq]))*np.max(np.abs(hder(k, xu, q, 0)[0])) < 1e-22: continue
        hd = hder(k, xu, q, M); h0 = hder(k, np.array([R0]), q, M)
        for m in range(1, M+1):
            kap = 0.5*(cp[iq]**-(m+1)-(-1)**m*c[iq]**-(m+1))
            for p in range(m+1): cfun[p] += wq*kap*math.comb(m, p)*Qxu[iq]*hd[m-p]
        for m in range(M+1):
            for p in range(m+1): e0[iq, p] += (-1)**m*math.comb(m, p)*h0[m-p][0]/c[iq]**(m+1)
    Ou = sum(np.diag(cfun[p])@Dp[p] for p in range(M+1))@np.diag(1/Wu)               # acts on u
    Au = Du+np.diag(gam(k)-1/(4*xu)+0j)+(Wu*Cu)[:, None]*Ou
    L0 = (e0@np.array([Dp[p][0] for p in range(M+1)]))/Wu[None, :]                   # (nq, Nu): Lam_q(0) as functional of u
    # ---------------- v grid: exponential map, clusters at s = 0
    t, Dt = cgl(n); t = t[::-1]; Dt = Dt[::-1, ::-1]
    Lg = np.log1p(S/a); s = a*np.expm1(Lg*(1+t)/2); s[0] = 0.0; s[-1] = S
    dsdt = (s+a)*Lg/2; D = Dt/dsdt[:, None]; x = R0+s; W = Wf(x); N1 = n+1
    Qx, Px, _ = QP(k, x, xi); C = Ck(k, x); el = ell(k, x)
    keep = np.max(np.abs(wxi[:, None]*Qx), 1)*np.max(np.abs(Px), 1) > 1e-22
    Wv = (W*C)[:, None]*(((0.5*wxi)[keep, None]*Qx[keep]*np.exp(-np.outer(xi[keep], s))).T@L0[keep])   # wave emission (already an LHS term of the Y row)
    sub = [0.0]
    for i in range(n):
        lo, hi = s[i], s[i+1]; h = hmax*max(1.0, 0.25*np.sqrt(nu*(R0+lo))); m_ = max(1, int(np.ceil((hi-lo)/h)))
        sub += list(lo+(hi-lo)*np.arange(1, m_+1)/m_)
    e = np.array(sub); e[-1] = S; nodeidx = np.searchsorted(e, s); nodeidx[-1] = len(e)-1
    hp = np.diff(e); sn = e[:-1, None]+(GLx[None, :]+1)/2*hp[:, None]; wn = GLw[None, :]/2*hp[:, None]
    tn = 2*np.log1p(sn.ravel()/a)/Lg-1; E = bary(t, tn)
    xs = R0+sn.ravel(); _, Pn, _ = QP(k, xs, xi); Ws = Wf(xs); Sv = np.zeros((N1, N1), complex)
    for iq in np.nonzero(keep)[0]:
        q = xi[iq]; g3 = ((Pn[iq]/Ws*wn.ravel())[:, None]*E).reshape(sn.shape[0], sn.shape[1], N1)
        IL = np.einsum('pm,pmj->pj', np.exp(q*(sn-e[1:, None])), g3); IR = np.einsum('pm,pmj->pj', np.exp(-q*(sn-e[:-1, None])), g3)
        L = np.zeros((len(e), N1)); R = np.zeros((len(e), N1)); dq = np.exp(-q*hp)
        for p in range(len(hp)): L[p+1] = dq[p]*L[p]+IL[p]
        for p in range(len(hp)-1, -1, -1): R[p] = dq[p]*R[p+1]+IR[p]
        Sv += (0.5*wxi[iq]*Qx[iq])[:, None]*(R[nodeidx]-L[nodeidx])
    if tail:   # v-source tail beyond X (interface to pieces 1-2): leading-order shape v ~ W C * sum_q w Qx e^{-qs} h_q(R0)/c_q, scaled by v(S)
        h0 = np.array([hder(k, np.array([R0]), q, 0)[0][0] for q in xi])
        ts = S+np.concatenate([[0], np.logspace(-2, np.log10(TAILMAX), 4000)]); xt = R0+ts
        Qt, _, _ = QP(k, xt, xi); phi = Wf(xt)*Ck(k, xt)*((wxi*h0/c)[:, None]*Qt*np.exp(-np.outer(xi, ts))).sum(0); phi = phi/phi[0]
        for iq in np.nonzero(keep)[0]:
            q = xi[iq]; integ = np.exp(-q*(ts-S))*hder(k, xt, q, 0)[0]/Wf(xt)*phi
            tau = np.trapezoid(integ, ts) if hasattr(np, 'trapezoid') else np.trapz(integ, ts)
            Sv[:, -1] += 0.5*wxi[iq]*Qx[iq]*np.exp(-q*(S-s))*tau
    Av = D+np.diag(-1j*th_+gam(k)-1/(4*x))+(W*C)[:, None]*(Sv-np.diag(el/W))
    A = np.zeros((Nu+N1, Nu+N1), complex); A[:Nu, :Nu] = Au; A[Nu:, Nu:] = Av; A[Nu:, :Nu] = Wv
    b = np.zeros(Nu+N1, complex); A[0] = 0; A[0, 0] = 1; A[0, Nu] = 1; b[0] = AMP[abs(k)]
    return dict(t=t, s=s, D=D, tu=tu, su=su, Du=Du, bu=bu, A=A, b=b, a=a, Lg=Lg, S=S, N1=N1, Nu=Nu, k=k)
def solve(G):
    z = np.linalg.solve(G['A'], G['b']); Nu = G['Nu']; u, v = z[:Nu], z[Nu:]; t = G['t']; a, Lg = G['a'], G['Lg']; th_ = th(G['k'])
    S, bu = G['S'], G['bu']; du, dv = G['Du']@u, G['D']@v; T = lambda sp: bary(t, 2*np.log1p(np.asarray(sp)/a)/Lg-1)
    Tu = (lambda sp: bary(G['tu'], 2*np.log1p(np.asarray(sp)*np.expm1(bu)/S)/bu-1)) if bu > 0 else (lambda sp: bary(G['tu'], 2*np.asarray(sp)/S-1))
    Yfun = lambda sp: Tu(sp)@u+np.exp(-1j*th_*np.asarray(sp))*(T(sp)@v)
    dYfun = lambda sp: Tu(sp)@du+np.exp(-1j*th_*np.asarray(sp))*(T(sp)@(dv-1j*th_*v))
    return dict(u=u, v=v, Yfun=Yfun, dYfun=dYfun, ufun=lambda sp: Tu(sp)@u, vfun=lambda sp: T(sp)@v)
if __name__ == '__main__':
    k = env('K', 1); S = env('S', 4700.0); a = env('A', 2.0); M = env('M', 8)
    for n in [int(v) for v in env('NS', '16,24,32,48,64,96,128').split(',')]:
        t0 = time.time(); G = build(k, n, S, a, M); so = solve(G)
        print(n, f"{time.time()-t0:.1f}s |u|max {np.abs(so['u']).max():.3e} |v|max {np.abs(so['v']).max():.3e}", flush=True)
