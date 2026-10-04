"""323 common: street-model physics (verbatim from street312/319) at the 323 model inputs, the OLD (312/319) discretisation of the
linear k != 0 street rows, and an n-independent high-order reference evaluator of the CONTINUOUS operator (true residual).
Equation (unknown Y = W y, s = x - R0):  Y' + (gam_k - 1/(4x)) Y + W C_k ( S_k[Y/W] - ell_k Y/W ) = 0,  Y(0) = a_k,
S_k[f](s) = sum_q w_q Q_k(x,q) x * int_0^SMAX K_q(s,s') P_k(x',q)/x' f(s') ds',
K_q = +1/2 e^{(-q+i th)(s'-s)} (s'>s),  -1/2 e^{(q+i th)(s'-s)} (s'<s).   numpy float => IND; couplings MODEL."""
import os, math, numpy as np
env = lambda k, d: type(d)(os.environ.get(k, d))
nu = 2/65; Om = 0.45660; R0 = env('R0', 300.0)
g1 = env('G1', 3.962e-3); AMP = {1: env('A1', 0.2228), 2: env('A2', 1.445e-3), 3: env('A3', 3.05e-5)}
eps, M1 = 0.155, 1.625e-2
lamp = lambda k: (1-np.sqrt(1+4j*nu*abs(k)*Om))/(2*nu)
th = lambda k: 0.0 if k == 0 else (lamp(k).imag if k > 0 else -lamp(k).imag)
gam = lambda k: g1 if abs(k) == 1 else -lamp(k).real
Mk = lambda k, x: M1*abs(lamp(1))/abs(lamp(k))*(200.0/x)**0.5
NXI = env('NXI', 80)
xi = np.unique(np.concatenate([np.logspace(-4, -1.3, NXI//3), np.linspace(0.05, 3.0, NXI-NXI//3)])); wxi = np.gradient(xi)
Wf = lambda x: (x/R0)**.25
def QP(k, x, q):
    """Q(x,q)*x, P(x,q)/x, Pr(x,q) on arrays x (len m) and q (len nq) -> (nq, m)"""
    b2 = nu*x[None, :]; qq = q[:, None]
    Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*qq*qq/2)*(.5+b2*qq*qq/2); P = 2*np.sqrt(np.pi*b2)*np.exp(-b2*qq*qq)
    if k % 2 == 0: Q = Q*qq*np.sqrt(b2); P = P*qq*np.sqrt(b2)
    return Q*x[None, :], P/x[None, :], P
def ell(k, x):
    t = th(k); Qx, _, Pr = QP(k, x, xi); return (wxi[:, None]*Qx/x[None, :]*Pr*(1j*t/(t*t+xi[:, None]**2))).sum(0)
Ck = lambda k, x: Mk(k, x)/np.abs(ell(k, x))
# ---------------- n-independent reference: GL panels + exact exponential scan ----------------
GLx, GLw = np.polynomial.legendre.leggauss(16)
def panels(S, h=2.0, extra=()):
    e = np.unique(np.concatenate([np.arange(0, S+1e-9, h), [S], np.asarray(extra, float)]))
    hp = np.diff(e); sn = (e[:-1, None]+(GLx[None, :]+1)/2*hp[:, None]); wn = GLw[None, :]/2*hp[:, None]
    return e, sn, wn
def S_apply(k, e, sn, wn, f_fine, qmask_tol=1e-30):
    """S_k[f] at panel endpoints e, f given at GL nodes sn (P x m). Exact exponential propagation between endpoints."""
    t = th(k); x_e = R0+e; out = np.zeros(len(e), complex); xs = R0+sn.ravel()
    for q, wq in zip(xi, wxi):
        Qx, Px, _ = QP(k, x_e, np.array([q])); _, Pn, _ = QP(k, xs, np.array([q]))
        g = (Pn[0]*f_fine.ravel()).reshape(sn.shape)*wn
        if np.max(np.abs(Qx)) * np.max(np.abs(g)) < qmask_tol: continue
        c = q+1j*t; cp = q-1j*t; hp = np.diff(e)
        IL = (g*np.exp(c*(sn-e[1:, None]))).sum(1)          # int_panel e^{c(s'-e_{p+1})} g
        IR = (g*np.exp(-cp*(sn-e[:-1, None]))).sum(1)       # int_panel e^{-c'(s'-e_p)} g
        L = np.zeros(len(e), complex); R = np.zeros(len(e), complex); dL = np.exp(-c*hp); dR = np.exp(-cp*hp)
        for p in range(len(hp)): L[p+1] = dL[p]*L[p]+IL[p]
        for p in range(len(hp)-1, -1, -1): R[p] = dR[p]*R[p+1]+IR[p]
        out += wq*Qx[0]*0.5*(R-L)
    return out
def true_residual(k, Yfun, dYfun, S=20000.0, h=2.0, srows=None):
    """pointwise residual of the CONTINUOUS operator for a given Y (callable), at panel endpoints (or srows inserted)."""
    e, sn, wn = panels(S, h, extra=() if srows is None else srows)
    x = R0+e; f = Yfun(sn.ravel())/Wf(R0+sn.ravel())
    Sv = S_apply(k, e, sn, wn, f.reshape(sn.shape)); Y = Yfun(e); W = Wf(x)
    r = dYfun(e)+(gam(k)-1/(4*x))*Y+W*Ck(k, x)*(Sv-ell(k, x)*Y/W)
    return e, r
# ---------------- OLD (312/319) discretisation, linear k block ----------------
def cgl(n):
    j = np.arange(n+1); t = np.cos(np.pi*j/n); c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j
    T = t[:, None]-t[None, :]; D = (c[:, None]/c[None, :])/(T+np.eye(n+1)); D -= np.diag(D.sum(1)); return t, D
def bary(tn, tp):
    w = np.where(np.arange(len(tn)) % 2, -1.0, 1.0); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1.0; M = w[None, :]/d; M /= M.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); M[r] = 0.0; M[r, c_] = 1.0; return M
def phi1(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = 1+v/2+v**2/6+v**3/24; v = u[~m]; o[~m] = np.expm1(v)/v; return o
def psi(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = .5+v/3+v**2/8+v**3/30; v = u[~m]; o[~m] = (np.exp(v)*(v-1)+1)/v**2; return o
def nl_rows(k, xr, xf):   # verbatim street312/319
    t = th(k); nr, nf = len(xr), len(xf); Sm = np.zeros((nr, nf), complex); ellv = np.zeros(nr, complex)
    xa, xb = xf[:-1], xf[1:]; hh = np.diff(xf); right = xa[None, :] >= xr[:, None]-1e-9; left = xb[None, :] <= xr[:, None]+1e-9
    for q, wq in zip(xi, wxi):
        b2r, b2f = nu*xr, nu*xf
        Q = np.sqrt(2*np.pi*b2r)*np.exp(-b2r*q*q/2)*(.5+b2r*q*q/2); P = 2*np.sqrt(np.pi*b2f)*np.exp(-b2f*q*q)
        Pr = 2*np.sqrt(np.pi*b2r)*np.exp(-b2r*q*q)
        if k % 2 == 0: P = P*q*np.sqrt(b2f); Q = Q*q*np.sqrt(b2r); Pr = Pr*q*np.sqrt(b2r)
        al = -q+1j*t; u = al*hh; f1 = phi1(u); ps = psi(u); z = al*(xa[None, :]-xr[:, None])
        E = np.exp(np.minimum(z.real, 0)+1j*z.imag)
        Ib = np.where(right, .5*E*(hh*ps)[None, :], 0); Ia = np.where(right, .5*E*(hh*(f1-ps))[None, :], 0)
        al2 = q+1j*t; u2 = -al2*hh; f1b = phi1(u2); ps2 = psi(u2); z2 = al2*(xb[None, :]-xr[:, None])
        E2 = np.exp(np.minimum(z2.real, 0)+1j*z2.imag)
        Ja = np.where(left, -.5*E2*(hh*ps2)[None, :], 0); Jb = np.where(left, -.5*E2*(hh*(f1b-ps2))[None, :], 0)
        K = np.zeros((nr, nf), complex); K[:, :-1] += Ia+Ja; K[:, 1:] += Ib+Jb
        Sm += wq*(Q*xr)[:, None]*K*(P/xf)[None, :]; ellv += wq*Q*Pr*(1j*t/(t*t+q*q))
    return Sm, ellv
def old_solve(k, n, Lmap=300.0, SMAX=20000.0, H0=2.0, S1=600.0, GROW=1.03):
    t, Dt = cgl(n); idx = np.arange(n, 0, -1); tt = t[idx]; s = Lmap*(1+tt)/(1-tt); x = R0+s; W = Wf(x)
    Ds = ((1-tt)**2/(2*Lmap))[:, None]*Dt[np.ix_(idx, idx)]
    gm = np.arange(0.0, S1+1e-9, H0).tolist(); h = H0
    while gm[-1] < SMAX: h *= GROW; gm.append(gm[-1]+h)
    sf = np.unique(np.concatenate([gm, s[s <= gm[-1]]])); xf = R0+sf; Wff = Wf(xf)
    If = bary(t, (sf-Lmap)/(sf+Lmap))[:, idx]
    Sm, ellv = nl_rows(k, x, xf); C = Mk(k, x)/np.abs(ellv)
    NL = -W[:, None]*C[:, None]*((Sm/Wff[None, :])@If-np.diag(ellv/W))
    B = Ds+np.diag(gam(k)-1/(4*x)+0j)-NL; rhs = np.zeros(n, complex); B[0] = 0; B[0, 0] = 1; rhs[0] = AMP[abs(k)]
    Y = np.linalg.solve(B, rhs)
    tfull = t  # interpolant: Y on nodes t[idx] (t=1 node is Y=0 at infinity)
    Yn = np.zeros(n+1, complex); Yn[idx] = Y
    def Yfun(sp):
        tp = (sp-Lmap)/(sp+Lmap); return bary(tfull, tp)@Yn
    dYn = Dt@Yn
    def dYfun(sp):
        tp = (sp-Lmap)/(sp+Lmap); return bary(tfull, tp)@dYn*(1-tp)**2/(2*Lmap)
    return dict(s=s, Y=Y, Yfun=Yfun, dYfun=dYfun, B=B)
