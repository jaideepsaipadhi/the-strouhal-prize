"""329: ONE street pipeline = 323 two-channel interior (generalised to a closed CHANNEL set, nonlinear) on [0,S] (x in [R0,X])
+ 322 marched exterior on [S, S+DMAX] + Lemma 322.1 interface (2 n_xi moments per harmonic, Schwarz) + 321 far-tail closure
with the two matching constants (A_k, B_k) per odd k carried as unknowns.  numpy float => every number IND; couplings MODEL (312).

Model (street312 verbatim, loaded through a322/base322.py, TRACE_JSON = ledger v69/v70 scalars):
  k != 0:  Yt_k' + (gam_k - 1/(4x)) Yt_k + W C_k (S_k - ell_k)[Yt_k/W] = W Q_k(y),   Yt_k(0) = a_k
  k  = 0:  x y0' + mu0 y0 = (R0 x)^{1/2} Q_0(y),  y0(0) = A0;   Q_k = sum_{j+l=k} beta_jl y_j y_l e^{i(th_j+th_l-th_k)s}
Channels: y_k = sum_{m in M_k} e^{-i om_{k,m} s} w_{k,m}(s),  M_k = {-MCH..MCH} u {k},  om_{k,k} = th_k (wave), om_{k,m} = m th_1.
  m = 0      : slow street (323 'u');  m = k: BS boundary wave (323 'v', non-oscillatory kernel, product integration);
  other m    : cross-channels (u_j v_l lands in m = l; v_j v_l in m = k; closed at first order when MCH >= KC).
  Local channels (m != k): BS in singularity-subtracted local series (MSER terms, c = q + i phi, phi = th_k - om) + EXACT emission
  of the R0-cut transient into the wave channel (323 Lam_q(0) functional). Products: label m+m', slow residual phase kept exactly.
Interface (Lemma 322.1): local channels are continued by the exterior march (local form => no moment needed); the wave channel
  couples through m_q = L_q(S) (interior -> exterior) and n_q = R_q(S) (exterior -> interior), iterated (Schwarz).
Exterior: every channel marched with exact exponential weights (H uniform to D1, geometric to DMAX), BS of the wave channel by
  exact L/R sweeps, local-channel BS series by Born, nonlinear Q by Picard.  Beyond X_f: 321 leading wave shape x B_k.
Measurements: TRUE residual of the composite lab-frame solution by an independent evaluator (GL16 panels, lab frame, no channels,
  no series, exact exponential scan), diag-propagated (Y_k); interface defect; block norms of A_N (I-T)^{-1} for 324.
env: TRACE_JSON KC MCH N S A MSER H D1 DMAX JB NSW KAP0 CN QOFF LAMS REF(1) REFH DREF DSRC DUMP OUT
"""
import os, sys, json, math, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.dirname(HERE)
os.environ.setdefault('TRACE_JSON', os.path.join(SCR, 'a322', 'trace322_R300_ledger.json')); os.environ.setdefault('KC', '3')
sys.path.insert(0, os.path.join(SCR, 'a322'))
from base322 import M
T0 = time.time(); env = lambda k, d: type(d)(os.environ.get(k, d))
KC = M.KC; MCH = env('MCH', KC); NN = env('N', 64); S = env('S', 1200.0); AMAP = env('A', 30.0); MSER = env('MSER', 4)
H = env('H', 0.25); D1 = env('D1', 1.2e4); DMAX = env('DMAX', 2e5); JB = env('JB', 8); NSW = env('NSW', 3)
KAP0 = env('KAP0', 0.01511); QOFF = env('QOFF', 0); LAMS = [float(v) for v in env('LAMS', '0.5,0.8,1.0').split(',')]
nu, R0, xi, wxi, MU0, A0 = M.nu, M.R0, M.xi, M.wxi, M.MU0, M.A0; th, gam, Mk = M.th, M.gam, M.Mk; nq = len(xi)
ks = list(range(-KC, KC+1))
ETA = env('ETA', 'global')   # 328 eta-closure at n_eta = 1: 'global' = exact Galerkin triples (even k <- odd x odd: x(-2)); '312' = street312/325 rescaled (+1)
def _herm_exact(Mh):   # 328 verbatim (exact Gauss-Hermite triples, arb-checked in a328/arbcheck328.py)
    NGH = 3*Mh+8; tq, wq = np.polynomial.hermite.hermgauss(NGH); e = tq*np.sqrt(2/3); w = wq*np.sqrt(2/3)
    Hh = np.zeros((Mh+1, NGH)); Hh[0] = np.pi**-.25*np.ones(NGH); Hh[1] = np.sqrt(2)*e*Hh[0]
    for m in range(2, Mh+1): Hh[m] = np.sqrt(2/m)*e*Hh[m-1]-np.sqrt((m-1)/m)*Hh[m-2]
    I3 = np.einsum('ae,be,ce,e->abc', Hh, Hh, Hh, w); T = np.zeros((Mh, Mh, Mh))
    for m in range(Mh): T[m] = -(np.sqrt(m/2)*I3[m-1, :Mh, :Mh] if m > 0 else 0)+np.sqrt((m+1)/2)*I3[m+1, :Mh, :Mh]
    return T
_T3 = _herm_exact(4); _cls = lambda k: 0 if abs(k) % 2 else 1
def _etaf(j, l):   # k = 0 rows/columns keep 312's rule (mean flow is not a Hermite profile), as in 328
    if ETA != 'global' or j == 0 or l == 0 or j+l == 0: return 1.0
    return float(_T3[_cls(j+l), _cls(j), _cls(l)]/_T3[0, 0, 1])
beta = lambda j, l: 0.0 if QOFF else M.beta(j, l, KAP0)*_etaf(j, l)
log = lambda *a: print(f"[{time.time()-T0:6.0f}s]", *a, flush=True)
# ---------------- model pieces ----------------
def QP(k, x, q):
    b2 = nu*x[None, :]; qq = q[:, None]
    Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*qq*qq/2)*(.5+b2*qq*qq/2); P = 2*np.sqrt(np.pi*b2)*np.exp(-b2*qq*qq)
    if k % 2 == 0: Q = Q*qq*np.sqrt(b2); P = P*qq*np.sqrt(b2)
    return Q*x[None, :], P/x[None, :], P
def ellphi(k, x, ph):   # local BS value of carrier phase ph in harmonic k's kernel (ph = th_k gives street312's ell_k)
    Qx, _, Pr = QP(k, x, xi); return (wxi[:, None]*Qx/x[None, :]*Pr*(1j*ph/(ph*ph+xi[:, None]**2))).sum(0)
ell = lambda k, x: ellphi(k, x, th(k))
Ck = lambda k, x: Mk(k, x)/np.abs(ell(k, x))
Wf = lambda x: (x/R0)**.25
def hder(k, x, q, rmax):   # d^r/dx^r of P_q(x)/x (323 verbatim)
    b = nu*q*q; E = np.exp(-b*x); out = []
    if k % 2 == 0:
        A = 2*np.sqrt(np.pi)*nu*q
        for r in range(rmax+1): out.append(A*(-b)**r*E)
    else:
        A = 2*np.sqrt(np.pi*nu); p = -0.5
        for r in range(rmax+1):
            acc = 0*x; ff = 1.0
            for j in range(r+1): acc = acc+math.comb(r, j)*ff*x**(p-j)*(-b)**(r-j); ff *= (p-j)
            out.append(A*acc*E)
    return out
chans = {k: sorted(set(range(-MCH, MCH+1)) | ({k} if k else set())) for k in ks}
om = lambda k, m: th(k) if (m == k and k != 0) else m*th(1)
blocks = [(k, m) for k in ks for m in chans[k]]
def cfun(k, ph, x, Mser):   # local operator  sum_p cf[p](x) d^p f, (S - 0)[e^{-i om s} f] in channel frame, m' = 0..Mser
    c, cp = xi+1j*ph, xi-1j*ph; Qx, _, _ = QP(k, x, xi); cf = [np.zeros(len(x), complex) for _ in range(Mser+1)]
    for iq, q in enumerate(xi):
        if np.max(np.abs(wxi[iq]*Qx[iq]))*np.max(np.abs(hder(k, x[:1], q, 0)[0])) < 1e-24: continue
        hd = hder(k, x, q, Mser)
        for mm in range(0, Mser+1):
            kap = 0.5*(cp[iq]**-(mm+1)-(-1)**mm*c[iq]**-(mm+1))
            for p in range(mm+1): cf[p] += wxi[iq]*kap*math.comb(mm, p)*Qx[iq]*hd[mm-p]
    return cf
def lam0(k, ph, Mser):      # Lam_q(0) = sum_p e0[q,p] f^(p)(0)  (slow particular of the left sweep at the R0 cut)
    c = xi+1j*ph; e0 = np.zeros((nq, Mser+1), complex)
    for iq, q in enumerate(xi):
        h0 = hder(k, np.array([R0]), q, Mser)
        for mm in range(Mser+1):
            for p in range(mm+1): e0[iq, p] += (-1)**mm*math.comb(mm, p)*h0[mm-p][0]/c[iq]**(mm+1)
    return e0
# ---------------- interior grid & operators ----------------
def cgl(n):
    j = np.arange(n+1); t = np.cos(np.pi*j/n); c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j
    T = t[:, None]-t[None, :]; D = (c[:, None]/c[None, :])/(T+np.eye(n+1)); D -= np.diag(D.sum(1)); return t[::-1].copy(), D[::-1, ::-1].copy()
def bary(tn, tp):
    w = np.where(np.arange(len(tn)) % 2, -1.0, 1.0); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1.0; Mx = w[None, :]/d; Mx /= Mx.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); Mx[r] = 0.0; Mx[r, c_] = 1.0; return Mx
GLx, GLw = np.polynomial.legendre.leggauss(16)
def ends_funct(k, ph, xe, Mser, side):
    """endpoint functionals of the slow particular solutions (series, order Mser):
       side 'L' (s=0): Lam_q(0) = sum_p e[q,p] f^(p)(0), c = q+i ph;  side 'R' (s=S): P_q(S) = sum_p e[q,p] f^(p)(S), c' = q-i ph."""
    c = xi+1j*ph if side == 'L' else xi-1j*ph; sg = -1.0 if side == 'L' else 1.0; e = np.zeros((nq, Mser+1), complex)
    for iq, q in enumerate(xi):
        h0 = hder(k, np.array([xe]), q, Mser)
        for mm in range(Mser+1):
            for p in range(mm+1): e[iq, p] += sg**mm*math.comb(mm, p)*h0[mm-p][0]/c[iq]**(mm+1)
    return e
def pint(k, ph, t, s, a, Lg, hmax=4.0):
    """EXACT product integration of the harmonic-k BS kernel for a channel with phase ph = th_k - om (channel frame), on the
    Chebyshev interpolant (exp map): returns BS (N1 x N1) = sum_q w Qx 1/2 (R^{[s,S]} - L^{[0,s]}) [on f = w/W] and Lend (nq x N1)."""
    S = s[-1]; N1 = len(s); sub = [0.0]
    for i in range(len(s)-1):
        lo, hi = s[i], s[i+1]; h = min(hmax*max(1.0, 0.25*np.sqrt(nu*(R0+lo))), 3.0/max(abs(ph), 1e-9))
        m_ = max(1, int(np.ceil((hi-lo)/h))); sub += list(lo+(hi-lo)*np.arange(1, m_+1)/m_)
    e = np.array(sub); e[-1] = S; nodeidx = np.searchsorted(e, s); nodeidx[-1] = len(e)-1
    hp = np.diff(e); sn = e[:-1, None]+(GLx[None, :]+1)/2*hp[:, None]; wn = GLw[None, :]/2*hp[:, None]
    E = bary(t, 2*np.log1p(sn.ravel()/a)/Lg-1); xs = R0+sn.ravel(); Ws = Wf(xs); x = R0+s
    Qx, Px, _ = QP(k, x, xi); keep = np.max(np.abs(wxi[:, None]*Qx), 1)*np.max(np.abs(Px), 1) > 1e-24
    _, Pn, _ = QP(k, xs, xi); BS = np.zeros((N1, N1), complex); Lend = np.zeros((nq, N1), complex)
    for iq in np.nonzero(keep)[0]:
        c, cp = xi[iq]+1j*ph, xi[iq]-1j*ph; g3 = ((Pn[iq]/Ws*wn.ravel())[:, None]*E).reshape(sn.shape[0], sn.shape[1], N1)
        IL = np.einsum('pm,pmj->pj', np.exp(c*(sn-e[1:, None])), g3); IR = np.einsum('pm,pmj->pj', np.exp(-cp*(sn-e[:-1, None])), g3)
        L = np.zeros((len(e), N1), complex); R = np.zeros((len(e), N1), complex); dL = np.exp(-c*hp); dR = np.exp(-cp*hp)
        for p in range(len(hp)): L[p+1] = dL[p]*L[p]+IL[p]
        for p in range(len(hp)-1, -1, -1): R[p] = dR[p]*R[p+1]+IR[p]
        BS += (0.5*wxi[iq]*Qx[iq])[:, None]*(R[nodeidx]-L[nodeidx]); Lend[iq] = L[-1]
    return BS, Lend
def interior(n, S, a=AMAP):
    t, Dt = cgl(n); Lg = np.log1p(S/a); s = a*np.expm1(Lg*(1+t)/2); s[0] = 0.0; s[-1] = S
    D = Dt/((s+a)*Lg/2)[:, None]; x = R0+s; W = Wf(x); N1 = n+1; X = R0+S
    Dp = [np.eye(N1)]
    for _ in range(MSER): Dp.append(D@Dp[-1])
    D0 = np.array([Dp[p][0] for p in range(MSER+1)]); DS = np.array([Dp[p][-1] for p in range(MSER+1)])
    G = dict(n=n, S=S, a=a, Lg=Lg, t=t, s=s, x=x, W=W, D=D, N1=N1, ops={}, emis={}, Lend={}, Ifc={}, PR={}, LamL={}, LendC={})
    for k in ks:
        if k: C = Ck(k, x); el = ell(k, x); Qx, _, _ = QP(k, x, xi)
        for m in chans[k]:
            w0 = om(k, m)
            if k == 0: G['ops'][(k, m)] = np.diag(x)@D+np.diag(MU0-1j*w0*x); continue
            ph = th(k)-w0; BS, Lend = pint(k, ph, t, s, a, Lg)
            if m != k:   # slow/cross channel: keep only the slow particular parts of L and R; transients -> wave channel (k,k)
                eL = ends_funct(k, ph, R0, MSER, 'L'); eR = ends_funct(k, ph, X, MSER, 'R')
                LamL = (eL@D0)/W[None, :]; PR = (eR@DS)/W[None, :]          # (nq, N1) functionals of w_{k,m}
                cL, cR = xi+1j*ph, xi-1j*ph
                BS = BS+(0.5*wxi[None, :]*Qx.T*np.exp(-np.outer(S-s, cR)))@PR-(0.5*wxi[None, :]*Qx.T*np.exp(-np.outer(s, cL)))@LamL
                G['ops'][(k, m)] = D+np.diag(gam(k)-1/(4*x)-1j*w0)+(W*C)[:, None]*(BS-np.diag(el/W))
                G['LamL'][(k, m)] = LamL; G['PR'][(k, m)] = PR; G['LendC'][(k, m)] = Lend + np.exp(-cL*S)[:, None]*LamL   # slow L at S
                # wave-frame transients: + e^{-q s} Lam(0)  and  - e^{-q(S-s)} e^{i ph S} P(S)
                G['emis'][(k, m)] = (W*C)[:, None]*((0.5*wxi[None, :]*Qx.T*np.exp(-np.outer(s, xi)))@LamL
                                                   -(0.5*wxi[None, :]*Qx.T*np.exp(-np.outer(S-s, xi)))@(np.exp(1j*ph*S)*PR))
            else:
                G['ops'][(k, m)] = D+np.diag(gam(k)-1/(4*x)-1j*w0)+(W*C)[:, None]*(BS-np.diag(el/W))
                G['Lend'][k] = Lend                                                      # m_q = L_q(S) (wave frame) = Lend @ v
                G['Ifc'][k] = (W*C)[:, None]*(0.5*wxi[None, :]*Qx.T*np.exp(-np.outer(S-s, xi)))   # rows += Ifc @ n_q
    off = {}; o = 0
    for b in blocks: off[b] = o; o += N1
    G['off'] = off; G['Ntot'] = o
    A = np.zeros((o, o), complex)
    for b in blocks: A[off[b]:off[b]+N1, off[b]:off[b]+N1] = G['ops'][b]
    for (k, m), Em in G['emis'].items(): A[off[(k, k)]:off[(k, k)]+N1, off[(k, m)]:off[(k, m)]+N1] += Em
    for k in ks:   # trace rows: sum_m w_{k,m}(0) = a_k
        r = off[(k, 0)]; A[r] = 0
        for m in chans[k]: A[r, off[(k, m)]] = 1.0
    G['A'] = A; G['rowsc'] = {k: (np.sqrt(R0*x) if k == 0 else W) for k in ks}; G['Wk'] = {k: (np.ones(N1) if k == 0 else W) for k in ks}
    return G
def qterms(s=None):
    """ordered product terms (k,M) <- (j,m) x (l,m'), m+m' = M (scalar phase psi: channel-frame factor e^{i psi s});
    'dropped' = products whose label m+m' is outside M_k (their size is reported; the TRUE residual contains them)."""
    kept, dropped = [], []
    for k in ks:
        for j in ks:
            l = k-j
            if l not in chans: continue
            bt = beta(j, l)
            if bt == 0: continue
            for m in chans[j]:
                for mp in chans[l]:
                    Mo = m+mp; psi0 = th(j)+th(l)-th(k)-(om(j, m)+om(l, mp))
                    if Mo in chans[k]: kept.append((k, Mo, j, m, l, mp, bt, round(psi0+om(k, Mo), 14)))
                    else: dropped.append((k, Mo, j, m, l, mp, bt, psi0))
    return dict(kept=kept, dropped=dropped)
TERMS = qterms()
def Qeval(G, w, jac=False, terms=None, s=None, rowsc=None, Wk=None, N1=None, off=None):
    """Q rows per channel block (rowscale W for k != 0, (R0 x)^{1/2} for k = 0); w is a flat vector (interior) or dict (exterior)."""
    terms = terms or TERMS['kept']; s = G['s'] if s is None else s; rowsc = rowsc or G['rowsc']; Wk = Wk or G['Wk']
    if isinstance(w, dict): y = {b: w[b]/Wk[b[0]] for b in blocks}; N1 = len(s)
    else: N1 = N1 or G['N1']; off = off or G['off']; y = {b: w[off[b]:off[b]+N1]/Wk[b[0]] for b in blocks}
    out = {b: np.zeros(N1, complex) for b in blocks}; J = []; cache = {}
    for (k, Mo, j, m, l, mp, bt, psi) in terms:
        if psi not in cache: cache[psi] = np.exp(1j*psi*s)
        f = bt*cache[psi]*rowsc[k]; out[(k, Mo)] += f*y[(j, m)]*y[(l, mp)]
        if jac: J.append(((k, Mo), (l, mp), 2*f*y[(j, m)]/Wk[l]))
    return out, J
def Fres(G, w, lam, nq_data):
    off, N1 = G['off'], G['N1']; r = G['A']@w; q, _ = Qeval(G, w)
    for b in blocks:
        o = off[b]; k, m = b
        if m == 0: r[o+1:o+N1] -= q[b][1:]; r[o] -= lam*(A0 if k == 0 else M.aj(k))
        else: r[o:o+N1] -= q[b]
    for k, If in G['Ifc'].items(): o = off[(k, k)]; r[o:o+N1] += If@nq_data[k]
    return r
def Jac(G, w):
    off, N1 = G['off'], G['N1']; Jm = G['A'].copy(); _, J = Qeval(G, w, jac=True)
    for (bo, bi, v) in J:
        o, p = off[bo], off[bi]; rows = np.arange(1, N1) if bo[1] == 0 else np.arange(N1)
        Jm[o+rows, p+rows] -= v[rows]
    return Jm
def newton(G, w, lam, nqd, maxit=30, tol=1e-12):
    hist = []
    for it in range(maxit):
        r = Fres(G, w, lam, nqd); nr = float(np.max(np.abs(r))); dw = np.linalg.solve(Jac(G, w), -r); a = 1.0
        while a > 1/64:
            if nr < 1e-13 or float(np.max(np.abs(Fres(G, w+a*dw, lam, nqd)))) < (1-a/4)*nr: break
            a /= 2
        hist.append((nr, float(np.max(np.abs(dw))), a))
        if a <= 1/64:   # no decrease possible: accept only at the roundoff floor
            return w, it+1, nr < 1e-10, hist
        w = w+a*dw
        if a*np.max(np.abs(dw)) < tol*max(1.0, np.max(np.abs(w))): return w, it+1, True, hist
    return w, maxit, False, hist
def isolve(G, nqd, w=None):
    if QOFF: z = np.zeros(G['Ntot'], complex); return np.linalg.solve(G['A'], -Fres(G, z, 1.0, nqd))
    if w is None:
        w = np.zeros(G['Ntot'], complex)
        for lam in LAMS:
            w, its, ok, hh = newton(G, w, lam, nqd); log(f"   interior Newton lam={lam}: {its} its, ok={ok}, |F| " + " ".join(f"{h[0]:.1e}" for h in hh))
            assert ok, 'Newton failed (fold?)'
        return w
    w, its, ok, hh = newton(G, w, 1.0, nqd); log(f"   interior Newton (warm): {its} its, ok={ok}, |F| " + " ".join(f"{h[0]:.1e}" for h in hh)); assert ok; return w
def interp_fun(G, w):
    """channel functions as callables on [0,S]: values and s-derivatives."""
    t, a, Lg, off, N1, D = G['t'], G['a'], G['Lg'], G['off'], G['N1'], G['D']
    T = lambda sp: bary(t, 2*np.log1p(np.asarray(sp, float)/a)/Lg-1)
    return {b: (lambda sp, v=w[off[b]:off[b]+N1]: T(sp)@v) for b in blocks}, {b: (lambda sp, v=D@w[off[b]:off[b]+N1]: T(sp)@v) for b in blocks}
# ---------------- exterior (322 two-phase march, generalised to the channel set; Born/Picard) ----------------
def ext_mesh(H, D1, DMAX, gr=1.002):
    d = list(np.arange(0.0, D1+H/2, H))
    while d[-1] < DMAX: d.append(d[-1]+(d[-1]-d[-2])*gr)
    return np.array(d)
def wts(al, h):
    z = al*h; sm = np.abs(z) < 1e-4; zs = np.where(sm, 1, z)
    A = np.where(sm, .5-z/6, (1-(1+z)*np.exp(-z))/zs**2); B = np.where(sm, 1-z/2, (1-np.exp(-z))/zs)-A
    return np.exp(-z), h*A, h*B
def march(al, f, y0, hs):
    alc = 0.5*(al[1:]+al[:-1]); E, wa, wb = wts(alc, hs); o = np.empty(len(f), complex); o[0] = y0
    for i in range(len(hs)): o[i+1] = E[i]*o[i]+wa[i]*f[i]+wb[i]*f[i+1]
    return o
def sweeps(q, g, hs, L0, Rend):
    """L' = -q L + g (L(0)=L0), R' = q R - g (R(end)=Rend), exact exponential weights, vectorised over q."""
    E, wa, wb = wts(q[:, None]*np.ones((1, len(hs))), hs[None, :]); N = g.shape[1]
    L = np.empty(g.shape, complex); R = np.empty(g.shape, complex); L[:, 0] = L0; R[:, -1] = Rend
    for i in range(N-1): L[:, i+1] = E[:, i]*L[:, i]+wa[:, i]*g[:, i]+wb[:, i]*g[:, i+1]
    for i in range(N-2, -1, -1): R[:, i] = E[:, i]*R[:, i+1]+wb[:, i]*g[:, i]+wa[:, i]*g[:, i+1]   # backward: near point i gets the B weight
    return L, R
def march_wave(al, rhs0, y0, hs, q, hW, cf, L0):
    """wave channel with its CAUSAL BS part implicit:  v' + al v = rhs0 + sum_q cf_q L_q,  L_q' = -q L_q + hW_q v,  L(0) = L0.
    Exact exponential weights for both; the coupling at the new point is a scalar solve.  Returns v, L."""
    alc = 0.5*(al[1:]+al[:-1]); Ev, av, bv = wts(alc, hs); EL, aL, bL = wts(q[:, None]*np.ones((1, len(hs))), hs[None, :])
    N = len(rhs0); v = np.empty(N, complex); L = np.empty((len(q), N), complex); v[0] = y0; L[:, 0] = L0
    F0 = rhs0[0]+cf[:, 0]@L0
    for i in range(N-1):
        Lk = EL[:, i]*L[:, i]+aL[:, i]*hW[:, i]*v[i]; cL = bL[:, i]*hW[:, i+1]           # L_{i+1} = Lk + cL v_{i+1}
        Fk = rhs0[i+1]+cf[:, i+1]@Lk; cF = cf[:, i+1]@cL                                 # F_{i+1} = Fk + cF v_{i+1}
        vn = (Ev[i]*v[i]+av[i]*F0+bv[i]*Fk)/(1-bv[i]*cF); v[i+1] = vn; L[:, i+1] = Lk+cL*vn; F0 = Fk+cF*vn
    return v, L
def qs(al, F, d, nt=5):
    """slow particular solution of w' + al w = F (quasi-static series, |al| >> slow rates): w = sum_n h_n, h_0 = F/al, h_n = -h_{n-1}'/al."""
    h = F/al; w = h.copy()
    for _ in range(nt): h = -np.gradient(h, d, edge_order=2)/al; w = w+h
    return w
def dfun(f, d, p):
    out = [f]
    for _ in range(p): out.append(np.gradient(out[-1], d, edge_order=2))
    return out
def scan2(E, inc, x0, rev=False):
    """y_{i+1} = E_i y_i + inc_i along axis 1 (y_0 = x0), E: (nq, N-1); rev: y_i = E_i y_{i+1} + inc_i, y_{N-1} = x0.
    The run of constant E (uniform mesh) is done by lfilter per row, the rest by a vector loop."""
    from scipy.signal import lfilter
    nq_, N = inc.shape[0], inc.shape[1]+1; y = np.empty((nq_, N), complex)
    u = 0
    while u+1 < N-1 and np.all(E[:, u+1] == E[:, 0]): u += 1          # steps 0..u uniform
    if not rev:
        y[:, 0] = x0
        for i in range(nq_): y[i, 1:u+2] = lfilter([1.0], [1.0, -E[i, 0]], inc[i, :u+1], zi=np.array([E[i, 0]*x0[i]]))[0]
        for j in range(u+1, N-1): y[:, j+1] = E[:, j]*y[:, j]+inc[:, j]
    else:
        y[:, -1] = x0
        for j in range(N-2, u, -1): y[:, j] = E[:, j]*y[:, j+1]+inc[:, j]
        for i in range(nq_): y[i, u::-1] = lfilter([1.0], [1.0, -E[i, 0]], inc[i, u::-1], zi=np.array([E[i, 0]*y[i, u+1]]))[0]
    return y
class Exterior:
    """322 marched exterior on [S, S+DMAX], all channels.  Every channel is marched from its interface value with the plain
    diagonal operator  w' + (gam_k - 1/(4x) - i om) w  (exact exponential weights); the whole BS term (S - ell_k) is evaluated
    EXACTLY by L/R sweeps in the channel frame (kernel c = q + i ph) and iterated (Born) together with Q (Picard).  The homogeneous
    solution of each channel is a lab-frame street mode, on which S - ell_k is O(rho*): no resonant Born feedback."""
    def __init__(self, S, H=H, D1=D1, DMAX=DMAX):
        self.S = S; self.d = ext_mesh(H, D1, DMAX); self.s = S+self.d; self.x = R0+self.s; self.hs = np.diff(self.d); x = self.x
        self.W = Wf(x); self.Wk = {k: (np.ones(len(x)) if k == 0 else self.W) for k in ks}; self.rowsc = {k: (np.sqrt(R0*x) if k == 0 else self.W) for k in ks}
        self.C = {k: Ck(k, x) for k in ks if k}; self.el = {k: ell(k, x) for k in ks if k}; self.Qx = {}; self.h = {}; self.keep = {}
        for k in ks:
            if not k: continue
            Qx, Px, _ = QP(k, x, xi); self.Qx[k] = Qx; self.h[k] = Px/self.W[None, :]      # h_q(x)/W: g = h*w
            self.keep[k] = np.nonzero(np.max(np.abs(wxi[:, None]*Qx), 1)*np.max(np.abs(Px), 1) > 1e-22)[0]
        self.tail = {k: self.tail_kernel(k) for k in ks if k}
        self.iu = int(np.sum(np.abs(self.hs-self.hs[0]) < 1e-12*self.hs[0]))     # uniform steps (lfilter part)
    def kern(self, k, m):
        """exact-exponential weights for L (c) and R (c') of channel (k,m): uniform part as (nq,1) scalars, geometric part as arrays."""
        kp = self.keep[k]; c = xi[kp]+1j*(th(k)-om(k, m)) if m != k else xi[kp]+0j; cp = np.conj(c) if m != k else c
        hu, hg = self.hs[:self.iu], self.hs[self.iu:]
        WL = [np.concatenate([np.broadcast_to(a, (len(kp), 1)), b], 1) for a, b in zip(wts(c[:, None], hu[:1][None, :]), wts(c[:, None], hg[None, :]))]
        WR = [np.concatenate([np.broadcast_to(a, (len(kp), 1)), b], 1) for a, b in zip(wts(cp[:, None], hu[:1][None, :]), wts(cp[:, None], hg[None, :]))]
        return WL, WR
    def tail_kernel(self, k):
        """R_q at the far cut for a wave tail v = v(D) Phi(s)/Phi(D), Phi = W C x^{3/2}/s (321 leading memory-wave shape)."""
        sD = self.s[-1]; ts = sD*np.geomspace(1, 1e3, 3000); xt = R0+ts; Phi = lambda xx: Wf(xx)*Ck(k, xx)*xx**1.5/(xx-R0)
        _, Pt, _ = QP(k, xt, xi); integ = np.exp(-np.outer(xi, ts-sD))*Pt/Wf(xt)[None, :]*(Phi(xt)/Phi(np.array([R0+sD])))[None, :]
        return np.trapezoid(integ, ts, axis=1)
    def init(self, G, w):
        F, dF = interp_fun(G, w); self.w0 = {b: complex(F[b](np.array([self.S]))[0]) for b in blocks}
        N1 = G['N1']; off = G['off']; wb = lambda b: w[off[b]:off[b]+N1]
        self.L0 = {}
        for k in ks:
            if not k: continue
            for m in chans[k]: self.L0[(k, m)] = (G['Lend'][k] if m == k else G['LendC'][(k, m)])@wb((k, m))
        self.lam = {k: sum(G['LamL'][(k, m)]@wb((k, m)) for m in chans[k] if m != k) for k in ks if k}
        self.PRint = {(k, m): G['PR'][(k, m)]@wb((k, m)) for k in ks if k for m in chans[k] if m != k}
        if not hasattr(self, 'w'):
            self.w = {}
            for b in blocks:
                k, m = b; g = gam(k) if k else 0.0
                self.w[b] = self.w0[b]*(np.exp(-g*self.d) if m != k else (self.x[0]/self.x))
        else:
            for b in blocks: self.w[b] = self.w[b]-self.w[b][0]+self.w0[b]
    def bs(self, k, m):
        """exact (S_k - 0)[e^{-i om s} f] in the channel frame on the mesh, and R_q(S) (kept q)."""
        kp = self.keep[k]; (EL, aL, bL), (ER, aR, bR) = self.kern(k, m); g = self.h[k][kp]*self.w[(k, m)][None, :]; iu = self.iu
        ex = lambda A: np.concatenate([np.repeat(A[:, :1], iu, 1), A[:, 1:]], 1)        # expand to all N-1 steps
        incL = ex(aL)*g[:, :-1]+ex(bL)*g[:, 1:]; incR = ex(bR)*g[:, :-1]+ex(aR)*g[:, 1:]
        L = scan2(ex(EL), incL, self.L0[(k, m)][kp]); Rend = (self.tail[k][kp]*self.w[(k, m)][-1]) if m == k else np.zeros(len(kp), complex)
        R = scan2(ex(ER), incR, Rend, rev=True)
        return (0.5*wxi[kp, None]*self.Qx[k][kp]*(R-L)).sum(0), R[:, 0]
    def sweep(self):
        x, d, hs = self.x, self.d, self.hs; Q, _ = Qeval(None, self.w, s=self.s, rowsc=self.rowsc, Wk=self.Wk)
        new = {}; self.RS = {}
        for k in ks:
            for m in chans[k]:
                b = (k, m); w0 = om(k, m)
                if k == 0: al = MU0/x-1j*w0+0j; rhs = Q[b]/x
                else:
                    al = gam(k)-1/(4*x)-1j*w0+0j; C = self.C[k]
                    if np.max(np.abs(self.w[b])) < 1e-15: Sb = 0.0; self.RS[b] = np.zeros(nq, complex)
                    else: Sb, RS = self.bs(k, m); self.RS[b] = np.zeros(nq, complex); self.RS[b][self.keep[k]] = RS
                    rhs = Q[b]-C*(self.W*Sb-self.el[k]*self.w[b])
                    if m == k: rhs = rhs-self.W*C*(0.5*wxi[:, None]*self.Qx[k]*np.exp(-np.outer(xi, self.s))*self.lam[k][:, None]).sum(0)
                new[b] = march(al, rhs, self.w0[b], hs)
        dif = max(float(np.max(np.abs(new[b]-self.w[b]))) for b in blocks); self.w = new; return dif
    def nmoments(self):
        """n_q for the interior wave rows (wave frame): exterior R_q(S) of the wave channel + sum over local channels of
        e^{i ph S} R_q^{ext}(S)  (the interior subtracts its own series value e^{i ph S} P^int_q(S); mismatch = interface defect)."""
        n = {}; self.mis = {}
        for k in ks:
            if not k: continue
            acc = self.RS[(k, k)].copy(); mis = 0.0
            for m in chans[k]:
                if m == k: continue
                ph = th(k)-om(k, m); acc += np.exp(1j*ph*self.S)*self.RS[(k, m)]
                Q0 = 0.5*wxi*QP(k, np.array([R0+self.S]), xi)[0][:, 0]
                mis = max(mis, float(np.abs(Q0@(self.RS[(k, m)]-self.PRint[(k, m)]))))
            n[k] = acc; self.mis[k] = mis
        return n
    def funcs(self):
        from scipy.interpolate import CubicSpline
        return {b: CubicSpline(self.s, self.w[b]) for b in blocks}
# ---------------- pipeline ----------------
def pipeline(n=NN, S=S, nsw=NSW, jb=JB, H=H, verbose=True):
    G = interior(n, S); log(f"interior built: n={n} S={S} a={G['a']} blocks={len(blocks)} N={G['Ntot']} channels/harm={len(chans[1]) if 1 in chans else 0}")
    E = Exterior(S, H=H); log(f"exterior mesh: {len(E.d)} pts (H={H} to {D1:g}, geometric to {DMAX:g})")
    nqd = {k: np.zeros(nq, complex) for k in ks if k}; w = None; hist = []
    for sw in range(nsw+1):
        w = isolve(G, nqd, w); E.init(G, w)
        for it in range(jb):
            dif = E.sweep(); log(f"   Schwarz {sw} Born/Picard sweep {it+1}: sup|dw| = {dif:.3e}")
            if dif < 1e-14: break
        nn = E.nmoments(); dn = max(float(np.max(np.abs(nn[k]-nqd[k]))) for k in nn)
        hist.append(dict(sweep=sw, dn=dn, born_last=dif, local_mismatch={str(k): v for k, v in E.mis.items()}))
        log(f"Schwarz {sw}: |dn| = {dn:.3e}  local P(S) mismatch {max(E.mis.values()):.2e}")
        if sw < nsw: nqd = nn
    return G, w, E, nqd, hist
def composite(G, w, E):
    F, dF = interp_fun(G, w); sp = E.funcs(); S_ = G['S']
    def Y(k, s):
        s = np.asarray(s, float); out = np.zeros(len(s), complex); i = s <= S_; o = ~i
        for m in chans[k]:
            ph = np.exp(-1j*om(k, m)*s)
            if i.any(): out[i] += ph[i]*F[(k, m)](s[i])
            if o.any(): out[o] += ph[o]*sp[(k, m)](s[o])
        return out
    def dY(k, s):
        s = np.asarray(s, float); out = np.zeros(len(s), complex); i = s <= S_; o = ~i
        for m in chans[k]:
            ph = np.exp(-1j*om(k, m)*s); wv = lambda ss: F[(k, m)](ss) if ss is s[i] else sp[(k, m)](ss)
            if i.any(): out[i] += ph[i]*(dF[(k, m)](s[i])-1j*om(k, m)*F[(k, m)](s[i]))
            if o.any(): out[o] += ph[o]*(sp[(k, m)](s[o], 1)-1j*om(k, m)*sp[(k, m)](s[o]))
        return out
    return Y, dY
# ---------------- independent evaluator of the TRUE operator (lab frame, no channels, no series, no Born) ----------------
def scan(ratio, inc, rev=False):
    """y[p+1] = ratio[p] y[p] + inc[p], y[0] = 0 (or reversed); uniform-ratio runs via lfilter, the rest by a loop."""
    from scipy.signal import lfilter
    n = len(inc); y = np.zeros(n+1, complex)
    if rev: return scan(ratio[::-1], inc[::-1])[::-1]
    i = 0
    while i < n:
        j = i
        while j+1 < n and ratio[j+1] == ratio[i]: j += 1
        if j-i > 8:
            seg = lfilter([1.0], [1.0, -ratio[i]], inc[i:j+1], zi=np.array([ratio[i]*y[i]]))[0]; y[i+1:j+2] = seg
        else:
            for p in range(i, j+1): y[p+1] = ratio[p]*y[p]+inc[p]
        i = j+1
    return y
def true_residual(Y, dY, Sx, DREF=env('DREF', 2.0e4), DSRC=None, hr=env('REFH', 0.25)):
    DSRC = DSRC or Sx+DMAX
    e = [*np.arange(0, DREF+hr/2, hr)]; h = hr
    while e[-1] < DSRC: h *= 1.01; e.append(e[-1]+h)
    e = np.array(e); hp = np.diff(e); hp[:int(round(DREF/hr))] = hr
    sn = e[:-1, None]+(GLx[None, :]+1)/2*hp[:, None]; wn = GLw[None, :]/2*hp[:, None]; ev = e <= DREF+1e-9; ee = e[ev]; xe = R0+ee
    Yn = {k: Y(k, sn.ravel()) for k in ks}; Ye = {k: Y(k, ee) for k in ks}; dYe = {k: dY(k, ee) for k in ks}
    xs = R0+sn.ravel(); We = Wf(xe); Ws = Wf(xs); res = {}
    yv = {k: (Ye[k] if k == 0 else Ye[k]/We) for k in ks}
    for k in ks:
        if k == 0: r = xe*dYe[0]+MU0*Ye[0]
        else:
            t = th(k); out = np.zeros(len(e), complex); Qx, _, _ = QP(k, R0+e, xi); f = (Yn[k]/Ws)
            for iq, (q, wq) in enumerate(zip(xi, wxi)):
                _, Pq, _ = QP(k, xs, np.array([q])); Pq = Pq[0]
                if np.max(np.abs(wq*Qx[iq]))*np.max(np.abs(Pq)) < 1e-26: continue
                c, cp = q+1j*t, q-1j*t; g = (Pq*f).reshape(sn.shape)*wn
                IL = (g*np.exp(c*(sn-e[1:, None]))).sum(1); IR = (g*np.exp(-cp*(sn-e[:-1, None]))).sum(1)
                L = scan(np.exp(-c*hp), IL); R = scan(np.exp(-cp*hp), IR, rev=True)
                out += wq*Qx[iq]*0.5*(R-L)
            Sv = out[ev]; r = dYe[k]+(gam(k)-1/(4*xe))*Ye[k]+We*Ck(k, xe)*(Sv-ell(k, xe)*Ye[k]/We)
        Qk = np.zeros(len(ee), complex)
        for j in ks:
            l = k-j
            if l not in Ye: continue
            bt = beta(j, l)
            if bt: Qk += bt*yv[j]*yv[l]*np.exp(1j*(th(j)+th(l)-th(k))*ee)
        r = r-(np.sqrt(R0*xe) if k == 0 else We)*Qk; r[0] = 0.0
        # diag propagation (Theorem 305/322 Y): e' + al e = r, e(0) = 0
        al = (MU0/xe if k == 0 else gam(k)-1/(4*xe))+0j; rr = r/xe if k == 0 else r
        epr = march(al, rr, 0.0, np.diff(ee)); res[k] = dict(s=ee, r=r, e=epr)
    return res
# ---------------- diagnostics ----------------
def resid_table(res, S_):
    out = {}
    for k, d in res.items():
        s_, r, e = d['s'], np.abs(d['r']), np.abs(d['e']); z = lambda m: (float(r[m].max()) if m.any() else 0.0, float(e[m].max()) if m.any() else 0.0)
        I = s_ <= S_-50; F = (s_ > S_-50) & (s_ < S_+50); X_ = (s_ >= S_+50) & (s_ <= 0.9*s_[-1])
        out[str(k)] = dict(r_int=z(I)[0], Y_int=z(I)[1], r_ifc=z(F)[0], Y_ifc=z(F)[1], r_ext=z(X_)[0], Y_ext=z(X_)[1],
                           Y_all=float(e[s_ <= 0.9*s_[-1]].max()), Y_at=float(s_[np.argmax(e*(s_ <= 0.9*s_[-1]))]))
    return out
def block_norms(G, w):
    """(I-T)^{-1} ~ A_N Ld = J^{-1} Ld block norms on the core [0,S], harmonic-folded (+-l).  G_chan[k][l] = max over input channels c'
    of sum over output channels c of ||B_{c,c'}||_inf  (lab-sup estimate for single-carrier inputs, since sup|Y_k| <= sum_c sup|w_c|);
    G_slow = the m=0 -> m=0 blocks (the street-scale part, comparable with 312/324)."""
    J = Jac(G, w); N1, off = G['N1'], G['off']; x = G['x']; D = G['D']; Ld = np.zeros_like(J)
    for (k, m) in blocks:
        o = off[(k, m)]; Ld[o:o+N1, o:o+N1] = (np.diag(x)@D+np.diag(MU0-1j*om(k, m)*x)) if k == 0 else D+np.diag(gam(k)-1/(4*x)-1j*om(k, m))
    for k in ks:
        r = off[(k, 0)]; Ld[r] = 0
        for m in chans[k]: Ld[r, off[(k, m)]] = 1.0
    B = np.linalg.solve(J, Ld); Ldi = np.linalg.inv(Ld); trc = {off[(k, 0)] for k in ks}
    def sub(Mx, bo, bi):
        ro = [i for i in range(off[bo], off[bo]+N1) if i not in trc]; ci = [j for j in range(off[bi], off[bi]+N1) if j not in trc]
        return float(np.max(np.abs(Mx[np.ix_(ro, ci)]).sum(1)))
    Kp = range(0, KC+1); Gch = np.zeros((KC+1, KC+1)); Gsl = np.zeros((KC+1, KC+1)); Gd = {}
    for k in Kp:
        for l in Kp:
            for ll in ({l, -l}):
                Gch[k, l] += max(sum(sub(B, (k, c), (ll, cp)) for c in chans[k]) for cp in chans[ll]); Gsl[k, l] += sub(B, (k, 0), (ll, 0))
        Gd[k] = max(sum(sub(Ldi, (k, c), (k, cp)) for c in chans[k]) for cp in chans[k]); Gd[f"{k}_slow"] = sub(Ldi, (k, 0), (k, 0))
    nm = np.ones(B.shape[0], bool); nm[list(trc)] = False
    Ghat_max = float(np.max(np.abs(B[np.ix_(nm, nm)]).sum(1))); im = int(np.argmax(np.abs(B[np.ix_(nm, nm)]).sum(1))); rb = np.nonzero(nm)[0][im]
    where = [b for b in blocks if off[b] <= rb < off[b]+N1][0]
    return dict(G_chan=Gch.tolist(), G_slow=Gsl.tolist(), Gdiag=Gd, Ghat_maxnorm=Ghat_max, Ghat_maxnorm_row=str(where),
                Ghat_lab=float(max(Gch[k].sum() for k in Kp)), Ghat_slow=float(max(Gsl[k].sum() for k in Kp)),
                Jinv=float(np.max(np.abs(np.linalg.inv(J)).sum(1))))
def fit321(G, w, E, ks_odd=(1, 3)):
    """321's two matching constants per odd k, as functions of s (constancy = consistency with 321's closed forms):
       A_k(s) = y_slow,k / y^E_k (321 E-sector ODE, started at the trace),  B_k(s) = (v_k/W) / h_k (321 memory wave incl. log phase).
       Points where |y^E| < 1e-11 are skipped (E sector below the 321 ODE's tolerance)."""
    os.environ.update(XIGRID='code', NXI=str(len(xi)), KAP0=str(KAP0), KC=str(KC)); sys.path.insert(0, os.path.join(SCR, 'a321'))
    import tail321 as T3
    if env('FIT321ETA', '312') == 'exact' and not getattr(T3, '_eta343', False):   # 343: 321's E sector / wave forcing with the SAME exact closure
        _b0 = T3.beta; T3.beta = lambda j, l: _b0(j, l)*_etaf(j, l); T3._eta343 = True   # (default '312' = 329 behaviour, 321 file untouched)
        log('   [343] fit321: tail321.beta x exact Galerkin eta-factors (all k)')
    smax = 2.0e4; Yt = T3.esector(); tab = T3.rho_table(smax); YO, _ = T3.ode_E(smax, tab); out = {}
    y0f = lambda v: float(YO(v)[0]); F, _ = interp_fun(G, w)
    for k in ks_odd:
        if k > KC: continue
        rec = []
        for sv in [50.0, 300.0, 800.0, G['S']-50, G['S']+200, G['S']+800, G['S']+1800, G['S']+4000, G['S']+8000, G['S']+15000]:
            if sv <= G['S']: s_ = sv; u = complex(F[(k, 0)](np.array([sv]))[0]); v = complex(F[(k, k)](np.array([sv]))[0])
            else: i = int(np.argmin(np.abs(E.s-sv))); s_ = float(E.s[i]); u = complex(E.w[(k, 0)][i]); v = complex(E.w[(k, k)][i])
            x_ = R0+s_; Wx = float(Wf(x_)); yE = complex(YO(s_)[k])
            h0, _, _ = T3.h_series(k, x_, Yt[k], y0f=y0f); kH = T3.kappaH(k, x_)
            Dt = T3.gam(k)-1j*T3.th(k)-T3.C(k, x_)*T3.ell(k, x_)+T3.sig(k)*y0f(s_); h = h0*(s_/T3.S_REF)**(kH/Dt) if kH else h0
            rec.append(dict(s=s_, A=(str(u/Wx/yE) if abs(yE) > 1e-11 else None), B=str(v/Wx/h), yE=abs(yE), h=abs(h), u=abs(u)/Wx, v=abs(v)/Wx))
        out[str(k)] = rec
        log(f"   321 constants k={k}:  s: A_k(s) | B_k(s)")
        for r in rec: log(f"      s={r['s']:8.1f}  A={r['A']}  B={complex(r['B']):.5f}   |yE|={r['yE']:.2e} |u|={r['u']:.2e} |h|={r['h']:.2e} |v|={r['v']:.2e}")
    return out
if __name__ == '__main__':
    log(f"[329] KC={KC} MCH={MCH} N={NN} S={S} (X={R0+S:g}) A={AMAP} MSER={MSER} H={H} D1={D1:g} DMAX={DMAX:g} QOFF={QOFF} KAP0={KAP0} "
        f"Om={M.Om} g1={M.g1} amps " + " ".join(f"{k}:{M.aj(k):.4g}" for k in range(1, KC+1)) + f"  dropped-label products: {len(TERMS['dropped'])}")
    TAG = f"K{KC}_N{NN}_H{H}_Q{QOFF}" + ("_eta" if ETA == "global" and not QOFF else "") + env('TAGX', ''); LOAD = env('LOAD', '')
    ODIR = env('OUTDIR', HERE); os.makedirs(ODIR, exist_ok=True)   # 343: OUTDIR/TAGX (defaults reproduce 329 paths)
    if LOAD:   # resume diagnostics from a saved solution (no solve)
        Z = np.load(LOAD, allow_pickle=True); G = interior(NN, S); w = Z['w']; E = Exterior(S, H=H); E.init(G, w)
        E.w = {(k, m): Z[f"ext_{k}_{m}"] for (k, m) in blocks}; hist = json.loads(str(Z['hist'])); log(f"loaded {LOAD}")
    else:
        G, w, E, nqd, hist = pipeline()
        np.savez(os.path.join(ODIR, f"sol329_{TAG}.npz"), w=w, s=G['s'], t=G['t'], a=G['a'], S=S, sext=E.s, hist=json.dumps(hist),
                 **{f"ext_{k}_{m}": E.w[(k, m)] for (k, m) in blocks}); log(f"saved sol329_{TAG}.npz")
    out = dict(KC=KC, MCH=MCH, N=NN, S=S, X=R0+S, A=AMAP, MSER=MSER, H=H, D1=D1, DMAX=DMAX, QOFF=QOFF, KAP0=KAP0, Om=M.Om, g1=M.g1,
               amps={k: M.aj(k) for k in range(1, KC+1)}, schwarz=hist)
    F, _ = interp_fun(G, w); s0 = np.array([0.0, 10.0, 100.0, 600.0, S])
    out['channels_sup'] = {f"{k},{m}": float(max(np.abs(w[G['off'][(k, m)]:G['off'][(k, m)]+G['N1']]).max(), np.abs(E.w[(k, m)]).max())) for (k, m) in blocks if k >= 0}
    log("channel sups (k>=0): " + " ".join(f"({k},{m}):{v:.1e}" for (k, m), v in ((tuple(map(int, kk.split(','))), vv) for kk, vv in out['channels_sup'].items())))
    Y, dY = composite(G, w, E)
    if env('REF', 1):
        t1 = time.time(); res = true_residual(Y, dY, S); out['true_residual'] = rt = resid_table(res, S)
        log(f"TRUE residual (independent evaluator, {time.time()-t1:.0f}s): per k: r_int / r_ifc / r_ext ; Y_int / Y_ifc / Y_ext ; Y_all@s")
        for k in sorted(rt, key=int):
            v = rt[k]; log(f"   k={k:>2}: r {v['r_int']:.2e} / {v['r_ifc']:.2e} / {v['r_ext']:.2e} ;  Y {v['Y_int']:.2e} / {v['Y_ifc']:.2e} / {v['Y_ext']:.2e} ; Y_all {v['Y_all']:.2e} @ s={v['Y_at']:.0f}")
    if env('FIT321', 1) and not QOFF:
        try: out['matching_321'] = fit321(G, w, E)
        except Exception as ex: log("fit321 failed:", ex)
    if env('BLOCKS', 1):
        bn = block_norms(G, w); out['blocks'] = bn
        log(f"blocks: Ghat_lab = {bn['Ghat_lab']:.4g}, Ghat_slow = {bn['Ghat_slow']:.4g}, Ghat (max-norm over all channel nodes) = {bn['Ghat_maxnorm']:.4g} (row {bn['Ghat_maxnorm_row']}), ||J^-1|| = {bn['Jinv']:.4g}; Gdiag " + ", ".join(f"{k}:{v:.4g}" for k, v in bn['Gdiag'].items()))
        log("   G_slow[k][l] = " + json.dumps([[round(v, 4) for v in row] for row in bn['G_slow']]))
        log("   G_chan[k][l] = " + json.dumps([[round(v, 4) for v in row] for row in bn['G_chan']]))
    OUT = env('OUT', os.path.join(ODIR, f"street329_{TAG}.json"))
    json.dump(out, open(OUT, 'w'), indent=1, default=str); log(f"wrote {OUT}")
