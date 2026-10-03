"""312: PRODUCTION global-in-x street Newton solver (305 §2.2 design) with the k = 0 mean wake INSIDE the same global solve
(305 §5 reading 6(iii): the O16/O17 loop is inverted, not small-gained), and the Theorem 305 constants + radii-polynomial verdict.

Envelope model = 305's profile-projected (n_eta = 1) model, made NONLINEAR so that a Newton solve is meaningful:
  unknowns  yt_k(s) = W(s) y_k(s),  W = (x/R0)^{1/4},  k = -KC..KC  (k = 0 = mean-wake deviation h0 in Theorem A units),  s = x - R0
  k != 0 :  y_k' = -gam_k y_k - C_k(x)[(S_k y_k)(x) - ell_k(x) y_k(x)] + Q_k(y),           y_k(0) = a_k  (trace, real gauge)
  k  = 0 :  x y_0' = -mu0 y_0 + x Q_0(y)          (tau = ln x form; OU gap mu0 of the first even non-momentum Hermite mode)
  Q_k(y) = sum_{j+l=k} beta_{jl} y_j y_l e^{i(th_j+th_l-th_k)s}   (symmetric beta):
     j,l != 0     : beta = -1/4 [cJ(j)(Cold_|j|+Cnew_|l|) + cJ(l)(Cold_|l|+Cnew_|j|)]   => d Q_k/d y_l = e_kl of 305 (symmetrised)  MODEL
     (0,k),(k,0)  : beta = -sig_k/2,  sig_k = (|lam_k| + Mn|lam_1|/|lam_k|) s_w 1.25       => O17 row of 305 §4.2               MODEL
     (l,-l) -> 0  : beta = -kap0 cN, kap0 calibrated so that the linearisation at the trace street reproduces 305's L_0S row  MODEL
  S_k : exact non-causal BS kernel of 305 (product integration on an auxiliary P1 mesh up to SMAX, Chebyshev-interpolated input)
Discretisation (305 §2.2): mapped Chebyshev s = L(1+t)/(1-t), CGL nodes, yt(t=1) = 0 (decay at infinity), collocation rows.
Norms: X = max_k sup|yt_k| (= sup W|y|), S = max_k sup W|g| (k=0: sup W x|g|) -- node sups (continuum sup: IND, Lebesgue const).
Constants (Theorem 305): Z0 (Higham-rigorous for the ASSEMBLED float matrix; optional python-flint acb check), Ghat, Gamma, Z1proj
(iterated form, measured on the 2n grid), Z1inf (BS truncation beyond SMAX, 305 bound), z12 (direct, solved street), tail
(perron289 at R0), Z2 (core beta-rows x diag gains, tail perron283 rows), Y (2n-grid residual of the interpolated Newton solution,
core + tail-harmonic forcing |k| in (KC,2KC]).  Everything except Z0/Ghat-as-matrix-norms is IND (float model constants).
env: TRACE_JSON | ORBIT_NPZ (+GAL_R) | AMPS(trace|dns)  A1 A0 R0 KC NC L SMAX H0 S1 GROW NXI CN CJ1 CJ2 MU0 G1 ARB(0/1) OUT
"""
import os, sys, json, math, time, subprocess, numpy as np
t0 = time.time()
env = lambda k, d: type(d)(os.environ.get(k, d))
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.dirname(HERE)
nu = 2/65; Om = env('OMEGA', 0.45660); Dd = env('D', 1.4557)
R0 = env('R0', 300.0); KC = env('KC', 4); NC = env('NC', 64); Lmap = env('L', 300.0)
SMAX = env('SMAX', 20000.0); H0 = env('H0', 2.0); S1 = env('S1', 600.0); GROW = env('GROW', 1.03); NXI = env('NXI', 120)
g1 = env('G1', 4.75e-3); CJ1, CJ2, CN = env('CJ1', 0.43), env('CJ2', 0.15), env('CN', 0.146); MU0 = env('MU0', 1.0)
A1 = env('A1', 0.4975); A0 = env('A0', 0.0); AMPS = env('AMPS', 'trace'); ARB = env('ARB', 0)
s_w, eps, M1 = 0.10, 0.155, 1.625e-2; Mn = M1/eps
# ---------------- inputs: trace at r = R0 ----------------
amp = {1: A1, 2: 8.1e-3*math.exp(-(R0-200)*2*g1), 3: 2.1e-3*math.exp(-(R0-200)*3*g1)}   # 305 provisional (slaved decay)
TRACE_JSON = os.environ.get('TRACE_JSON', ''); ORBIT_NPZ = os.environ.get('ORBIT_NPZ', '')
if ORBIT_NPZ and not TRACE_JSON:   # produce the trace with trace242 at GAL_R = R0
    a242 = os.path.join(SCR, 'a242'); assert float(os.environ.get('GAL_R', R0)) == R0, 'GAL_R must equal R0'
    subprocess.run([sys.executable, 'trace242.py', ORBIT_NPZ, str(Dd), '11'], cwd=a242, check=True,
                   env=dict(os.environ, BETA='0.125', GAL_R=str(int(R0)), OMP_NUM_THREADS='1'))
    TRACE_JSON = os.path.join(a242, f"trace242_{os.path.splitext(os.path.basename(ORBIT_NPZ))[0]}.json")
if TRACE_JSON:
    sys.path.insert(0, os.path.join(SCR, 'a346')); from traceprop346 import load_trace   # 346: r < R0 traces propagated per harmonic
    _tp = load_trace(TRACE_JSON, R0); amp = {k: a for k, a in _tp['amp'].items() if k <= KC}
    g1 = _tp['g1']; Om = _tp['Om']; Dd = _tp['D']; AMPS = 'trace_json' if _tp['r'] == R0 else f"trace_json(r={_tp['r']:g}->R0)"
    if g1 <= 0: print(f"WARNING: trace gamma_1 = {g1:.3e} <= 0 (mu > kappa at R0) -- Lemma E diagonal not dissipative; using |gamma_1|", flush=True); g1 = abs(g1)
elif AMPS == 'dns':
    cd = [4.3, 3.4, 0.43, 0.31, 0.063, 0.026, 0.010, 0.0047]; amp = {j: A1*cd[j]/cd[1] for j in range(1, 8)}
lamp = lambda k: (1-np.sqrt(1+4j*nu*abs(k)*Om))/(2*nu)
lam = lambda k: lamp(k) if k > 0 else np.conj(lamp(k))
th = lambda k: 0.0 if k == 0 else lam(k).imag
gam = lambda k: g1 if abs(k) == 1 else -lamp(k).real
Cb = (math.pi/0.125)**0.25/math.sqrt(2); pre = Cb/math.sqrt(R0); deta = 0.71/math.sqrt(nu*R0)
def Lam(l):
    L = lamp(l); c = abs(1-eps-2*nu*L); Ml = M1*abs(lamp(1))/abs(L); return abs(L)*(1+eps/c)+Ml/c+2.0*gam(l)
Cold = lambda j: pre*(abs(lamp(j))+deta); Cnew = lambda l: pre*(Lam(l)+deta)
cJ = lambda j: CJ1 if abs(j) == 1 else CJ2
def aj(j):   # trace amplitude, slaved beyond the given ones (305 recursion)
    j = abs(j)
    if j in amp: return amp[j]
    m0 = max(amp); a = amp[m0]
    for m in range(m0+1, j+1): a = CJ2*(Cold(1)+Cold(m-1))*amp[1]*a/(m*g1+(-lamp(m).real))
    return a
sig = lambda k: (abs(lamp(k))+Mn*abs(lamp(1))/abs(lamp(k)))*s_w*1.25
QOFF = env('QOFF', 0); NO0 = env('NO0', 0)   # diagnostics: QOFF linear only; NO0 decouple k=0
def beta(j, l, kap0):
    if QOFF: return 0.0
    if NO0 and (j == 0 or l == 0 or j == -l): return 0.0
    if j == 0 and l == 0: return 0.0                     # Theorem A's own k=0 nonlinearity: NOT in this system (b0_A side)
    if j == 0: return -sig(l)/2
    if l == 0: return -sig(j)/2
    if j == -l: return -kap0*CN/2*(cJ(j)*(Cold(abs(j))+Cnew(abs(j))))/(cJ(1)*(Cold(1)+Cnew(1)))  # O16 row, shape ~ street coupling
    return -0.25*(cJ(j)*(Cold(abs(j))+Cnew(abs(l)))+cJ(l)*(Cold(abs(l))+Cnew(abs(j))))
ks = list(range(-KC, KC+1)); nk = len(ks)
print(f"[312] R0={R0} KC={KC} NC={NC} L={Lmap} SMAX={SMAX} amps={AMPS} {{{', '.join(f'{j}:{v:.4g}' for j, v in sorted(amp.items()))}}} "
      f"g1={g1:.4g} cN={CN} mu0={MU0} A0={A0}", flush=True)
# ---------------- Chebyshev machinery ----------------
def cgl(n):
    j = np.arange(n+1); t = np.cos(np.pi*j/n); c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j
    T = t[:, None]-t[None, :]; D = (c[:, None]/c[None, :])/(T+np.eye(n+1)); D -= np.diag(D.sum(1)); return t, D, c
def bary(tn, cw, tp):   # interpolation matrix from CGL values (incl. t=1 node, index 0) to points tp
    w = cw.astype(float)*1.0; w = np.where(np.arange(len(tn)) % 2, -1.0, 1.0); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1.0; M = w[None, :]/d; M /= M.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); M[r] = 0.0; M[r, c_] = 1.0; return M
s_of = lambda t: Lmap*(1+t)/(1-t); t_of = lambda s: (s-Lmap)/(s+Lmap)
# ---------------- BS kernel (305, rows at arbitrary points xr, P1 source mesh xf) ----------------
xi = np.unique(np.concatenate([np.logspace(-4, -1.3, NXI//3), np.linspace(0.05, 3.0, NXI-NXI//3)])); wxi = np.gradient(xi)
def phi1(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = 1+v/2+v**2/6+v**3/24; v = u[~m]; o[~m] = np.expm1(v)/v; return o
def psi(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = .5+v/3+v**2/8+v**3/30; v = u[~m]; o[~m] = (np.exp(v)*(v-1)+1)/v**2; return o
def nl_rows(k, xr, xf):
    t = th(k); nr, nf = len(xr), len(xf); Sm = np.zeros((nr, nf), complex); ell = np.zeros(nr, complex)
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
        Sm += wq*(Q*xr)[:, None]*K*(P/xf)[None, :]; ell += wq*Q*Pr*(1j*t/(t*t+q*q))
    return Sm, ell
Mk = lambda k, xx: (0.0 if env('NLOFF', 0) else 1.0)*M1*abs(lamp(1))/abs(lamp(k))*(200.0/xx)**0.5
# ---------------- system on an n-point mapped Chebyshev grid ----------------
def system(n):
    t, Dt, cw = cgl(n); idx = np.arange(n, 0, -1)            # unknown nodes j = n..1  => s ascending, s[0] = 0 (trace)
    tt = t[idx]; s = s_of(tt); x = R0+s; W = (x/R0)**.25
    Ds = ((1-tt)**2/(2*Lmap))[:, None]*Dt[np.ix_(idx, idx)]  # d/ds on yt (yt(inf)=0 column dropped)
    gm = np.arange(0.0, S1+1e-9, H0).tolist(); h = H0
    while gm[-1] < SMAX: h *= GROW; gm.append(gm[-1]+h)
    sf = np.unique(np.concatenate([gm, s[s <= gm[-1]]])); xf = R0+sf; Wf = (xf/R0)**.25
    If = bary(t, cw, t_of(sf))[:, idx]                       # yt(nodes) -> yt(fine)
    blocks = {}
    for k in range(1, KC+1):
        Sm, ell = nl_rows(k, x, xf); C = Mk(k, x)/np.abs(ell)
        Nk = -W[:, None]*C[:, None]*((Sm/Wf[None, :])@If - np.diag(ell/W))   # yt-rows: W * N(y), y = yt/W
        blocks[k] = Nk
    return dict(n=n, t=t, cw=cw, idx=idx, s=s, x=x, W=W, Ds=Ds, xf=xf, If=If, NL=blocks)
def nlblk(G, k): return G['NL'][k] if k > 0 else np.conj(G['NL'][-k])
def lin(G, with_N=True, ks_=ks):   # linear operator on stacked yt (rows: trace row 0 per block)
    n = G['n']; x = G['x']; N = len(ks_)*n; A = np.zeros((N, N), complex)
    for b, k in enumerate(ks_):
        o = b*n
        if k == 0: B = x[:, None]*G['Ds'] + np.diag(MU0+0*x)                    # k=0 unweighted (Theorem A units): x y0' + mu0 y0
        else:
            B = G['Ds'] + np.diag(gam(k)-1/(4*x))
            if with_N and abs(k) <= KC: B = B - nlblk(G, k)
        A[o:o+n, o:o+n] = B; A[o, o:o+n] = 0; A[o, o] = 1.0
    return A
rowscale = lambda G, k: (np.sqrt(R0*G['x']) if k == 0 else G['W'])   # k=0: x*f0, f0=(R0/x)^{1/2}Q_0 (305 D_w x^{1/2}/W^2 structure)
Wk = lambda G, k: (np.ones(G['n']) if k == 0 else G['W'])
def quad(G, Y, kap0, ks_out=ks, lin_jac=False):
    """Q rows (yt units: W*Q(y) or W*x*Q_0) for output harmonics ks_out; if lin_jac also d/dY (core columns)."""
    n = G['n']; s = G['s']; y = {k: Y[b*n:(b+1)*n]/Wk(G, k) for b, k in enumerate(ks)}
    out = {}; J = {}
    for k in ks_out:
        acc = np.zeros(n, complex); sc = rowscale(G, k)
        for j in ks:
            l = k-j
            if l not in y: continue
            bt = beta(j, l, kap0)
            if bt == 0: continue
            ph = np.exp(1j*(th(j)+th(l)-th(k))*s)
            acc += bt*ph*y[j]*y[l]*sc
            if lin_jac: J[(k, l)] = J.get((k, l), 0) + 2*bt*ph*y[j]/Wk(G, l)*sc
        out[k] = acc
    return out, J
def F(G, Y, kap0, Ain=None, lam_=1.0):
    n = G['n']; Ain = lin(G) if Ain is None else Ain; r = Ain@Y; q, _ = quad(G, Y, kap0)
    for b, k in enumerate(ks):
        o = b*n; r[o+1:o+n] -= q[k][1:]; r[o] -= lam_*(A0 if k == 0 else aj(k))
    return r
def Jac(G, Y, kap0, Ain=None):
    n = G['n']; Jm = (lin(G) if Ain is None else Ain).copy(); _, J = quad(G, Y, kap0, lin_jac=True)
    pos = {k: b for b, k in enumerate(ks)}
    for (k, l), v in J.items():
        o, p = pos[k]*n, pos[l]*n; Jm[o+np.arange(1, n), p+np.arange(1, n)] -= v[1:]
    return Jm
# ---------------- build, calibrate kap0 (O16) ----------------
G = system(NC); n = NC; N = nk*n
print(f"[{time.time()-t0:.0f}s] grid n={n} (s_1={G['s'][1]:.3g}, s_max node={G['s'][-1]:.3g}), aux BS mesh {len(G['xf'])} pts, N={N}", flush=True)
os.environ['R0'] = str(R0); sys.path.insert(0, os.path.join(SCR, 'a289')); sys.path.insert(0, os.path.join(SCR, 'a283'))
_av = sys.argv; sys.argv = ['x']; import perron283 as P3; import perron289 as P9; sys.argv = _av
def mat305(cN):
    P = P3; P.Cl = P9.Cnew; Kmax = P.K; a = np.zeros(Kmax+70)
    for j in range(1, Kmax+1):
        a[j] = aj(j) if j <= max(max(amp), 7) else 0.0
    for kk in range(max(amp)+1, len(a)-1): a[kk] = CJ2*(P9.Cold(1)+P9.Cold(kk-1))*a[1]*a[kk-1]*P.Gw(P.gam(kk), kk*P.g1, 'e', 0.0, 0.0)
    af = lambda j: a[j] if j < len(a) else 0.0; cj = lambda j: CJ1 if j == 1 else CJ2
    M = np.zeros((Kmax+1, Kmax+1))
    for l in range(1, Kmax+1):
        if af(l) > 1e-300: M[0, l] = 2*cN*af(l)*P.Dw(float(l), 'p', 0.25)/P.Dw2
    for k in range(1, Kmax+1):
        M[k, 0] = (abs(P.lam(k))+P.Mn)*P.s_w*af(k)*P.Gw(P.gam(k), k*P.g1, 'p', 0.25, 0.0)
        for l in range(1, Kmax+1):
            v = 0.0
            if l != k: j = abs(k-l); v += cj(j)*(P.Cl(j)+P.Cl(l))*af(j)*P.Gw(P.gam(k), j*P.g1, 'p', .25, .25)
            j = k+l; v += cj(j)*(P.Cl(j)+P.Cl(l))*af(j)*P.Gw(P.gam(k), j*P.g1, 'p', .25, .25)
            M[k, l] = v
    P.Cl = P9.Cold; return M
Mfull = mat305(CN); L0S_305 = float(Mfull[0, 1:].sum())
# kap0: ||D_0^{-1} dQ_0/dy_S|| at the 305 trace street (a_l e^{-l g1 s}, all l<=KC) with kap0=1  ->  rescale to L0S_305
L0 = lin(G, ks_=[0]); D0i = np.linalg.inv(L0)
Ystreet = np.zeros(N, complex)
for b, k in enumerate(ks):
    if k: Ystreet[b*n:(b+1)*n] = aj(k)*np.exp(-abs(k)*g1*G['s'])*G['W']
_, J1 = quad(G, Ystreet, 1.0, ks_out=[0], lin_jac=True)
row0 = np.zeros(n)
for (k, l), v in J1.items(): row0 += np.abs(v)
row0[0] = 0; L0S_unit = float(np.max(np.abs(D0i)@row0))
kap0 = L0S_305/L0S_unit if L0S_unit > 0 else 0.0
print(f"[{time.time()-t0:.0f}s] O16 calibration: L0S(305, cN={CN}) = {L0S_305:.4g}  ->  kap0 = {kap0:.4g}", flush=True)
# ---------------- Newton ----------------
Lc = lin(G); Y = Ystreet.copy()*0.0
def newton(Y, lam_, maxit=40, tol=1e-12):
    h = []
    for it in range(maxit):
        r = F(G, Y, kap0, Lc, lam_); nr = float(np.max(np.abs(r))); J = Jac(G, Y, kap0, Lc); dY = np.linalg.solve(J, -r); a = 1.0
        while a > 1/64:                                   # backtracking on |F|_inf
            if float(np.max(np.abs(F(G, Y+a*dY, kap0, Lc, lam_)))) < (1-a/4)*nr or nr < 1e-12: break
            a /= 2
        Y = Y+a*dY; h.append((nr, float(a*np.max(np.abs(dY))), a))
        if h[-1][1] < tol*max(1, float(np.max(np.abs(Y)))): return Y, h, True
        if not np.isfinite(nr) or a <= 1/64: return Y, h, False
    return Y, h, False
# continuation in the trace scale lam (homotopy 0 -> 1); a failure marks a fold / loss of the decaying branch (IND)
lam_ok, dl, hist, cont = 0.0, 0.1, [], []
while lam_ok < 1.0 and dl > 1e-3:
    lt = min(1.0, lam_ok+dl); Yt, h, ok = newton(Y, lt)
    if ok:
        Jt = Jac(G, Yt, kap0, Lc); gi = float(np.max(np.sum(np.abs(np.linalg.inv(Jt)), axis=1)))
        cont.append((lt, len(h), gi)); print(f"   cont lam={lt:.4f}: Newton {len(h)} its, |F|->{h[-1][0]:.1e}, ||J^-1||={gi:.4g}", flush=True)
        Y, lam_ok, hist = Yt, lt, h; dl = min(dl*1.5, 0.25)
    else:
        print(f"   cont lam={lt:.4f}: Newton FAILED ({len(h)} its, last |F|={h[-1][0]:.2e}) -> halve step", flush=True); dl /= 2
print(f"   continuation reached lam = {lam_ok:.4f}" + ("" if lam_ok >= 1 else "  ** branch lost before the measured trace (fold?) **"), flush=True)
newton_ok = lam_ok >= 1.0
r = F(G, Y, kap0, Lc, lam_ok); J = Jac(G, Y, kap0, Lc); AN = np.linalg.inv(J); u = np.finfo(float).eps
res = dict(R0=R0, KC=KC, NC=NC, L=Lmap, SMAX=SMAX, AMPS=AMPS, amp={int(k): v for k, v in amp.items()}, g1=g1, cN=CN, mu0=MU0, A0=A0,
           kap0=kap0, L0S_305=L0S_305, newton=hist, continuation=cont, lam_reached=lam_ok, newton_converged=bool(newton_ok), F_final=float(np.max(np.abs(r))))
prof = {k: np.abs(Y[b*n:(b+1)*n]) for b, k in enumerate(ks)}
res['solution'] = {str(k): dict(sup_W_y=float(prof[k].max()), at_s=[float(v) for v in np.interp([0, 100, 300, 1000, 3000], G['s'], prof[k])]) for k in range(0, KC+1)}
print(f"[{time.time()-t0:.0f}s] solution sup|W y_k| k=0..{KC}: " + " ".join(f"{res['solution'][str(k)]['sup_W_y']:.3g}" for k in range(KC+1)), flush=True)
# ---------------- Theorem 305 constants ----------------
Xn = lambda M_: float(np.max(np.sum(np.abs(M_), axis=1)))            # X <- X operator norm (yt max norm)
gam_n = lambda m: m*u/(1-m*u)
# Z0 = ||I - A_N J_N||: float product + Higham bound |fl(AB)-AB| <= gam_N |A||B|  (rigorous for the ASSEMBLED J; J itself IND)
E0 = np.eye(N)-AN@J; Z0f = Xn(E0); Z0 = Z0f + gam_n(N+2)*Xn(np.abs(AN)@np.abs(J)) + gam_n(2)*1
if ARB and N <= 2500:
    try:
        import flint
        Ja = flint.acb_mat([[flint.acb(complex(v)) for v in row] for row in J]); Aa = flint.acb_mat([[flint.acb(complex(v)) for v in row] for row in AN])
        P = Aa*Ja; Z0arb = 0.0
        for i in range(N):
            sm = flint.arb(0)
            for j in range(N): sm += abs((1 if i == j else 0)-P[i, j])
            Z0arb = max(Z0arb, float(sm.upper()))
        res['Z0_arb'] = Z0arb; print(f"   Z0 arb (acb_mat) = {Z0arb:.3e}", flush=True)
    except Exception as ex: print("   ARB skipped:", ex)
Ld = lin(G, with_N=False); Ldi = np.linalg.inv(Ld)
mask = np.ones(N, bool); trc = [b*n for b in range(nk)]; mask[trc] = False; zt = lambda M_: M_[np.ix_(mask, mask)]
Ghat = Xn(zt(AN@Ld)); Ghat *= (1+gam_n(N+2)*Xn(zt(np.abs(AN)@np.abs(Ld)))/max(Ghat, 1e-300))
Gam = float(np.max(np.sum(np.abs(AN[:, trc]), axis=1)))
Gdiag = {k: Xn(zt(Ldi)[np.ix_(*(2*[np.arange(b*(n-1), (b+1)*(n-1))]))]) for b, k in enumerate(ks)}
T_n = Xn(zt(np.eye(N)-Ldi@J))
print(f"[{time.time()-t0:.0f}s] Z0={Z0:.2e} (float {Z0f:.1e})  Ghat=||(I-T)^-1||={Ghat:.4g}  Gamma={Gam:.4g}  ||T||={T_n:.4g}  Gdiag(k=0,1,2)="
      f"{Gdiag[0]:.3g},{Gdiag[1]:.3g},{Gdiag.get(2, 0):.3g}", flush=True)
# ---- 2n grid: Y (residual of interpolated Newton solution) and Z1proj (iterated) ----
G2 = system(2*n); n2 = 2*n; N2 = nk*n2
I12 = bary(G['t'], G['cw'], G2['t'][G2['idx']])[:, G['idx']]
Y2 = np.concatenate([I12@Y[b*n:(b+1)*n] for b in range(nk)])
L2 = lin(G2); F2 = F(G2, Y2, kap0, L2, lam_ok); J2 = Jac(G2, Y2, kap0, L2); Ld2 = lin(G2, with_N=False)
Ld2i = np.linalg.inv(Ld2); YK = float(np.max(np.abs(Ld2i@F2))); _yk = np.abs(Ld2i@F2); _im = int(np.argmax(_yk)); res['Y_K_argmax'] = dict(k=ks[_im//n2], s=float(G2['s'][_im % n2])); delta = float(np.max(np.abs(np.linalg.solve(J2, F2))))
print(f"[{time.time()-t0:.0f}s] 2n grid: |F2|_inf={np.max(np.abs(F2)):.3e}  Y_K=||D^-1 F||={YK:.3e}  Newton correction ||J^-1 F||={delta:.3e}  (Y_K max at k={res['Y_K_argmax']['k']}, s={res['Y_K_argmax']['s']:.3g})", flush=True)
mask2 = np.ones(N2, bool); mask2[[b*n2 for b in range(nk)]] = False
T2 = (np.eye(N2)-Ld2i@J2)[np.ix_(mask2, mask2)]
sub = np.arange(0, n2, 2)                                   # coarse CGL nodes are every other fine node
Pc = I12[:, :]@np.eye(n)                                    # n2 x n interpolation
P1 = np.zeros((n2, n2)); P1[:, sub] = Pc[:, :]; P1 = P1[1:, 1:]   # zero-trace block projector (fine -> coarse samples -> fine)
Pbig = np.kron(np.eye(nk), P1); IP = np.eye(N2-nk)-Pbig
TT = T2@T2; Z1a = Xn(IP@TT); Z1b = Xn(Pbig@T2@IP@T2); del TT
Z1proj = Ghat*(Z1a+Z1b); Z1first = Ghat*Xn(IP@T2)
del T2, Pbig, IP, Ld2i, J2, L2
print(f"[{time.time()-t0:.0f}s] Z1proj (iterated) = Ghat*({Z1a:.3e}+{Z1b:.3e}) = {Z1proj:.4g}   [first-order form would be {Z1first:.4g}]", flush=True)
# ---- Z1inf: BS truncation beyond SMAX (305 bound, IND) ----
def trunc(k):
    t = th(k); X = G['xf'][-1]; out = 0.0
    for xi_ in G['x'][G['x'] < X][::max(1, n//30)]:
        b2 = nu*xi_; tot = loc = 0.0
        for q, wq in zip(xi, wxi):
            Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*q*q/2)*(.5+b2*q*q/2); P = 2*np.sqrt(np.pi*b2)*np.exp(-b2*q*q)
            if k % 2 == 0: P = P*q*np.sqrt(b2); Q = Q*q*np.sqrt(b2)
            tot += wq*Q*P*.5*math.exp(-q*(X-xi_))*min(1/q, 2/abs(q-1j*t))*(xi_/X)*(R0/X)**.25; loc += wq*Q*P*abs(t)/(t*t+q*q)
        out = max(out, Mk(k, xi_)*tot/loc*(xi_/R0)**.25/gam(k))
    return out
tr = {k: trunc(k) for k in range(1, KC+1)}; Z1inf = Ghat*max(tr.values())
print(f"   Z1inf = Ghat*{max(tr.values()):.3e} = {Z1inf:.4g}  (per k {', '.join(f'{k}:{v:.1e}' for k, v in tr.items())})", flush=True)
# ---- tail (perron289 @ R0) and direct z12 with the SOLVED street ----
qT, cin, cout, qK, nTl, nKl, Gs = P9.uprime(Mfull, KC, True)
tt_ = list(range(KC+1, Mfull.shape[0])); MT = Mfull[np.ix_(tt_, tt_)]; wT, VT = np.linalg.eig(MT); iT = np.argmax(abs(wT))
vT = np.abs(VT[:, iT].real); vT /= vT.max(); vTl = lambda l: vT[abs(l)-KC-1] if KC < abs(l) <= Mfull.shape[0]-1 else 0.0
asol = lambda j: prof[j]/Wk(G, j) if abs(j) <= KC else aj(j)*np.exp(-abs(j)*g1*G['s'])
envT = np.zeros(N)
for b, k in enumerate(ks):
    acc = np.zeros(n)
    for l in list(range(KC+1, KC+12))+list(range(-KC-11, -KC)):
        j = k-l
        acc += 2*abs(beta(j, l, kap0))*asol(j)*vTl(l)*(np.sqrt(R0*G['x'])/G['W'] if k == 0 else 1)
    envT[b*n:(b+1)*n] = acc; envT[b*n] = 0
z12 = float(np.max(np.abs(AN)@envT))
ZK = Z0+Ghat*0+(Z1proj+Z1inf)   # Ghat already inside Z1proj, Z1inf
Mg = np.array([[ZK, (1+ZK)*z12], [cin+nTl, qT+nTl]]); w_, V_ = np.linalg.eig(Mg); i_ = np.argmax(abs(w_)); rr = float(abs(w_[i_]))
Mg0 = np.array([[Z0, (1+Z0)*z12], [cin+nTl, qT+nTl]]); r_noZ1 = float(max(abs(np.linalg.eigvals(Mg0))))
print(f"[{time.time()-t0:.0f}s] tail qT={qT:.3g} cin={cin:.3g} nT={nTl:.3g}; z12 direct={z12:.4g}; Z_K={ZK:.4g}; r={rr:.4g} (r without Z1 terms {r_noZ1:.4g})", flush=True)
# ---- Z2: core beta-rows x diagonal gains; tail perron283 rows (305) ----
z2c = max(Gdiag[k]*2*sum(abs(beta(j, k-j, kap0)) for j in ks if abs(k-j) <= KC)*(R0 if k == 0 else 1) for k in ks)   # row factors: W/W^2<=1, R0 (k=0)
qP, vP = P3.perron(Mfull); vP = np.maximum(np.abs(vP)/np.abs(vP[1:]).max(), 0.02); vP[1:KC+1] = 1.0; z = []
for k in range(1, 41):
    sm = 0.0
    for j in range(-40, 41):
        l = k-j
        if j == 0 or l == 0 or abs(l) > 40: continue
        sm += (CJ1 if abs(j) == 1 or abs(l) == 1 else CJ2)*(P3.Cl(abs(j))+P3.Cl(abs(l)))*vP[abs(j)]*vP[abs(l)]*P3.Gw(P3.gam(k), 0.0, 'p', .25, .5)/2
    z.append(sm/vP[k])
Z2T = max(z[KC:]); Z2 = max(z2c, Z2T)
# ---- Y: core (2n-grid residual) + tail-harmonic forcing |k| in (KC, 2KC] from the solved core ----
YT = 0.0; qt, _ = quad(G2, Y2, kap0, ks_out=[k for k in range(KC+1, 2*KC+1)])
ks_t = list(range(KC+1, 2*KC+1)); Ltail = lin(G2, with_N=False, ks_=ks_t); Lti = np.linalg.inv(Ltail)
qv = np.concatenate([np.r_[0, qt[k][1:]] for k in ks_t]); yt_ = np.abs(Lti@qv)
for b, k in enumerate(ks_t): YT = max(YT, float(yt_[b*n2:(b+1)*n2].max())/max(vTl(k), 1e-300))
# ---- radii polynomial ----
out = dict(Z0=Z0, Z0_float=Z0f, Ghat=Ghat, Gamma=Gam, T_norm=T_n, Gdiag={str(k): v for k, v in Gdiag.items()}, Z1proj=Z1proj, Z1proj_firstorder=Z1first,
           Z1inf=Z1inf, BS_trunc=tr, tail=dict(qT=qT, cin=cin, nT=nTl), z12=z12, Z_K=ZK, r=rr, r_without_Z1=r_noZ1,
           Z2_core=z2c, Z2_tail=Z2T, Z2=Z2, Y_K=YK, Y_T=YT, newton_correction_2n=delta)
if rr < 1:
    v = np.abs(V_[:, i_].real); v /= v.max(); wK, wT_ = v[0], v[1]
    Bh = max(Ghat*(1+ZK)/wK, 1/wT_)/(1-rr); Yw = max(YK/wK, YT/wT_)
    disc = 1-4*Bh*Bh*Z2*Yw; rho = (1-math.sqrt(disc))/(2*Bh*Z2) if disc > 0 else float('nan')
    discB = 1-4*Bh*Z2*max(delta, YT); rhoB = (1-math.sqrt(discB))/(2*Bh*Z2) if discB > 0 else float('nan')
    out.update(w=[wK, wT_], Bhat=Bh, Y_w=Yw, radii_disc=disc, rho_minus=rho, Y_threshold=1/(4*Bh*Bh*Z2),
               radiiB_disc=discB, rhoB=rhoB, Y_thresholdB=1/(4*Bh*Z2))
    verdict = 'CLOSES (IND)' if disc > 0 else 'FAILS (IND)'
    verdictB = 'CLOSES (IND)' if discB > 0 else 'FAILS (IND)'
else:
    Bh = float('inf'); verdict = verdictB = 'FAILS: linear small gain r >= 1 (IND)'; out.update(Bhat=Bh)
out.update(verdict=verdict, verdict_B=verdictB); res.update(out)
print(f"   Z2 = max(core {z2c:.4g}, tail {Z2T:.4g}) = {Z2:.4g};  Y_K = {YK:.3e}, Y_T = {YT:.3e};  Bhat = {Bh:.4g}")
if rr < 1:
    print(f"   RADII (A, diag-propagated Y, p(rho)=Bh Z2 rho^2 - rho + Bh Y_w): Y_w={out['Y_w']:.3e} vs threshold {out['Y_threshold']:.3e}"
          f"  disc={out['radii_disc']:.4g}  rho-={out['rho_minus']:.3g}  => {verdict}")
    print(f"   RADII (B, full-inverse correction as Y: p=Bh Z2 rho^2 - rho + Y): Y={max(delta, YT):.3e} vs {out['Y_thresholdB']:.3e}  => {verdictB}")
print(f"   VERDICT: {verdict}   [B: {verdictB}]   r={rr:.4g}")
OUT = env('OUT', os.path.join(HERE, f"street312_K{KC}_n{NC}_{AMPS}_A{amp[1]:.3g}_cN{CN}.json"))
json.dump(res, open(OUT, 'w'), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
print(f"[{time.time()-t0:.0f}s] wrote {OUT}")
