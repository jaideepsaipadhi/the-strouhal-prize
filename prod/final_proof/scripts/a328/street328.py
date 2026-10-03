"""328 (from 325): exact unrescaled Hermite triple products (TNORM=global), exact OU damping, optional top-mode closure (CLOSE).
325 (from 319): PER-MODE Biot-Savart coupling.  The eta-modes are the orthonormal Hermite functions psi_m(eta/sqrt2)-family
of the Oseen profile e^{-eta^2/4}; FT[psi_m] = (-i)^m psi_m, so in the model's transverse-Fourier BS representation a mode-a source
carries P_a(q) = P_base(q) * (-i)^(a-c) h_a(z)/h_c(z), z = sqrt(2 nu x) q, h_m = H_m/sqrt(2^m m!) (c = class base mode), and a mode-m
row is tested with Q_m = Q_base * i^(m-c) h_m(z_r)/h_c(z_r), z_r = sqrt(nu x) q (Q_base ~ e^{-z_r^2/2}: Hermite test at its own width).  The BS block per k is now an (n_eta x n_eta) block matrix
N_k^{(m,a)} (cross-mode for m != a, same parity class), local subtraction ell^{(m,a)} likewise; C_k normalised by the base |ell_cc|,
so n_eta = 1 is street319/312 exactly.  MODEBLIND=1 restores the 319 closure.
--- 319 header ---
319: fold study for the 312 street model.  (1) eta-resolved couplings: n_eta Hermite modes per harmonic (parity class of k),
signed Hermite triple products of the divergence-form transport  T_{m;ab} = -int psi_m' psi_a psi_b deta,  normalised so that
n_eta = 1 reproduces street312 EXACTLY (beta^{m;ab}_{jl} = beta_{jl} T_{m;ab}/T_{m0;a0 b0}); mode m gets the extra OU decay
(m-m0)/(2x).  (2) INNER=1: the Biot-Savart sources on x' in [R0-LIN, R0) are added as a KNOWN forcing (model profile
y_k(x') = lam*a_k*exp(k*g1*(R0-x')), lowest mode, i.e. the trace street continued upstream) instead of being cut at R0.
Continuation in lam (traces scaled; A1 = lam*A1_target) to the fold; at lam = 1 an indicative NK check (no Z1, no tail).
Everything float => IND; all couplings MODEL.  The BS block is applied mode-blind (same N_k to every eta mode; MODEL).
env: KC NC NETA INNER LIN A1 AMPS CN NO0 QOFF SMAX H0 S1 GROW NXI DIAG(1: s=0 residual diagnostic only) OUT"""
import os, sys, json, math, time, numpy as np
t0 = time.time(); env = lambda k, d: type(d)(os.environ.get(k, d))
nu = 2/65; Om = 0.45660; R0 = env('R0', 300.0); KC = env('KC', 4); NC = env('NC', 48); NETA = env('NETA', 1)
Lmap = 300.0; SMAX = env('SMAX', 20000.0); H0 = env('H0', 2.0); S1 = env('S1', 600.0); GROW = env('GROW', 1.03); NXI = env('NXI', 80)
g1 = 4.75e-3; CJ1, CJ2, CN = 0.43, 0.15, env('CN', 0.146); MU0 = 1.0; A1 = env('A1', 0.4975); AMPS = env('AMPS', 'trace')
INNER = env('INNER', 0); MODEBLIND = env('MODEBLIND', 0); LIN = env('LIN', 280.0); QOFF = env('QOFF', 0); NO0 = env('NO0', 0); DIAG = env('DIAG', 0)
s_w, eps, M1 = 0.10, 0.155, 1.625e-2; Mn = M1/eps
amp = {1: A1, 2: 8.1e-3*math.exp(-(R0-200)*2*g1), 3: 2.1e-3*math.exp(-(R0-200)*3*g1)}
if AMPS == 'dns':
    cd = [4.3, 3.4, 0.43, 0.31, 0.063, 0.026, 0.010, 0.0047]; amp = {j: A1*cd[j]/cd[1] for j in range(1, 8)}
lamp = lambda k: (1-np.sqrt(1+4j*nu*abs(k)*Om))/(2*nu)
th = lambda k: 0.0 if k == 0 else (lamp(k).imag if k > 0 else -lamp(k).imag)
gam = lambda k: g1 if abs(k) == 1 else -lamp(k).real
Cb = (math.pi/0.125)**0.25/math.sqrt(2); pre = Cb/math.sqrt(R0); deta = 0.71/math.sqrt(nu*R0)
def Lam(l):
    L = lamp(l); c = abs(1-eps-2*nu*L); Ml = M1*abs(lamp(1))/abs(L); return abs(L)*(1+eps/c)+Ml/c+2.0*gam(l)
Cold = lambda j: pre*(abs(lamp(j))+deta); Cnew = lambda l: pre*(Lam(l)+deta); cJ = lambda j: CJ1 if abs(j) == 1 else CJ2
def aj(j):
    j = abs(j)
    if j in amp: return amp[j]
    m0 = max(amp); a = amp[m0]
    for m in range(m0+1, j+1): a = CJ2*(Cold(1)+Cold(m-1))*amp[1]*a/(m*g1+(-lamp(m).real))
    return a
sig = lambda k: (abs(lamp(k))+Mn*abs(lamp(1))/abs(lamp(k)))*s_w*1.25
def beta(j, l, kap0):                       # street312's n_eta = 1 coefficient, verbatim
    if QOFF: return 0.0
    if NO0 and (j == 0 or l == 0 or j == -l): return 0.0
    if j == 0 and l == 0: return 0.0
    if j == 0: return -sig(l)/2
    if l == 0: return -sig(j)/2
    if j == -l: return -kap0*CN/2*(cJ(j)*(Cold(abs(j))+Cnew(abs(j))))/(cJ(1)*(Cold(1)+Cnew(1)))
    return -0.25*(cJ(j)*(Cold(abs(j))+Cnew(abs(l)))+cJ(l)*(Cold(abs(l))+Cnew(abs(j))))
# ---------------- Hermite structure ----------------
# 328: EXACT Hermite triple products.  psi_m' = sqrt(m/2) psi_{m-1} - sqrt((m+1)/2) psi_{m+1} (analytic), and the triple integrals
# I_{abc} = int psi_a psi_b psi_c are polynomial x e^{-3 e^2/2}: Gauss-Hermite with NGH nodes after e = t*sqrt(2/3) is EXACT (deg < 2 NGH).
# arb check: arbcheck328.py.  T_{m;ab} = -int psi_m' psi_a psi_b.
def herm_exact(M):
    NGH = 3*M+8; tq, wq = np.polynomial.hermite.hermgauss(NGH); e = tq*np.sqrt(2/3); w = wq*np.sqrt(2/3)
    H = np.zeros((M+1, NGH)); H[0] = np.pi**-.25*np.ones(NGH)       # e^{-e^2/2} factors pulled into the weight
    if M > 0: H[1] = np.sqrt(2)*e*H[0]
    for m in range(2, M+1): H[m] = np.sqrt(2/m)*e*H[m-1]-np.sqrt((m-1)/m)*H[m-2]
    I3 = np.einsum('ae,be,ce,e->abc', H, H, H, w)
    T = np.zeros((M, M, M))
    for m in range(M):
        T[m] = -(np.sqrt(m/2)*I3[m-1, :M, :M] if m > 0 else 0)+np.sqrt((m+1)/2)*I3[m+1, :M, :M]
    return T
MM = 2*NETA+2; T3 = herm_exact(MM)
TNORM = env('TNORM', 'global')   # 'class' = 325 per-class renormalisation (with exact T); 'global' = ONE physical constant (T_{0;01})
CLOSE = env('CLOSE', 'none')     # top-mode closure: 'none' (plain Galerkin truncation) | 'drop' (no quadratic forcing of the top mode)
cls = lambda k: 0 if abs(k) % 2 else 1                     # odd k: even eta-modes; even k (and the k=0 scalar): odd modes
modes = lambda k: [cls(k)] if k == 0 else [cls(k)+2*i for i in range(NETA)]
ks = list(range(-KC, KC+1)); blocks = [(k, m) for k in ks for m in modes(k)]; nb = len(blocks); bpos = {b: i for i, b in enumerate(blocks)}
def bcoef(k, m, j, a, l, b, kap0):
    bt = beta(j, l, kap0)
    if bt == 0: return 0.0
    if CLOSE == 'drop' and NETA > 1 and k != 0 and m == modes(k)[-1]: return 0.0
    lo = (cls(k), cls(j), cls(l)); ref = T3[lo]
    if TNORM == 'global312' and k != 0 and j != 0 and l != 0 and (m, a, b) == lo and abs(ref) < 1e-3*np.abs(T3).max(): return bt   # keep 312's (1;11) value
    if TNORM in ('signonly', 'magonly') and k != 0 and j != 0 and l != 0 and abs(ref) > 1e-3*np.abs(T3).max():   # n_eta=1 attribution tests
        g = T3[m, a, b]/T3[0, 0, 1]; c_ = T3[m, a, b]/ref
        return bt*(np.sign(g)*abs(c_) if TNORM == 'signonly' else np.sign(c_)*abs(g))
    if TNORM in ('global', 'global312') and k != 0 and j != 0 and l != 0:
        return bt*T3[m, a, b]/T3[0, 0, 1]          # physical: beta_jl / T_{0;01} is the one transport constant; T exact
    if abs(ref) < 1e-3*np.abs(T3).max():   # 325/319 per-class rule (also used for the k=0 mean-flow rows/columns, which are not Hermite profiles)
        if (m, a, b) == lo: return bt
        ref = max(T3[np.ix_(*[[c, c+2] for c in lo])].ravel(), key=abs)
    return bt*T3[m, a, b]/ref
print(f"[328] TNORM={TNORM} CLOSE={CLOSE} MODEBLIND={MODEBLIND} KC={KC} NC={NC} NETA={NETA} INNER={INNER} LIN={LIN} amps={AMPS} A1={A1} cN={CN} blocks={nb}", flush=True)
# ---------------- Chebyshev + BS (street312 code) ----------------
def cgl(n):
    j = np.arange(n+1); t = np.cos(np.pi*j/n); c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j
    T = t[:, None]-t[None, :]; D = (c[:, None]/c[None, :])/(T+np.eye(n+1)); D -= np.diag(D.sum(1)); return t, D, c
def bary(tn, tp):
    w = np.where(np.arange(len(tn)) % 2, -1.0, 1.0); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1.0; M = w[None, :]/d; M /= M.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); M[r] = 0.0; M[r, c_] = 1.0; return M
s_of = lambda t: Lmap*(1+t)/(1-t); t_of = lambda s: (s-Lmap)/(s+Lmap)
xi = np.unique(np.concatenate([np.logspace(-4, -1.3, NXI//3), np.linspace(0.05, 3.0, NXI-NXI//3)])); wxi = np.gradient(xi)
def phi1(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = 1+v/2+v**2/6+v**3/24; v = u[~m]; o[~m] = np.expm1(v)/v; return o
def psi(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = .5+v/3+v**2/8+v**3/30; v = u[~m]; o[~m] = (np.exp(v)*(v-1)+1)/v**2; return o
def hrat(m, c, z):      # h_m(z)/h_c(z), polynomial (c in {0,1}); h_m = H_m/sqrt(2^m m!) via the orthonormal recursion
    h0 = np.ones_like(z); h1 = np.sqrt(2)*z; hs = [h0, h1]
    for j in range(2, m+1): hs.append(np.sqrt(2/j)*z*hs[j-1]-np.sqrt((j-1)/j)*hs[j-2])
    if c == 0: return hs[m]
    # divide the odd polynomial by h1 = sqrt2 z analytically: build coefficients
    co = [np.array([1.0]), np.array([0, np.sqrt(2)])]
    for j in range(2, m+1):
        a = np.zeros(j+1); a[1:] += np.sqrt(2/j)*co[j-1]; a[:j-1] += -np.sqrt((j-1)/j)*co[j-2]; co.append(a)
    q = co[m][1:]/np.sqrt(2); return np.polyval(q[::-1], z)
def nl_rows(k, xr, xf):
    t = th(k); nr, nf = len(xr), len(xf); ms = modes(k); c0 = cls(k); ME = len(ms)
    Sm = np.zeros((ME, ME, nr, nf), complex); ell = np.zeros((ME, ME, nr), complex)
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
        zr, zf, zl = np.sqrt(b2r)*q, np.sqrt(2*b2f)*q, np.sqrt(2*b2r)*q   # test Q ~ e^{-z_r^2/2}: z_r = sqrt(nu x) q; sources P ~ e^{-z^2/2}: z = sqrt(2 nu x') q
        hr = [(1j)**(m-c0)*hrat(m, c0, zr) for m in ms]; hf = [(-1j)**(a-c0)*hrat(a, c0, zf) for a in ms]
        for i_ in range(ME):
            for j_ in range(ME):
                if MODEBLIND and i_ != j_: continue
                wr = Q*xr*(1 if MODEBLIND else hr[i_]); wf = P/xf*(1 if MODEBLIND else hf[j_])
                Sm[i_, j_] += wq*wr[:, None]*K*wf[None, :]
                ell[i_, j_] += wq*Q*Pr*(1 if MODEBLIND else hr[i_]*(-1j)**(ms[j_]-c0)*hrat(ms[j_], c0, zl))*(1j*t/(t*t+q*q))
    return Sm, ell
Mk = lambda k, xx: M1*abs(lamp(1))/abs(lamp(k))*(200.0/xx)**0.5
def system(n):
    t, Dt, _ = cgl(n); idx = np.arange(n, 0, -1); tt = t[idx]; s = s_of(tt); x = R0+s; W = (x/R0)**.25
    Ds = ((1-tt)**2/(2*Lmap))[:, None]*Dt[np.ix_(idx, idx)]
    gm = np.arange(0.0, S1+1e-9, H0).tolist(); h = H0
    while gm[-1] < SMAX: h *= GROW; gm.append(gm[-1]+h)
    sf = np.unique(np.concatenate([gm, s[s <= gm[-1]]])); xf = R0+sf; Wf = (xf/R0)**.25
    If = bary(t, t_of(sf))[:, idx]
    sin_ = -np.arange(H0, LIN+1e-9, H0)[::-1] if INNER else np.zeros(0)       # inner nodes x' = R0+s', s' < 0
    xall = np.concatenate([R0+sin_, xf]); ni = len(sin_)
    NL, FIN = {}, {}
    for k in range(1, KC+1):
        Sm, ell = nl_rows(k, x, xall); C = Mk(k, x)/np.abs(ell[0, 0]); ME = Sm.shape[0]
        NL[k] = {(i_, j_): -W[:, None]*C[:, None]*((Sm[i_, j_][:, ni:]/Wf[None, :])@If - np.diag(ell[i_, j_]/W))
                 for i_ in range(ME) for j_ in range(ME) if np.abs(Sm[i_, j_]).max() > 0}
        yin = aj(k)*np.exp(-abs(k)*g1*sin_)          # model profile upstream (base mode source)
        FIN[k] = {i_: (W*C*(Sm[i_, 0][:, :ni]@yin) if ni else np.zeros(n, complex)) for i_ in range(ME)}
    return dict(n=n, t=t, idx=idx, s=s, x=x, W=W, Ds=Ds, NL=NL, FIN=FIN)
nlblk = lambda G, k, i_, j_: (G['NL'][k].get((i_, j_)) if k > 0 else (None if G['NL'][-k].get((i_, j_)) is None else np.conj(G['NL'][-k][(i_, j_)])))
finv = lambda G, k, i_=0: G['FIN'][k][i_] if k > 0 else np.conj(G['FIN'][-k][i_])
Wk = lambda G, k: np.ones(G['n']) if k == 0 else G['W']
rowscale = lambda G, k: np.sqrt(R0*G['x']) if k == 0 else G['W']
def lin(G, with_N=True):
    n = G['n']; x = G['x']; N = nb*n; A = np.zeros((N, N), complex)
    for b, (k, m) in enumerate(blocks):
        o = b*n
        if k == 0: B = x[:, None]*G['Ds']+np.diag(MU0+0*x)
        else:
            B = G['Ds']+np.diag(gam(k)-1/(4*x)+(m-cls(k))/(2*x))
            if with_N:
                i_ = modes(k).index(m)
                for j_, a in enumerate(modes(k)):
                    Nb = nlblk(G, k, i_, j_)
                    if Nb is None: continue
                    if j_ == i_: B = B-Nb
                    else: p_ = bpos[(k, a)]*n; A[o:o+n, p_:p_+n] -= Nb
        A[o:o+n, o:o+n] = B; A[o, :] = 0; A[o, o] = 1.0
    return A
def build_quad(kap0):
    terms = {}   # (k,m) -> list of (j,a,l,b,coef)
    for (k, m) in blocks:
        L = []
        for (j, a) in blocks:
            l = k-j
            if abs(l) > KC: continue
            for b in modes(l):
                c = bcoef(k, m, j, a, l, b, kap0)
                if c != 0: L.append((j, a, l, b, c))
        terms[(k, m)] = L
    return terms
def quad(G, Y, terms, jac=False):
    n = G['n']; s = G['s']; y = {blk: Y[i*n:(i+1)*n]/Wk(G, blk[0]) for i, blk in enumerate(blocks)}; out = {}; J = {}
    for (k, m), L in terms.items():
        acc = np.zeros(n, complex); sc = rowscale(G, k)
        for (j, a, l, b, c) in L:
            ph = np.exp(1j*(th(j)+th(l)-th(k))*s); acc += c*ph*y[(j, a)]*y[(l, b)]*sc
            if jac: J[((k, m), (l, b))] = J.get(((k, m), (l, b)), 0)+2*c*ph*y[(j, a)]/Wk(G, l)*sc
        out[(k, m)] = acc
    return out, J
def F(G, Y, terms, A, lam_):
    n = G['n']; r = A@Y; q, _ = quad(G, Y, terms)
    for i, (k, m) in enumerate(blocks):
        o = i*n; r[o+1:o+n] -= q[(k, m)][1:]
        if k: r[o+1:o+n] += lam_*finv(G, k, modes(k).index(m))[1:]
        if k and m == cls(k): r[o] -= lam_*aj(k)
    return r
def Jac(G, Y, terms, A):
    n = G['n']; Jm = A.copy(); _, J = quad(G, Y, terms, jac=True)
    for (bo, bi), v in J.items():
        o, p = bpos[bo]*n, bpos[bi]*n; Jm[o+np.arange(1, n), p+np.arange(1, n)] -= v[1:]
    return Jm
# ---------------- s = 0 diagnostic (312 §3 setting: Q off) ----------------
if DIAG:
    QOFF = 1; G = system(NC); G2 = system(2*NC); n, n2 = NC, 2*NC; terms = build_quad(0.0)
    Y = np.linalg.solve(lin(G), -F(G, np.zeros(nb*n, complex), terms, np.zeros((nb*n, nb*n)), 1.0))
    I12 = bary(G['t'], G2['t'][G2['idx']])[:, G['idx']]; Y2 = np.concatenate([I12@Y[i*n:(i+1)*n] for i in range(nb)])
    L2 = lin(G2); r2 = np.abs(np.linalg.solve(lin(G2, False), F(G2, Y2, terms, L2, 1.0))); s2 = G2['s']
    rr = {'s<5': 0, '20<s<400': 0, 's>400': 0}
    for i in range(nb):
        v = r2[i*n2:(i+1)*n2]; rr['s<5'] = max(rr['s<5'], float(v[s2 < 5].max())); rr['20<s<400'] = max(rr['20<s<400'], float(v[(s2 > 20) & (s2 < 400)].max())); rr['s>400'] = max(rr['s>400'], float(v[s2 > 400].max()))
    print(f"   DIAG n={n} INNER={INNER}: diag-propagated 2n residual {rr}", flush=True)
    json.dump(dict(n=n, INNER=INNER, KC=KC, resid=rr), open(env('OUT', f'diag319_n{n}_in{INNER}.json'), 'w')); sys.exit()
# ---------------- build, kap0 calibration (identical to 312 for the lowest modes) ----------------
sys.path.insert(0, '../a289'); sys.path.insert(0, '../a283'); os.environ['R0'] = str(R0)
_av = sys.argv; sys.argv = ['x']; import perron283 as P3; import perron289 as P9; sys.argv = _av
def L0S305(cN):
    P = P3; P.Cl = P9.Cnew; Kmax = P.K; a = np.zeros(Kmax+70)
    for j in range(1, Kmax+1): a[j] = aj(j) if j <= max(max(amp), 7) else 0.0
    for kk in range(max(amp)+1, len(a)-1): a[kk] = CJ2*(P9.Cold(1)+P9.Cold(kk-1))*a[1]*a[kk-1]*P.Gw(P.gam(kk), kk*P.g1, 'e', 0.0, 0.0)
    v = sum(2*cN*a[l]*P.Dw(float(l), 'p', 0.25)/P.Dw2 for l in range(1, Kmax+1) if a[l] > 1e-300); P.Cl = P9.Cold; return v
G = system(NC); n = NC; N = nb*n
print(f"[{time.time()-t0:.0f}s] N={N}", flush=True)
i0 = bpos[(0, cls(0))]; L0 = lin(G)[i0*n:(i0+1)*n, i0*n:(i0+1)*n]; D0i = np.linalg.inv(L0)
Ystreet = np.zeros(N, complex)
for i, (k, m) in enumerate(blocks):
    if k and m == cls(k): Ystreet[i*n:(i+1)*n] = aj(k)*np.exp(-abs(k)*g1*G['s'])*G['W']
_, J1 = quad(G, Ystreet, {(0, cls(0)): build_quad(1.0)[(0, cls(0))]}, jac=True)
row0 = np.zeros(n)
for (bo, bi), v in J1.items():
    if bi[1] == cls(bi[0]): row0 += np.abs(v)   # like-for-like with 305's L0S: street (lowest-mode) columns only
row0[0] = 0; Lu = float(np.max(np.abs(D0i)@row0)); kap0 = L0S305(CN)/Lu if Lu > 0 and not NO0 else 0.0
terms = build_quad(kap0); print(f"[{time.time()-t0:.0f}s] kap0={kap0:.4g}  quad terms={sum(len(v) for v in terms.values())}", flush=True)
Lc = lin(G); Y = np.zeros(N, complex)
def newton(Y, lam_, maxit=30, tol=1e-11):
    h = []
    for it in range(maxit):
        r = F(G, Y, terms, Lc, lam_); nr = float(np.max(np.abs(r))); n2_ = float(np.linalg.norm(r)); dY = np.linalg.solve(Jac(G, Y, terms, Lc), -r); a = 1.0
        while a > 1/64:   # 2-norm merit (sup-norm merit stalled on single rows)
            if float(np.linalg.norm(F(G, Y+a*dY, terms, Lc, lam_))) < (1-a/4)*n2_ or nr < 1e-12: break
            a /= 2
        Y = Y+a*dY; h.append(nr)
        if a*np.max(np.abs(dY)) < tol*max(1, float(np.max(np.abs(Y)))): return Y, h, True
        if not np.isfinite(nr) or a <= 1/64: return Y, h, bool(np.isfinite(nr) and nr < FTOL)   # stagnation at the roundoff floor = converged
    return Y, h, False
# 328: PSEUDO-ARCLENGTH continuation (Keller bordering, real lam, complex Y).  325's natural-parameter loop could step OVER a
# turning point onto another branch (n 48, n_eta 1: smin 2.6e-5 at lam 0.5188, then 5.4e-4 at 0.5469 -> "fold" 0.2950 reported).
# Here the fold is the first maximum of lam along the arc (quadratic fit), and ||J^-1|| at A1 = 0.2228 is taken on the arc before it.
import scipy.linalg as sla
LMAX = env('LMAX', 1.0); LT = env('LT', 0.2228/0.4975); DS = env('DS', 0.05); NSTEP = env('NSTEP', 400)
def solve_lu(Y, lam_):
    lu = sla.lu_factor(Jac(G, Y, terms, Lc)); return lu
dFl = lambda Y: F(G, Y, terms, Lc, 1.0)-F(G, Y, terms, Lc, 0.0)
def corr(Y, lam_, tY, tl, Y0, l0, ds):
    for it in range(12):
        r = F(G, Y, terms, Lc, lam_); g = float(np.real(np.vdot(tY, Y-Y0)))+tl*(lam_-l0)-ds
        lu = solve_lu(Y, lam_); a = sla.lu_solve(lu, -r); b = sla.lu_solve(lu, -dFl(Y))
        dl_ = (-g-float(np.real(np.vdot(tY, a))))/(float(np.real(np.vdot(tY, b)))+tl); dY = a+dl_*b
        Y = Y+dY; lam_ = lam_+dl_
        if np.max(np.abs(dY)) < 1e-11*max(1, float(np.max(np.abs(Y)))) and abs(dl_) < 1e-12: return Y, lam_, True, it+1, lu
    return Y, lam_, float(np.max(np.abs(F(G, Y, terms, Lc, lam_)))) < 1e-9, 12, lu
def tangent(Y, lu, tY_old=None, tl_old=1.0):
    b = sla.lu_solve(lu, -dFl(Y)); nrm = math.sqrt(float(np.real(np.vdot(b, b)))+1); tY, tl = b/nrm, 1/nrm
    if tY_old is not None and float(np.real(np.vdot(tY_old, tY)))+tl_old*tl < 0: tY, tl = -tY, -tl
    return tY, tl
lam_ok = 0.0; lu = solve_lu(Y, 0.0); tY, tl = tangent(Y, lu); cont = []; atLT = None; ds = DS; fold = None; hist = [(0.0, Y)]
for step in range(NSTEP):
    Yp, lp = Y+ds*tY, lam_ok+ds*tl
    Yn, ln, ok, its, lun = corr(Yp, lp, tY, tl, Y, lam_ok, ds)
    if not ok or abs(ln-lam_ok) > 0.08:
        ds /= 2; print(f"   step {step}: corrector failed, ds -> {ds:.2e}", flush=True)
        if ds < 1e-6: break
        continue
    tYn, tln = tangent(Yn, lun, tY, tl)
    cont.append((ln, its, ds, tln)); print(f"   s{step}: lam={ln:.5f} (A1={ln*A1:.5f}) its={its} ds={ds:.3g} dlam/ds={tln:+.3e}", flush=True)
    if lam_ok < LT <= ln and atLT is None:     # natural-parameter Newton onto lam = LT from the bracketing arc point (same branch)
        Yl = Y+(LT-lam_ok)/(ln-lam_ok)*(Yn-Y)
        for it in range(20):
            r = F(G, Yl, terms, Lc, LT); Jm = Jac(G, Yl, terms, Lc); dY = np.linalg.solve(Jm, -r); Yl = Yl+dY
            if np.max(np.abs(dY)) < 1e-12*max(1, float(np.max(np.abs(Yl)))): break
        Jm = Jac(G, Yl, terms, Lc); Ji = np.linalg.inv(Jm); gi = float(np.max(np.sum(np.abs(Ji), axis=1)))
        atLT = dict(Jinv=gi, resid=float(np.max(np.abs(F(G, Yl, terms, Lc, LT)))), jump=float(np.max(np.abs(Yl-Yn)))); del Ji
        print(f"   == at A1=0.2228 (lam {LT:.5f}): ||J^-1||_inf = {gi:.4g}  |F|={atLT['resid']:.1e}", flush=True)
    hist.append((ln, Yn))
    if tl > 0 and tln <= 0:                      # turning point bracketed: quadratic fit through the last three lam values in arclength
        ls = [h_[0] for h_ in hist[-3:]]
        if len(ls) == 3:
            a2 = ls[0]-2*ls[1]+ls[2]; lstar = ls[1]-(ls[2]-ls[0])**2/(8*a2) if a2 < 0 else max(ls)
        else: lstar = max(ls)
        fold = lstar; Y, lam_ok, tY, tl = Yn, ln, tYn, tln; print(f"   TURNING POINT: lam* = {lstar:.5f}  A1* = {lstar*A1:.5f}", flush=True); break
    Y, lam_ok, tY, tl, lu = Yn, ln, tYn, tln, lun
    ds = min(ds*(1.4 if its <= 4 else 0.7), 0.2)
    if lam_ok >= LMAX: break
lam_fold = fold if fold is not None else lam_ok
print(f"[{time.time()-t0:.0f}s] " + (f"FOLD at A1*={lam_fold*A1:.5f}" if fold is not None else f"no fold up to lam={lam_ok:.4f} (A1={lam_ok*A1:.4f})"), flush=True)
Jf = Jac(G, Y, terms, Lc); luf = sla.lu_factor(Jf); v = np.random.default_rng(0).standard_normal(N)+0j
for _ in range(6): v = sla.lu_solve(luf, v); v /= np.linalg.norm(v)
sv = [float(np.linalg.norm(Jf@v)), float(np.linalg.norm(Jf, 2) if N < 2000 else np.nan)]; vnull = np.abs(v)
nullw = {f"{k},{m}": float(np.linalg.norm(vnull[i*n:(i+1)*n])) for i, (k, m) in enumerate(blocks)}
print(f"   at lam={lam_ok:.4f}: |J v_null|={sv[0]:.3e} (||J||_2 {sv[1]:.3e}); null vector weight by block: " + ", ".join(f"{b}:{w:.2f}" for b, w in nullw.items() if w > 0.05), flush=True)
res = dict(TNORM=TNORM, CLOSE=CLOSE, at_A1_02228=atLT, smin_invit=float(sv[0]), null_blocks=nullw, KC=KC, NC=NC, NETA=NETA, INNER=INNER, AMPS=AMPS, A1=A1, cN=CN, NO0=NO0, kap0=kap0, A1_fold=(fold*A1 if fold is not None else None), lam_reached=lam_ok, A1_reached=lam_ok*A1,
           reached=fold is None, continuation=cont, sup_modes={f"{k},{m}": float(np.abs(Y[i*n:(i+1)*n]).max()) for i, (k, m) in enumerate(blocks) if k >= 0})
if fold is None and lam_ok >= LMAX and env('NK', 0):   # indicative NK (no Z1, no tail): Ghat, Y_K on 2n grid, Z2 core, corrected threshold 1/(4 B^2 Z2)
    J = Jac(G, Y, terms, Lc); AN = np.linalg.inv(J); Ld = lin(G, False); mask = np.ones(N, bool); mask[[i*n for i in range(nb)]] = False
    Xn = lambda M_: float(np.max(np.sum(np.abs(M_), axis=1))); Ghat = Xn((AN@Ld)[np.ix_(mask, mask)])
    Ldi = np.linalg.inv(Ld); Gd = {blk: Xn(Ldi[i*n+1:(i+1)*n, i*n+1:(i+1)*n]) for i, blk in enumerate(blocks)}
    z2 = max(Gd[(k, m)]*2*sum(abs(c) for (_, _, _, _, c) in terms[(k, m)])*(R0 if k == 0 else 1) for (k, m) in blocks)
    G2 = system(2*n); n2 = 2*n; I12 = bary(G['t'], G2['t'][G2['idx']])[:, G['idx']]
    Y2 = np.concatenate([I12@Y[i*n:(i+1)*n] for i in range(nb)]); F2 = F(G2, Y2, terms, lin(G2), 1.0)
    YK = float(np.max(np.abs(np.linalg.solve(lin(G2, False), F2)))); s2 = G2['s']; ra = np.abs(np.linalg.solve(lin(G2, False), F2))
    Ys5 = max(float(ra[i*n2:(i+1)*n2][s2 < 5].max()) for i in range(nb))
    thr = 1/(4*Ghat**2*z2)
    res.update(Ghat=Ghat, Z2_core=z2, Y_K=YK, Y_K_s_lt5=Ys5, Y_thr_indicative=thr, NK_indicative='CLOSES' if YK < thr else 'FAILS')
    print(f"   indicative NK at A1={A1}: Ghat={Ghat:.4g}  Z2core={z2:.4g}  Y_K={YK:.3e} (s<5: {Ys5:.2e})  thr 1/(4 Ghat^2 Z2)={thr:.2e}  => {res['NK_indicative']}", flush=True)
OUT = env('OUT', f"street328_K{KC}_n{NC}_e{NETA}_in{INNER}_{AMPS}_cN{CN}.json")
json.dump(res, open(OUT, 'w'), indent=1, default=float); print(f"[{time.time()-t0:.0f}s] wrote {OUT}")
