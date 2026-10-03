"""305: GLOBAL-in-x street problem on x >= R0 (default 300) -- profile-projected (n_eta = 1) PROTOTYPE.  numpy float => every number IND.

Unknowns y_k(s), k = +-1..+-KC, s = x - R0, y-frame:  Phi_k = e^{i th_k s} y_k,  |y_k| = A_k (H_beta trace units), th_k = Im lam_k.
Discrete operator (Crank-Nicolson rows, P1 hats; 305 §2):
    y_k' = -gam_k y_k + sum_{l != k} e_kl(s) y_l  - C_k(x) [ (S_k y_k)(x) - ell_k(x) y_k(x) ]  + g_k ,   y_k(0) = a_k
  e_kl  = -cJ(|j|) (C_|j| + C'_|l|) a_|j|(s) e^{i(th_j + th_l - th_k)s},  j = k-l   (271 C_{j,l}, N1-fix C' of 289; a_j(s) = A_j(R0) e^{-|j| g1 s})
  S_k   = exact Biot-Savart v = -d_x psi, Delta psi = omega on x >= R0 (y-Fourier kernel -1/2 sgn(x-x') e^{-|xi||x-x'|}),
          projected on the row profile (Q) from the source profile (P): Gaussian/Oseen shapes, product-integrated exactly on hats;
  ell_k = the frozen-x local value of the same projection (already inside gam_k via Lemma E) -> only exact-minus-local enters;
  C_k   = ||M_k||(x)/|ell_k(x)|,  ||M_k||(x) = 1.625e-2 |lam_1|/|lam_k| (200/x)^{1/2}   (221 scale; assumption A_M)
Norms: X = S = max_k sup_s W(s)|.|, W = (x/R0)^{1/4} (283 W1/4).  Outputs (JSON + stdout):
  Gamma_core, G_core, G_diag, Ghat_core = ||(I-T)^{-1}||, ||D^{-1}N|| (nonlocal alone), ||D^{-1}E||, Z0 = ||I - A_N L_N||, trunc tail,
  tail constants (perron289 @ R0), small-gain r, O16/O17 loop, Z2_S, the Y-threshold.
env: TRACE_JSON (pod) AMPS(trace|dns) R0 KC H0 S1 SMAX GROW NXI A1_200 A2_200 A3_200 G1 CJ1 CJ2 CN MAJ(0/1: all-moduli majorant mode) OUT
usage: OMP_NUM_THREADS=2 python3 street305.py            (KC=2, ~2-4 min, 2 cores)
       KC=3 H0=0.75 python3 street305.py                 (refinement check)"""
import os, sys, json, math, time, numpy as np
t0 = time.time()
env = lambda k, d: type(d)(os.environ.get(k, d))
nu = 2/65; Om = env('OMEGA', 0.45660); Dd = env('D', 1.4557)
R0 = env('R0', 300.0); KC = env('KC', 2); H0 = env('H0', 1.5); S1 = env('S1', 900.0); SMAX = env('SMAX', 6000.0); GROW = env('GROW', 1.02)
NXI = env('NXI', 160); g1 = env('G1', 4.75e-3); MAJ = env('MAJ', 0)
A1_200, A2_200, A3_200 = env('A1_200', 0.80), env('A2_200', 8.1e-3), env('A3_200', 2.1e-3)
CJ1, CJ2, CN = env('CJ1', 0.43), env('CJ2', 0.15), env('CN', 7.47)
OUT = env('OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), f'street305_K{KC}' + ('_dns' if os.environ.get('AMPS') == 'dns' else '') + '.json'))
lamp = lambda k: (1-np.sqrt(1+4j*nu*abs(k)*Om))/(2*nu)
lam = lambda k: lamp(k) if k > 0 else np.conj(lamp(k))
th = lambda k: lam(k).imag
gam = lambda k: g1 if abs(k) == 1 else -lamp(k).real
dR = R0-200.0
amp300 = {1: A1_200*math.exp(-dR*g1), 2: A2_200*math.exp(-dR*2*g1), 3: A3_200*math.exp(-dR*3*g1)}   # ASSUMPTION: slaved decay j*g1 on [200,R0]
AMPS = env('AMPS', 'trace')
TRACE_JSON = os.environ.get('TRACE_JSON', '')   # POD: trace242 json evaluated AT r = R0 (GAL_R = R0 orbit): A_k(R0), gamma_1 used directly
if TRACE_JSON:
    _tj = json.load(open(TRACE_JSON)); assert abs(float(_tj['R'])-R0) < 1e-9, 'trace242 json must be taken at r = R0'
    amp300 = {int(e['k']): float(e['A']) for e in _tj['per_k'] if int(e['k']) <= 7}
    g1 = float([e for e in _tj['per_k'] if int(e['k']) == 1][0]['gamma']); Om = float(_tj['Omega']); Dd = float(_tj['D']); AMPS = 'trace_json'
if AMPS == 'dns':   # DNS |c_k| fit at R=300 (k=0..7), used only as RATIOS c_k/c_1 scaled to A_1(R0): provisional scenario
    cdns = [4.3, 3.4, 0.43, 0.31, 0.063, 0.026, 0.010, 0.0047]
    amp300 = {j: amp300[1]*cdns[j]/cdns[1] for j in range(1, 8)}
# ---------------- mesh -------------
s = list(np.arange(0.0, S1+1e-9, H0)); h = H0
while s[-1] < SMAX: h *= GROW; s.append(s[-1]+h)
s = np.array(s); x = R0+s; n = len(s); hs = np.diff(s); W = (x/R0)**0.25
ks = [k for k in range(-KC, KC+1) if k != 0]; nk = len(ks); NN = nk*n
print(f"R0={R0} KC={KC} n_x={n} (H0={H0}, S1={S1}, SMAX={SMAX}) unknowns={NN}; A_j(R0)={ {j: round(v, 5) for j, v in amp300.items()} }", flush=True)
# ---------------- couplings (271/289 constants at R0) -------------
Cb = (math.pi/0.125)**0.25/math.sqrt(2); pre = Cb/math.sqrt(R0); deta = 0.71/math.sqrt(nu*R0); eps = 0.155; M1 = 1.625e-2
Gdiag_l = lambda l: 1/gam(l)   # G_W(gam,0) ~ 1/gam (W=1 value; used only inside the N1 Lambda correction)
def Lam(l):
    L = lamp(l); c = abs(1-eps-2*nu*L); Ml = M1*abs(lamp(1))/abs(L)
    return abs(L)*(1+eps/c)+Ml/c+2.0/Gdiag_l(l)          # C_OU = 1 (IND)
Cold = lambda j: pre*(abs(lamp(j))+deta)
Cnew = lambda l: pre*(Lam(l)+deta)
def aj(j):
    j = abs(j)
    if j in amp300: return amp300[j]
    m0 = max(amp300); a = amp300[m0]
    for m in range(m0+1, j+1): a = CJ2*(Cold(1)+Cold(m-1))*amp300[1]*a/(m*g1+(-lamp(m).real))   # slaved, crude gain 1/(gam_m+m g1)
    return a
def ecoef(k, l):
    j = k-l; cj = CJ1 if abs(j) == 1 else CJ2
    mag = cj*(Cold(abs(j))+Cnew(abs(l)))*aj(j)*np.exp(-abs(j)*g1*s)
    ph = np.exp(1j*(th(j)+th(l)-th(k))*s) if not MAJ else 1.0
    return -mag*ph
# ---------------- nonlocal BS kernel (product integration on hats) -------------
xi = np.concatenate([np.logspace(-4, -1.3, NXI//3), np.linspace(0.05, 3.0, NXI-NXI//3)]); xi = np.unique(xi)
wxi = np.gradient(xi)
def phi1(u):
    out = np.empty_like(u); sm = np.abs(u) < 1e-3; us = u[sm]
    out[sm] = 1+us/2+us**2/6+us**3/24; ub = u[~sm]; out[~sm] = np.expm1(ub)/ub; return out
def psi(u):   # int_0^1 t e^{u t} dt
    out = np.empty_like(u); sm = np.abs(u) < 1e-3; us = u[sm]
    out[sm] = 0.5+us/3+us**2/8+us**3/30; ub = u[~sm]; out[~sm] = (np.exp(ub)*(ub-1)+1)/ub**2; return out
def nl_matrix(k):
    """returns S (n x n): row i = sum_xi w Q_i P_j (x_i/x_j) int hat_j(x') K_xi(x_i,x') dx', and ell (n): local value"""
    t = th(k); Sm = np.zeros((n, n), complex); ell = np.zeros(n, complex)
    b2 = nu*x                               # width^2
    xa, xb = x[:-1], x[1:]; hh = hs
    for q, wq in zip(xi, wxi):
        Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*q*q/2)*(0.5+b2*q*q/2)          # FT[(1-y^2/2b^2)e^{-y^2/2b^2}] (row: d_y Obar x profile)
        P = 2*np.sqrt(np.pi*b2)*np.exp(-b2*q*q)                            # FT[e^{-y^2/4b^2}]   (source omega profile)
        if abs(k) % 2 == 0:  # even k: odd profiles (crude: multiply by |xi| b, 289 convention)
            P = P*q*np.sqrt(b2); Q = Q*q*np.sqrt(b2)
        colw = P/x                                                         # source amplitude per unit y: P(x')/x'
        # right of x_i (segments with xa >= x_i): rate al = -q + i t, ref at xa: kernel +1/2
        al = -q+1j*t
        u = al*hh; f1 = phi1(u); ps = psi(u)
        E = np.exp(np.minimum((al*(xa[None, :]-x[:, None])).real, 0.0)+1j*(al*(xa[None, :]-x[:, None])).imag)                            # (n_i, nseg)
        right = xa[None, :] >= x[:, None]-1e-12
        Ib = 0.5*E*(hh*ps)[None, :]; Ia = 0.5*E*(hh*(f1-ps))[None, :]
        Ib = np.where(right, Ib, 0); Ia = np.where(right, Ia, 0)
        # left of x_i (segments with xb <= x_i): integrand e^{al2 (x'-x_i)}, al2 = q + i t, ref at xb, t' = xb - x': e^{-al2 t'}; kernel -1/2
        al2 = q+1j*t; u2 = -al2*hh; f1b = phi1(u2); ps2 = psi(u2)
        E2 = np.exp(np.minimum((al2*(xb[None, :]-x[:, None])).real, 0.0)+1j*(al2*(xb[None, :]-x[:, None])).imag)
        left = xb[None, :] <= x[:, None]+1e-12
        Ja = -0.5*E2*(hh*ps2)[None, :]; Jb = -0.5*E2*(hh*(f1b-ps2))[None, :]
        Ja = np.where(left, Ja, 0); Jb = np.where(left, Jb, 0)
        K = np.zeros((n, n), complex)
        K[:, :-1] += Ia+Ja; K[:, 1:] += Ib+Jb
        Sm += wq*(Q*x)[:, None]*K*colw[None, :]
        ell += wq*Q*P*(1j*t/(t*t+q*q))
    return Sm, ell
def nl_trunc_tail(k):
    """ABSOLUTE contribution of sources beyond SMAX to ||D^{-1}N|| (W-normalised source, |y| <= W^{-1}); IND bound:
    |int_X^inf e^{(-q+i t)(x'-x_i)} f dx'| <= e^{-q(X-x_i)} min(1/q, 2/|q-i t|)  (2/|alpha|: one integration by parts, source Lipschitz
    on the 1/|alpha| scale -- right-preconditioned class, 289 Route 1; ASSUMPTION), times ||M_k||/|ell| and the diagonal gain 1/gam_k"""
    t = th(k); X = x[-1]; out = 0.0
    for i in range(0, n, max(1, n//60)):
        b2 = nu*x[i]; tot = 0.0; loc = 0.0
        for q, wq in zip(xi, wxi):
            Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*q*q/2)*(0.5+b2*q*q/2); P = 2*np.sqrt(np.pi*b2)*np.exp(-b2*q*q)
            if k % 2 == 0: P = P*q*np.sqrt(b2); Q = Q*q*np.sqrt(b2)
            tot += wq*Q*P*0.5*math.exp(-q*(X-x[i]))*min(1/q, 2/abs(q-1j*t))*(x[i]/X)*(R0/X)**0.25
            loc += wq*Q*P*abs(t)/(t*t+q*q)
        out = max(out, Mk(k, x[i])*tot/loc*W[i]/gam(k))
    return out
Mk = lambda k, xx: M1*abs(lamp(1))/abs(lamp(k))*(200.0/xx)**0.5
# ---------------- assemble -------------
idx = lambda kk, i: kk*n+i
Rsrc = np.zeros((NN, NN))
NLblk = {}
for kk, k in enumerate(ks):
    if k > 0 or -k not in NLblk:
        Sm, ell = nl_matrix(abs(k)); NLblk[abs(k)] = (Sm, ell)
    Sm, ell = NLblk[abs(k)]
    if k < 0: Sm, ell = np.conj(Sm), np.conj(ell)
    C = Mk(k, x)/np.abs(ell)
    Nk = -(C[:, None]*(Sm-np.diag(ell)))           # nonlocal (exact - local) block, rate per unit x
    if MAJ: Nk = np.abs(Nk)
    NLblk[('N', k)] = Nk
print(f"[{time.time()-t0:.0f}s] nonlocal blocks built", flush=True)
def build(with_E, with_N):
    A = np.zeros((NN, NN), complex)
    for kk, k in enumerate(ks):
        o = kk*n; A[o, o] = 1.0
        B = np.zeros((n, n), complex); B[np.arange(n), np.arange(n)] = -gam(k)
        if with_N: B = B+NLblk[('N', k)]
        rows = np.arange(1, n)
        A[o+rows, o+rows] += 1/hs; A[o+rows, o+rows-1] += -1/hs
        A[o+1:o+n, o:o+n] -= 0.5*(B[1:, :]+B[:-1, :])
        if with_E:
            for ll, l in enumerate(ks):
                if l == k: continue
                e = ecoef(k, l); p = ll*n
                A[o+rows, p+rows] -= 0.5*e[1:]; A[o+rows, p+rows-1] -= 0.5*e[:-1]
    return A
for kk in range(nk):
    o = kk*n; r = np.arange(1, n); Rsrc[o+r, o+r] = 0.5; Rsrc[o+r, o+r-1] = 0.5
Lfull = build(True, True); Ldiag = build(False, False)
print(f"[{time.time()-t0:.0f}s] assembled {NN}x{NN}", flush=True)
Wv = np.tile(W, nk)
def xnorm(Mx):  # sup-weighted operator norm of a nodal map  (block-max norm == global max for a single weight)
    return float(np.max(np.sum(np.abs(Wv[:, None]*Mx/Wv[None, :]), axis=1)))
Ainv = np.linalg.inv(Lfull)
Z0 = xnorm(np.eye(NN)-Ainv@Lfull)
trace_cols = [kk*n for kk in range(nk)]
Gam = float(np.max(np.sum(np.abs(Wv[:, None]*Ainv[:, trace_cols]), axis=1)))
srcmap = Ainv@Rsrc; G_core = xnorm(srcmap)
Adiag = np.linalg.inv(Ldiag); G_diag = xnorm(Adiag@Rsrc)
# zero-trace subspace: I - T = Ldiag^{-1} L  (T = D^{-1}(E+N));  (I-T)^{-1} = L^{-1} Ldiag restricted to zero-trace inputs
mask = np.ones(NN, bool); mask[trace_cols] = False
def zt(Mx): return Mx[np.ix_(mask, mask)]
Wz = Wv[mask]
xn_z = lambda Mx: float(np.max(np.sum(np.abs(Wz[:, None]*Mx/Wz[None, :]), axis=1)))
LdN = build(False, True); nN = xn_z(zt(np.eye(NN)-Adiag@LdN)); del LdN
LdE = build(True, False); nE = xn_z(zt(np.eye(NN)-Adiag@LdE)); del LdE
nT = xn_z(zt(np.eye(NN)-Adiag@Lfull))
Ghat = xn_z(zt(Ainv@Ldiag))
print(f"[{time.time()-t0:.0f}s] Gamma_core={Gam:.4g}  G_core={G_core:.4g}  G_diag={G_diag:.4g}  Ghat=||(I-T)^-1||={Ghat:.4g}", flush=True)
print(f"   ||D^-1 N||={nN:.4g} (nonlocal BS alone, exact-minus-local)  ||D^-1 E||={nE:.4g} (street couplings)  ||T||={nT:.4g}  Z0=||I-A_N L_N||={Z0:.2e}", flush=True)
tails = {k: nl_trunc_tail(k) for k in range(1, KC+1)}
print(f"   BS truncation beyond SMAX (relative to local M, W-weighted): {tails}", flush=True)
# ---------------- O17: S <- A column, solve with the true core inverse -------------
s_w = 0.10; Mn = M1/eps
g0 = np.zeros(NN, complex)
for kk, k in enumerate(ks):
    if abs(k) <= 3:
        g0[kk*n:(kk+1)*n] = -(abs(lamp(k))+Mn*abs(lamp(1))/abs(lamp(k)))*s_w*aj(k)*np.exp(-abs(k)*g1*s)*1.25   # 284 F2 factor 1.25
LS0 = float(np.max(np.abs(Wv*(srcmap@g0))))
LS0_diag = float(np.max(np.abs(Wv*((Adiag@Rsrc)@g0))))
# ---------------- tail + O16 via perron283/289 at R0 -------------
os.environ['R0'] = str(R0)
A289 = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'a289')
A283 = os.path.join(os.path.dirname(A289), 'a283'); sys.path.insert(0, A289); sys.path.insert(0, A283)
_argv = sys.argv; sys.argv = ['x']; import perron283 as P3; import perron289 as P9; sys.argv = _argv
def mat305(cN):
    """perron289.mat with the amplitude vector taken from amp300 (trace or DNS-ratio scenario), slaved beyond (same recursion)."""
    if AMPS == 'trace': return P9.mat(amp300[1], CJ1, CJ2, cN, 'trace')
    P = P3; P.Cl = P9.Cnew; Kmax = P.K; a = np.zeros(Kmax+70)
    for j, v in amp300.items(): a[j] = v
    for k in range(max(amp300)+1, len(a)-1):
        a[k] = CJ2*(P9.Cold(1)+P9.Cold(k-1))*a[1]*a[k-1]*P.Gw(P.gam(k), k*P.g1, 'e', 0.0, 0.0)
    af = lambda j: a[j] if j < len(a) else 0.0; cJ = lambda j: CJ1 if j == 1 else CJ2
    M = np.zeros((Kmax+1, Kmax+1)); kind, pp = 'p', 0.25
    for l in range(1, Kmax+1):
        if af(l) > 1e-300: M[0, l] = 2*cN*af(l)*P.Dw(float(l), kind, pp)/P.Dw2
    for k in range(1, Kmax+1):
        M[k, 0] = (abs(P.lam(k))+P.Mn)*P.s_w*af(k)*P.Gw(P.gam(k), k*P.g1, kind, pp, 0.0)
        for l in range(1, Kmax+1):
            v = 0.0
            if l != k: j = abs(k-l); v += cJ(j)*(P.Cl(j)+P.Cl(l))*af(j)*P.Gw(P.gam(k), j*P.g1, kind, pp, pp)
            j = k+l; v += cJ(j)*(P.Cl(j)+P.Cl(l))*af(j)*P.Gw(P.gam(k), j*P.g1, kind, pp, pp)
            M[k, l] = v
    P.Cl = P9.Cold
    return M
Mfull = mat305(CN)
qT, cin, cout, qK, nTl, nKl, Gs = P9.uprime(Mfull, KC, True)
Mg = np.array([[0.0, Ghat*cout], [cin+nTl, qT+nTl]]); r_prod = float(max(abs(np.linalg.eigvals(Mg))))
# DIRECT core<-tail column (305 §3.3): z12 = || L_K^{-1} E_KT ||  computed with the actual inverse on the tail envelope
#   |h_l(s)| <= vT_l W(s)^{-1} ||h_T||   (tail Perron weights of the majorant, max-normalised)  -> no Ghat*cout product loss
tt = list(range(KC+1, Mfull.shape[0])); MT = Mfull[np.ix_(tt, tt)]; wT, VT = np.linalg.eig(MT); iT = np.argmax(abs(wT))
vT = np.abs(VT[:, iT].real); vT /= vT.max(); vTl = lambda l: vT[abs(l)-KC-1] if KC < abs(l) <= Mfull.shape[0]-1 else 0.0
env = np.zeros(NN)
for kk, k in enumerate(ks):
    acc = np.zeros(n)
    for l in list(range(KC+1, KC+12))+list(range(-KC-11, -KC)):
        if abs(k-l) > 40: continue
        acc += np.abs(ecoef(k, l))*vTl(l)
    env[kk*n:(kk+1)*n] = acc/W
z12 = float(np.max(Wv*(np.abs(srcmap)@env)))
Mg2 = np.array([[0.0, z12], [cin+nTl, qT+nTl]]); r = float(max(abs(np.linalg.eigvals(Mg2))))
print(f"   z12 = ||L_K^-1 E_KT|| direct = {z12:.4g}  (product bound Ghat*cout = {Ghat*cout:.4g}); r_direct = {r:.4g}, r_product = {r_prod:.4g}", flush=True)
res = dict(AMPS=AMPS, R0=R0, KC=KC, n_x=n, A_R0=amp300, Gamma_core=Gam, G_core=G_core, G_diag=G_diag, Ghat_core=Ghat,
           nonlocal_DinvN=nN, coupling_DinvE=nE, T_norm=nT, Z0=Z0, BS_trunc=tails, tail=dict(qT=qT, cin=cin, cout=cout, nT=nTl),
           smallgain_r=r, smallgain_r_product=r_prod, z12_direct=z12)
for cN in (0.146, CN):
    M0 = mat305(cN); L0S = float(M0[0, 1:].sum())
    res[f'O16_L0S_cN{cN}'] = L0S; res[f'loop_cN{cN}'] = math.sqrt(L0S*LS0)
res['O17_LS0'] = LS0; res['O17_LS0_diag'] = LS0_diag
# Z2 street rows (perron283 bilinear rows, k >= 1 only; row 0 lives in Theorem A), weights = floored Perron vector of the tail majorant
qP, vP = P3.perron(Mfull); vP = np.maximum(np.abs(vP)/np.abs(vP[1:]).max(), 0.02); vP[1:KC+1] = 1.0
z = []
for k in range(1, 41):
    sm = 0.0
    for j in range(-40, 41):
        l = k-j
        if j == 0 or l == 0 or abs(l) > 40: continue
        sm += (CJ1 if abs(j) == 1 or abs(l) == 1 else CJ2)*(P3.Cl(abs(j))+P3.Cl(abs(l)))*vP[abs(j)]*vP[abs(l)]*P3.Gw(P3.gam(k), 0.0, 'p', 0.25, 0.5)/2
    z.append(sm/vP[k])
Z2S = max(z); B_S = max(G_core, max(P3.Gw(P3.gam(k), 0.0, 'p', 0.25, 0.25) for k in range(KC+1, KC+3)))/(1-r) if r < 1 else float('inf')
Ythr = 1/(4*B_S**2*Z2S) if r < 1 else 0.0
res.update(Z2_S=Z2S, B_S=B_S, Y_threshold_S=Ythr)
print(f"   tail @K_c={KC}: qT={qT:.3g} cin={cin:.3g} cout={cout:.3g} nT={nTl:.3g} -> small-gain r = {r:.3g}")
print(f"   O17 LS0 = {LS0:.4g} (diag-only inverse {LS0_diag:.4g}); O16 L0S / loop: " +
      ", ".join(f"cN {c}: {res[f'O16_L0S_cN{c}']:.4g} / {res[f'loop_cN{c}']:.4g}" for c in (0.146, CN)))
print(f"   Z2_S (street rows, v=1) = {Z2S:.4g}; B_S = {B_S:.4g}; NK closes iff ||Y||_S < {Ythr:.3g}")
json.dump(res, open(OUT, 'w'), indent=1, default=float)
print(f"[{time.time()-t0:.0f}s] wrote {OUT}")
