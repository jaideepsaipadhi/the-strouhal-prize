"""284: calibrated U' skeleton (= 281 fixed copy + ORBIT_NPZ/CN_TARGET/--selftest; see 284_UPRIME_CAL.md).
281: FIXED copy of 274's enclose_u_prime.py (fixes F1-F3 marked [281]; calibration in calib281.py; see 281_UPRIME_CALIB.md).
274 §5: Theorem U' core enclosure -- SKELETON (float, IND; the rigorous upgrade points are marked RIG-TODO).

Core: harmonics k in {0} U {+-1..+-Kc} of the MODEL unified operator L_mod (271 §1: one-way k != 0 march, frozen-x local BS,
x-local couplings), linearised about the street xbar = sum_j xbar_j (j = +-1..+-J) + w_R, on s = x - R0 in [0, S_MAX].

Unknowns (conjugation normalised at R0):  omega_k = e^{lam_k s} phi_k / (x sqrt nu)   (k != 0),   phi_0 = sqrt(nu) x omega_0.
Graded, sigma-weighted variables (274 §2):  psi_k = e^{(sigma - kappa_k) s} phi_k / v_k   (k != 0),   psi_0 = phi_0 / v_0,
norm per block: H_beta (beta = 1/8, weight e^{beta eta^2}) for k != 0; group-A w = e^{eta^2/4} for k = 0 (RIG-TODO: polynomial tail |eta|>6).

Equations  psi' = B(s) psi :
  k != 0 :  B_kk = A_k^gen(x)  + (sigma - kappa_k) I         (erate.gen: OU + deficit + V d_eta + M_k, c-division)
            B_kl = -(v_l/v_k)(1/c) e^{i(Im lam_j + Im lam_l - Im lam_k)s} a_j(s) [ U[p_j] lam_l + V[p_j] d_eta/sqrt(nu x)
                                                                          + (U[.] lam_j p_j + V[.] p_j'/sqrt(nu x)) ]   j = k - l
            B_k0 = -(v_0/v_k)(1/c) e^{(sigma-kappa_k)s} e^{-lam_k s}(x sqrt nu)^{-1}... (u_0[psi_0] lam_k xbar_k)     (streamwise only; RIG-TODO v_0)
  k = 0  :  B_00 = (1/x) OU_A  (+ eps M, P_perp, flux border: RIG-TODO -- use wr254's L_A)
            B_0l = (v_l/v_0) sqrt(nu) x * [u[xbar_{-l}].grad h_l + u[h_l].grad xbar_{-l}]  (Reynolds Lipschitz row, P_perp)
Outputs (JSON, stdout summary):
  Gamma_core = sup_{0<=t<=s<=S_MAX} ||Phi(s,t)||   (fundamental solution, graded weighted l2; block-max <= l2 <= sqrt(#blocks) block-max)
  G_core     = sup_s int_0^s ||Phi(s,t)|| dt        (source gain, sup norm in s)
  lognorm_max, lognorm profile, and Z1' = q_tail + G_core * c_in * c_out  (tail constants from perron274 structure).
MODE=lognorm : ||Phi(s,t)|| <= exp int_t^s l(r) dr, l = max eig Herm(W B W^-1)   (cheap, pessimistic)
MODE=propagate: Phi from exact step exponentials expm(B ds) (midpoint-frozen), starts every T_STRIDE steps (POD; RIG-TODO interval expm)
usage (smoke, local, <1 min):  OMP_NUM_THREADS=1 python3 enclose_u_prime.py
usage (POD): see 274 §5.4.  env: KC N SMAX DS MODE A1 CJ THETA SIGMA TRACE (trace242 json) OMEGA D OUT
"""
import os, sys, json, math, numpy as np
from scipy.linalg import expm
HERE = os.path.dirname(os.path.abspath(__file__)); A242 = os.path.join(os.path.dirname(HERE), 'a242')
SELFTEST = '--selftest' in sys.argv[1:]
if SELFTEST:
    os.environ['_SELFTEST'] = '1'
    for _k, _v in dict(KC='3', N='161', A1='1.0', THETA='0.25', R0='200', SIGMA='1e-3', CJ='0.15').items(): os.environ[_k] = _v
    for _k in ('TRACE', 'ORBIT_NPZ', 'VW', 'CN_TARGET', 'CN_SCALE'): os.environ.pop(_k, None)
env = lambda k, d: type(d)(os.environ.get(k, d))
KC, N, SMAX, DS = env('KC', 1), env('N', 41), env('SMAX', 600.0), env('DS', 10.0)
MODE, A1, THETA, SIG = env('MODE', 'lognorm'), env('A1', 0.3), env('THETA', 0.25), env('SIGMA', 1e-3)
OM, D, TRACE, OUT = env('OMEGA', 0.4566), env('D', 1.4557), env('TRACE', ''), env('OUT', 'uprime_out.json')
TSTRIDE = env('T_STRIDE', 20)
nu = 2/65; R0 = float(os.environ.get('R0', '200')); BETA = 0.125
sys.argv = ['erate.py', str(OM), str(D), str(N)]; E = {'__name__': 'e'}
exec(open(os.path.join(A242, 'erate.py')).read().split("if __name__")[0], E)
eta, h, D1, D2, I, G0 = E['eta'], E['h'], E['D1'], E['D2'], E['I'], E['G']
lam = lambda k: (1-np.sqrt(1+4j*nu*abs(k)*OM))/(2*nu) if k > 0 else np.conj((1-np.sqrt(1+4j*nu*abs(k)*OM))/(2*nu))
kap = lambda k: -lam(k).real
# ---- street xbar: traces a_j(s) = A_j e^{-gamma_j s}, profiles p_j (H_beta-normalised). RIG-TODO: enclosed 242 march with w_R in U.
ORBIT_NPZ = os.environ.get('ORBIT_NPZ', '')
if ORBIT_NPZ and not TRACE and not SELFTEST:   # [284] build the ring trace from the orbit
    import subprocess
    TRACE = os.path.abspath('trace242_' + os.path.basename(ORBIT_NPZ).replace('.npz', '') + '.json')
    if not os.path.exists(TRACE):
        envt = dict(os.environ, BETA='0.125')                   # [284] trace242 defaults BETA=0.25: must match the H_beta norm here
        subprocess.run([sys.executable, os.path.join(A242, 'trace242.py'), ORBIT_NPZ, str(D), '11'], check=True, env=envt, cwd=os.path.dirname(TRACE))
        cand = [f for f in os.listdir(os.path.dirname(TRACE)) if f.startswith('trace242_') and f.endswith('.json')]
        if not os.path.exists(TRACE): TRACE = max((os.path.join(os.path.dirname(TRACE), f) for f in cand), key=os.path.getmtime)
if TRACE:
    tj = json.load(open(TRACE))
    if tj.get('R') is not None and abs(float(tj['R']) - R0) > 1e-9: print(f"[284] WARNING trace R={tj['R']} != R0={R0}")
    _neg = [d['k'] for d in tj['per_k'] if d['k'] <= 2*KC and d['gamma'] <= SIG]
    if _neg and not os.environ.get('ALLOW_NEG_GAMMA'):   # [284] a_j(s) = A e^{-gamma s} would GROW over [0, SMAX]: the street model is invalid
        raise SystemExit(f"[284] trace gamma_k <= sigma for k={_neg}: street envelope not decaying at R0={R0}; set ALLOW_NEG_GAMMA=1 to run anyway (result meaningless)"); AJ = {d['k']: d['A'] for d in tj['per_k']}; GJ = {d['k']: d['gamma'] for d in tj['per_k']}
    # RIG-TODO: profiles from the arc trace (trace242 f(theta)); Gaussian+twist stand-in until then
else:   # [281] model street: a_1 = A1, slaved a_j = c_J (C_1 + C_{j-1}) a_1 a_{j-1} G(gamma_j, j gamma_1)  (perron274.amps), decay j gamma_1
    CJ = env('CJ', 0.15); g1_ = 4.75e-3 if OM > 0.45 else 3.83e-3
    _Cb = (math.pi/0.125)**0.25/math.sqrt(2); _Cl = lambda l: _Cb/math.sqrt(R0)*(abs(lam(l)) + 0.71/math.sqrt(nu*R0))
    def _G(a_, b_):
        s_ = math.log(a_/b_)/(a_-b_); return (math.exp(-b_*s_)-math.exp(-a_*s_))/(a_-b_)
    AJ = {1: A1}; GJ = {1: g1_}
    for j in range(2, 2*KC+1):
        AJ[j] = CJ*(_Cl(1)+_Cl(j-1))*A1*AJ[j-1]*_G(kap(j), j*g1_); GJ[j] = j*g1_
def prof(j):
    p = np.exp(-eta**2/4 + 1j*THETA*eta**2) * (eta if (j % 2 == 0) else 1.0)   # Fix(S): odd j even profile, even j odd
    return p/math.sqrt(np.sum(np.abs(p)**2*np.exp(BETA*eta**2))*h)
P = {j: prof(j) for j in AJ}
def amp(j, s):
    J = abs(j); a = AJ.get(J, 0.0)*math.exp(-GJ.get(J, 1.0)*s)
    return a
def bs(k, x):     # frozen-x local Biot-Savart kernels: velocity of omega = phi/(x sqrt nu); RIG-TODO nonlocal defect (274 §3)
    # [281 F4] u = psi_y, v = -psi_x = -lam psi, psi = e^{-alpha|dy|}/(2 alpha) * omega, alpha = sqrt(-lam^2) (Re > 0).
    #   old: Kv = -0.5j sign(k) E  (copied from erate.gen) is the WRONG sign: lam_k = -i alpha_k exactly, so -lam/(2 alpha) = +i/2;
    #   the old kernel has div u = 2 |lam u| (checked numerically), the fixed one 3e-4 (FD).
    w = math.sqrt(nu*x); Dd = np.abs(eta[:, None]-eta[None, :])*w; sg = np.sign(eta[:, None]-eta[None, :])
    if k == 0:
        return -0.5*sg*w*h/(x*math.sqrt(nu)), np.zeros((len(eta), len(eta)))   # k = 0: v = O(sqrt(nu/x)) u, dropped (leading BL)
    lk = lam(k); al = np.sqrt(-lk**2); al = al if al.real > 0 else -al; Ek = np.exp(-al*Dd)
    Ku = -0.5*sg*Ek*w*h/(x*math.sqrt(nu)); Kv = (-lk/(2*al))*Ek*w*h/(x*math.sqrt(nu))
    return Ku, Kv
# [281 F5] x-derivative of the STREET coefficient xbar_j: its true envelope lx_j = -gamma_j + i Im lam_j (254/wr254), not lam_j
lx = lambda j: -GJ.get(abs(j), kap(j)) + 1j*lam(j).imag
HDX = os.environ.get('HDX', 'conj')     # 'conj': d_x h_l ~ lam_l h_l (phi_l' dropped, O(mu)); 'street': lx_l (calibration with h = xbar)
lh = (lambda l: lx(l)) if HDX == 'street' else (lambda l: lam(l))
ks = [0] + [k for k in range(-KC, KC+1) if k != 0]; nb = len(ks); idx = {k: i for i, k in enumerate(ks)}
V0ON = 1.0
CN_MODEL = env('CN_MODEL', 0.1446)   # [284] c_N of THIS script's k=0 row with h = xbar (MODE=calib; theta 1/4, R0 200, P_perp). Recalibrate if theta/R0/profiles change.
CN_SCALE = env('CN_SCALE', 1.0)
if os.environ.get('CN_TARGET'): CN_SCALE = float(os.environ['CN_TARGET'])/CN_MODEL   # e.g. CN_TARGET=7.47 (Theorem-A chain) -> x51.7
PPERP = env('PPERP', 1)   # PPERP=0: keep the flux mode in the Reynolds datum (wr254 convention; calibration only)
_vw = [float(t) for t in os.environ.get('VW', '').split(',') if t]      # graded weights v_0, v_1, ... (perron274 floored); default 1
v = {k: (_vw[abs(k)] if abs(k) < len(_vw) else 1.0) for k in ks}
wH = np.sqrt(np.exp(BETA*eta**2)*h); wA = np.sqrt(np.where(np.abs(eta) <= 6, np.exp(eta**2/4), np.exp(9.0)*(np.abs(eta)/6)**6.92)*h)  # [281] group-A w (poly tail, wr254)
Wd = np.concatenate([wA] + [wH]*(nb-1))
# k = 0 projector: odd parity (Lemma P) and P_perp (flux mode eta e^{-eta^2/4}), orthogonal in the e^{eta^2/4} weight
_R = np.eye(N)[::-1]; _Po = 0.5*(np.eye(N) - _R); _f = eta*np.exp(-eta**2/4); _wA2 = np.exp(eta**2/4)*h
Pk0 = _Po - np.outer(_f, _f*_wA2)/np.sum(_f*_f*_wA2)
def Bmat(s, only0=False):
    x = R0+s; w = math.sqrt(nu*x); B = np.zeros((nb*N, nb*N), complex)
    blk = lambda k, l: (slice(idx[k]*N, (idx[k]+1)*N), slice(idx[l]*N, (idx[l]+1)*N))
    eps = E['eps0']*math.sqrt(R0/x)
    B[blk(0, 0)] = (Pk0@(D2 + np.diag(eta/2)@D1 + I)@Pk0 - 0.5*(I-Pk0))/x   # odd class, flux mode eta*G removed (P_perp); RIG-TODO: + eps M, flux border (wr254 L_A)
    for k in ks:
        if k == 0 or only0: continue
        Ak, _ = E['gen'](abs(k), x, 1, 1)
        if k < 0: Ak = np.conj(Ak)
        B[blk(k, k)] = Ak + (SIG - kap(k))*I
        c = 1 - eps*G0 - 2*nu*lam(k)
        for l in ks:
            if l == k: continue
            j = k - l
            if l == 0:     # [281 F1,F2] h0 -> k:  u_0[h0].grad xbar_k + v-part  (x sqrt(nu) e^{-lam_k s} N_k, all conversions once)
                a = amp(k, s)
                if a == 0: continue
                Ku0, Kv0 = bs(0, x); pk = P[abs(k)] if k > 0 else np.conj(P[abs(k)])
                # Ku0 already maps phi_0 -> velocity (contains 1/(x sqrt nu)); the old code divided by sqrt(nu) x a 2nd time (x35 at R0=200)
                # xbar_k phase e^{i Im lam_k s} cancels the conjugation phase; real parts: e^{(sig-kap_k)s} e^{+kap_k s} = e^{sig s}
                Lin0 = np.diag(lx(k)*a*pk)@Ku0 + np.diag(a*(D1@pk)/w)@Kv0 * (V0ON)   # v_0[h0] d_y xbar_k (k=0 kernel: Kv0 = 0 at alpha=0)
                Uk, Vk = bs(k, x)[0]@pk, bs(k, x)[1]@pk
                Lin0 = Lin0 + a*np.diag(Vk)@D1/w                                    # [F2] u_k[xbar].grad omega(h0): v_k d_eta phi0 / w (missing before)
                B[blk(k, 0)] = -(v[0]/v[k])*np.diag(1/c)@Lin0*math.exp(SIG*s)
                continue
            a = amp(j, s)
            if a == 0 or abs(j) not in P: continue
            pj = P[abs(j)] if j > 0 else np.conj(P[abs(j)])
            Kuj, Kvj = bs(j, x); Kul, Kvl = bs(l, x)
            Uj, Vj = Kuj@pj, Kvj@pj                              # u[xbar_j] (per unit amplitude)
            dpj = D1@pj
            ph = np.exp(1j*(lam(j).imag + lam(l).imag - lam(k).imag)*s)
            Lin = np.diag(Uj*lh(l)) + np.diag(Vj)@D1/w + np.diag(lx(j)*pj)@Kul + np.diag(dpj/w)@Kvl
            B[blk(k, l)] = -(v[l]/v[k])*a*ph*np.diag(1/c)@Lin
    for l in ks:                                                   # Reynolds Lipschitz row 0 <- l via xbar_{-l}
        if l == 0 or abs(l) not in P: continue
        a = amp(-l, s)
        if a == 0: continue
        j = -l; pj = P[abs(j)] if j > 0 else np.conj(P[abs(j)])
        Kuj, Kvj = bs(j, x); Kul, Kvl = bs(l, x)
        Lin = np.diag(Kuj@pj*lh(l)) + np.diag(Kvj@pj)@D1/w + np.diag(lx(j)*pj)@Kul + np.diag((D1@pj)/w)@Kvl
        # [281 F3] sqrt(nu) x * N_0 with omega_l = e^{lam_l s} phi_l/(x sqrt nu), phi_l = v_l e^{(kap_l-sig)s} psi_l:
        #   the 1/(x sqrt nu) is already inside Kul/(p_j/(x sqrt nu) -> p_j) and e^{-kap_l s} e^{+kap_l s} = 1  =>  fac = e^{-sig s}.
        #   old: fac = e^{(kap_l-sig)s}/(x sqrt nu)  (x35 too small at R0, and spuriously growing like e^{kap_l s})
        fac = math.exp(-SIG*s)
        B[blk(0, l)] = -CN_SCALE*(v[l]/v[0])*a*fac*((Pk0 if PPERP else _Po)@Lin)   # CN_SCALE: 1 = model street; 7.47/c_N,model = Theorem-A-chain-shaped row            # sign: phi_0' = ... - sqrt(nu) x N_0; P_perp + odd class
    return B
def lognorm(B):
    Bw = Wd[:, None]*B/Wd[None, :]; return float(np.max(np.linalg.eigvalsh(0.5*(Bw+Bw.conj().T))))

# ============ [281] MODE=calib : block calibration against 271/274 majorant forms and 254's direct w_R model =============
if MODE == 'calib':
    from math import pi, sqrt
    g1 = GJ[1]; Nn = N
    def blkn(B, k, l):
        Bw = Wd[:, None]*B/Wd[None, :]; return np.linalg.norm(Bw[idx[k]*Nn:(idx[k]+1)*Nn, idx[l]*Nn:(idx[l]+1)*Nn], 2)
    B0 = Bmat(0.0); A = AJ[1]
    Cb = (pi/0.125)**0.25/sqrt(2); lam1 = abs(lam(1)); Mn = 1.625e-2/0.155
    e10 = (lam1 + Mn)*0.10*A                                     # 271/274 majorant 1<-0 (s_w = 0.10)
    C11 = Cb/sqrt(R0)*(lam1 + 0.71/sqrt(nu*R0))                   # modulus C_{1,1} (c_J = 1)
    print(f"[calib] A1={A} theta={THETA} R0={R0}: per-unit-s block norms at s=0 (graded l2, v=1)")
    print(f"   1<-0 : skeleton {blkn(B0,1,0):.4g}   majorant e_10 = (|lam1|+|M|/eps) s_w A1 = {e10:.4g}   ratio {blkn(B0,1,0)/e10:.3g}")
    print(f"   0<-1 : skeleton {blkn(B0,0,1):.4g}   modulus C11*A1 = {C11*A:.4g} (per unit s, before Theorem-A gain)")
    # Reynolds response: drive the k=0 block with h_{+-1} = xbar_{+-1}  (B(xbar) xbar = 2 * Reynolds source), march k=0 in s (CN)
    b00 = lambda s: Bmat(s)[idx[0]*Nn:(idx[0]+1)*Nn, idx[0]*Nn:(idx[0]+1)*Nn]
    def src_s(s):
        Bm = Bmat(s, True); f = np.zeros(Nn, complex); src_s.L = Bm[idx[0]*Nn:(idx[0]+1)*Nn, idx[0]*Nn:(idx[0]+1)*Nn]
        for l in (1, -1):
            psi = math.exp(SIG*s)*amp(l, s)*(P[1] if l > 0 else np.conj(P[1]))/v[l]   # psi_l of h_l = xbar_l
            # xbar_l carries phase e^{i Im lam_l s}; B_0l already carries none, B_0l acts on phi-phase-free psi: the pair's phases cancel
            f += Bm[idx[0]*Nn:(idx[0]+1)*Nn, idx[l]*Nn:(idx[l]+1)*Nn]@psi
        return f
    wgt = wA**2/h; TAU = env('TAU', 3.2); dsr = env('DSR', 2.0)
    sR = np.arange(0.0, R0*(math.exp(TAU)-1), dsr); phi = np.zeros(Nn, complex); Sw = []; Nw = 0.0; taus = []
    Bc = OU = None; fprev = src_s(0.0); Lprev = src_s.L
    I0 = np.eye(Nn)
    for i, s in enumerate(sR):
        f = src_s(s); xs = R0+s
        Sw.append(math.sqrt(np.sum(np.abs(xs*f)**2*wgt)*h)); taus.append(math.log(xs/R0))   # tau-form datum S = x * (s-source)
        if i:
            L1 = src_s.L; phi = np.linalg.solve(I0-dsr/2*L1, (I0+dsr/2*Lprev)@phi + dsr/2*(f+fprev)); Lprev = L1
        fprev = f; Nw = max(Nw, math.sqrt(np.sum(np.abs(phi)**2*wgt)*h))
    taus = np.array(taus); Sw = np.array(Sw); cS = np.concatenate([[0], np.cumsum((Sw[1:]**2+Sw[:-1]**2)/2*np.diff(taus))])
    Dw = math.sqrt(max(np.interp(t+1, taus, cS)-np.interp(t, taus, cS) for t in taus[taus <= taus[-1]-1]))
    print(f"   Reynolds (h = xbar): D_w(2 S_R) = {Dw:.4g}  -> D_w(S_R)/A1^2 = {Dw/2/A**2:.4g}   [254 wr254 model: 0.0315 (theta 0), 0.391 (theta 1/4)]")
    print(f"                        N0(2 w_R)  = {Nw:.4g}  -> c_N,model = N0(w_R)/A1^2 = {Nw/2/A**2:.4g}   [254: 0.0227 / 0.146; Theorem-A chain envelope 7.47]")
    print(f"                        CN_SCALE to reproduce c_N = 7.47:  {7.47/(Nw/2/A**2):.4g}")
    raise SystemExit
# ============ [284] --selftest : unit tests of the block normalisation (274 Referee R5) =============
if SELFTEST:
    ok = True
    def chk(name, val, lo, hi):
        global ok; good = lo <= val <= hi; ok &= good; print(f"  [{'PASS' if good else 'FAIL'}] {name} = {val:.4g}  in [{lo:.4g}, {hi:.4g}]")
    Bw = (lambda B: Wd[:, None]*B/Wd[None, :])(Bmat(0.0))
    bn = lambda k, l: np.linalg.norm(Bw[idx[k]*N:(idx[k]+1)*N, idx[l]*N:(idx[l]+1)*N], 2)
    lam1 = abs(lam(1)); e10 = (lam1 + 1.625e-2/0.155)*0.10*A1; C11 = _Cl(1) if not TRACE else float('nan')
    print(f"[selftest] KC={KC} N={N} A1={A1} theta={THETA} R0={R0} (model street; needs KC>=3, VW unset)")
    chk("1<-0 / majorant e_10 (274: skeleton was 1/81)", bn(1, 0)/e10, 0.5, 2.0)
    chk("0<-1 / (C_11 A1)  (modulus, c_J=1)", bn(0, 1)/(C11*A1), 0.3, 1.0)
    for (k, l) in [(2, 1), (1, 2), (1, -1), (1, 3), (3, 1), (2, -1)]:
        j = abs(k-l); ce = bn(k, l)/((_Cl(j)+_Cl(l))*AJ[j]); chk(f"c_J,eff {k}<-{l} via xbar_{k-l}  (<= modulus 1; 1<-3 = 271 R-missing block)", ce, 0.02, 1.0)
    for l in (1, 2, 3):
        chk(f"Reynolds 0<-{l} nonzero (all l >= 1, 274 item 1)", bn(0, l)/AJ[l], 1e-3, 10.0)
    chk("3<-0 nonzero (k>=3 mean->street)", bn(3, 0)/AJ[3], 1e-3, 10.0)
    # couplings must NOT be inert (274 R5: skeleton Gamma/G identical to 1e-6 in A1): lognorm must move with A1
    l0 = lognorm(Bmat(0.0))
    print(f"  lognorm(B(0)) at A1={A1}: {l0:.4g}  (pure diagonal would be <= {max(SIG-kap(1), 0):.2g}+OU)")
    # x-conversion identity: the fix removed exactly one factor x sqrt(nu) (= 35.08 at R0 200) from the 0<->1 rows
    chk("x sqrt(nu) at R0", R0*math.sqrt(nu), 35.0, 35.2) if R0 == 200 else None
    chk("CN_SCALE for CN_TARGET=7.47", 7.47/CN_MODEL, 51.0, 52.5)
    print("[selftest]", "PASS" if ok else "FAIL"); raise SystemExit(0 if ok else 1)
if os.environ.get('NO_MARCH'): raise SystemExit
ss = np.arange(0.0, SMAX+DS/2, DS); nS = len(ss)
if MODE == 'lognorm':
    ell = np.array([lognorm(Bmat(s+DS/2)) for s in ss[:-1]])     # RIG-TODO: sup over the step (coefficient enclosure), not midpoint
    cum = np.concatenate([[0], np.cumsum(ell*DS)])
    Gam = math.exp(max(cum[i]-cum[:i+1].min() for i in range(nS)))
    Gc = max(sum(math.exp(cum[i]-cum[t])*DS for t in range(i+1)) for i in range(nS))
else:
    steps = [];
    for s in ss[:-1]:
        Bw = Wd[:, None]*Bmat(s+DS/2)/Wd[None, :]; steps.append(expm(Bw*DS))
    Gam, Gc, ell = 1.0, 0.0, None
    for t0 in range(0, nS-1, TSTRIDE):
        Phi = np.eye(nb*N, dtype=complex); acc = DS
        for i in range(t0, nS-1):
            Phi = steps[i]@Phi; nrm = np.linalg.norm(Phi, 2); Gam = max(Gam, nrm); acc += nrm*DS
        Gc = max(Gc, acc*1.0)                                         # RIG-TODO: stride coarse-graining bound (x ||step|| per skipped start)
res = dict(KC=KC, N=N, SMAX=SMAX, DS=DS, MODE=MODE, sigma=SIG, A1=A1, theta=THETA, Omega=OM, D=D, R0=R0,
           Gamma_core=Gam, G_core=Gc, lognorm_max=(float(max(ell)) if ell is not None else None),
           note="float IND skeleton; see RIG-TODO list in 274 §5.3")
if OUT != '-':
    json.dump(res, open(OUT, 'w'), indent=1); print(json.dumps(res))
