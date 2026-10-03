"""274 §5: Theorem U' core enclosure -- SKELETON (float, IND; the rigorous upgrade points are marked RIG-TODO).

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
if TRACE:
    tj = json.load(open(TRACE)); AJ = {d['k']: d['A'] for d in tj['per_k']}; GJ = {d['k']: d['gamma'] for d in tj['per_k']}
    # RIG-TODO: profiles from the arc trace (trace242 f(theta)); Gaussian+twist stand-in until then
else:
    AJ = {1: A1, 2: 0.0}; GJ = {1: 4.75e-3 if OM > 0.45 else 3.83e-3, 2: kap(2)}
def prof(j):
    p = np.exp(-eta**2/4 + 1j*THETA*eta**2) * (eta if (j % 2 == 0) else 1.0)   # Fix(S): odd j even profile, even j odd
    return p/math.sqrt(np.sum(np.abs(p)**2*np.exp(BETA*eta**2))*h)
P = {j: prof(j) for j in AJ}
def amp(j, s):
    J = abs(j); a = AJ.get(J, 0.0)*math.exp(-GJ.get(J, 1.0)*s)
    return a
def bs(k, x):     # frozen-x local Biot-Savart kernels (erate.gen): velocity of omega = phi/(x sqrt nu); RIG-TODO nonlocal defect (274 §3)
    a = abs(lam(k).imag) if k != 0 else 0.0; w = math.sqrt(nu*x)
    Dd = np.abs(eta[:, None]-eta[None, :])*w; sg = np.sign(eta[:, None]-eta[None, :]); Ek = np.exp(-a*Dd)
    Kv = -0.5j*np.sign(k)*Ek*w*h/(x*math.sqrt(nu)); Ku = -0.5*sg*Ek*w*h/(x*math.sqrt(nu))
    return Ku, Kv
ks = [0] + [k for k in range(-KC, KC+1) if k != 0]; nb = len(ks); idx = {k: i for i, k in enumerate(ks)}
v = {k: 1.0 for k in ks}                      # graded weights: set from perron274 Perron vector (floored) -- RIG-TODO pass in
wH = np.sqrt(np.exp(BETA*eta**2)*h); wA = np.sqrt(np.exp(eta**2/4)*h)
Wd = np.concatenate([wA] + [wH]*(nb-1))
# k = 0 projector: odd parity (Lemma P) and P_perp (flux mode eta e^{-eta^2/4}), orthogonal in the e^{eta^2/4} weight
_R = np.eye(N)[::-1]; _Po = 0.5*(np.eye(N) - _R); _f = eta*np.exp(-eta**2/4); _wA2 = np.exp(eta**2/4)*h
Pk0 = _Po - np.outer(_f, _f*_wA2)/np.sum(_f*_f*_wA2)
def Bmat(s):
    x = R0+s; w = math.sqrt(nu*x); B = np.zeros((nb*N, nb*N), complex)
    blk = lambda k, l: (slice(idx[k]*N, (idx[k]+1)*N), slice(idx[l]*N, (idx[l]+1)*N))
    eps = E['eps0']*math.sqrt(R0/x)
    B[blk(0, 0)] = (Pk0@(D2 + np.diag(eta/2)@D1 + I)@Pk0 - 0.5*(I-Pk0))/x   # odd class, flux mode eta*G removed (P_perp); RIG-TODO: + eps M, flux border (wr254 L_A)
    for k in ks:
        if k == 0: continue
        Ak, _ = E['gen'](abs(k), x, 1, 1)
        if k < 0: Ak = np.conj(Ak)
        B[blk(k, k)] = Ak + (SIG - kap(k))*I
        c = 1 - eps*G0 - 2*nu*lam(k)
        for l in ks:
            if l == k: continue
            j = k - l
            if l == 0:     # h0 -> k via u_0[h0] . grad xbar_k (streamwise part), weights and e^{-kappa} shifts
                a = amp(k, s)
                if a == 0: continue
                Ku0, _ = bs(0, x); pk = P[abs(k)] if k > 0 else np.conj(P[abs(k)])
                ph = np.exp(1j*lam(k).imag*s - 1j*lam(k).imag*s)  # xbar_k phase cancels the conjugation phase
                B[blk(k, 0)] = -(v[0]/v[k])*np.diag(1/c)@np.diag(lam(k)*a*pk*ph)@(Ku0/(math.sqrt(nu)*x))*math.exp((SIG-kap(k))*s + kap(k)*s)
                continue
            a = amp(j, s)
            if a == 0 or abs(j) not in P: continue
            pj = P[abs(j)] if j > 0 else np.conj(P[abs(j)])
            Kuj, Kvj = bs(j, x); Kul, Kvl = bs(l, x)
            Uj, Vj = Kuj@pj, Kvj@pj                              # u[xbar_j] (per unit amplitude)
            dpj = D1@pj
            ph = np.exp(1j*(lam(j).imag + lam(l).imag - lam(k).imag)*s)
            Lin = np.diag(Uj*lam(l)) + np.diag(Vj)@D1/w + np.diag(lam(j)*pj)@Kul + np.diag(dpj/w)@Kvl
            B[blk(k, l)] = -(v[l]/v[k])*a*ph*np.diag(1/c)@Lin
    for l in ks:                                                   # Reynolds Lipschitz row 0 <- l via xbar_{-l}
        if l == 0 or abs(l) not in P: continue
        a = amp(-l, s)
        if a == 0: continue
        j = -l; pj = P[abs(j)] if j > 0 else np.conj(P[abs(j)])
        Kuj, Kvj = bs(j, x); Kul, Kvl = bs(l, x)
        Lin = np.diag(Kuj@pj*lam(l)) + np.diag(Kvj@pj)@D1/w + np.diag(lam(j)*pj)@Kul + np.diag((D1@pj)/w)@Kvl
        fac = math.sqrt(nu)*x/(x*math.sqrt(nu))**2 * math.exp(-(SIG - kap(l))*s)   # phi_l = v_l e^{(kappa_l - sigma)s} psi_l
        B[blk(0, l)] = (v[l]/v[0])*a*fac*Lin                   # RIG-TODO: P_perp, real part (2Re), window norm D_w vs sup
    return B
def lognorm(B):
    Bw = Wd[:, None]*B/Wd[None, :]; return float(np.max(np.linalg.eigvalsh(0.5*(Bw+Bw.conj().T))))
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
json.dump(res, open(OUT, 'w'), indent=1); print(json.dumps(res))
