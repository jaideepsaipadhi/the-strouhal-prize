"""320: c_N := N0(w_R)/A1^2 for a given orbit, from the orbit's own k != 0 street data at x >= R0 (254 sec 3-4, 277 sec 1a).

w_R = K*(omega_R 1_{x>=R0}); its k = 0 deficit profile phi_R solves the group-A far operator (OU part)
    phi_tau = phi_ee + (eta/2) phi_e + phi + S,   S = nu^{1/2} x^2 q,   q = sum_{k>=1} 2 Re( u_k . grad conj(omega_k) ),  tau = ln(x/R0)
(k = 0 forcing contains ONLY diagonal pairs (k, -k): the cross terms u_k.grad omega_{-k'} sit in harmonic k - k' != 0.)
Street: omega_k(x, eta) = e^{-gam_k (x - R0)} e^{i Im lam_k (x-R0)} phihat_k(eta) / (x sqrt nu),  phihat_k := R0 sqrt(nu) omega_k(r = R0, eta)
        (measured from the orbit ring, trace232 element polynomials; frozen profile; gam_k from trace242 JSON);  u_k by frozen-x local-alpha BS.
Outputs (per orbit, absolute and per A1^2, A1 := ||phihat_1||_{H_1/8}):
   N0 = sup_tau ||phi_R||_w,  N1 = sup_tau ||d_eta phi_R||_w,  rho = sqrt(N1/N0),  D_w(S),
   chain bounds:  n0 D_w (254 sec 4.1, Theorem-A gain)   and   Duhamel  C_sg * int ||S||_w dtau   (320 sec 2),
   both for MODE exact (measured phases) and MODE mod (modulus majorant, phases discarded).
Rigor: lam_k, alpha_k, A_k-normalisation in arb (python-flint); ring values from arb element polys (as 232/242);
       everything else float -> IND: frozen profile, ring-arc ~ line x = R0, eta-tail beyond ETA set to 0, FD/CN march, no eps*M in L.
usage:
   GAL_R=300 OMP_NUM_THREADS=1 python3 cn320.py ORBIT.npz D --trace TRACE.json [--K 6] [--ETA 11] [--n 561] [--dt 0.008] [--T 3.2]
   python3 cn320.py --model --trace TRACE.json D          (no orbit: Gaussian profiles of norm A_k from the JSON; plumbing / model check)"""
import sys, os, json, math, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
ap = argparse.ArgumentParser()
ap.add_argument('orbit', nargs='?'); ap.add_argument('D', type=float)
ap.add_argument('--trace', required=True); ap.add_argument('--model', action='store_true')
ap.add_argument('--K', type=int, default=6); ap.add_argument('--ETA', type=float, default=None)
ap.add_argument('--n', type=int, default=561); ap.add_argument('--E', type=float, default=14.0)
ap.add_argument('--dt', type=float, default=0.008); ap.add_argument('--T', type=float, default=3.2)
ap.add_argument('--n0', type=float, default=5.26)
ap.add_argument('--gam', default='', help='TEST ONLY: k:gamma,... overrides (e.g. 1:3.96e-3)')
a = ap.parse_args()
if a.model and a.orbit and not a.orbit.endswith('.npz'):
    a.D, a.orbit = float(a.orbit), None
tr = json.load(open(a.trace)); pk = {int(d['k']): d for d in tr['per_k']}
if a.ETA is None: a.ETA = float(tr.get('ETA', 11.0))      # match the trace's eta-cut so A1 is the same object
nu = 2/65; beta = 0.125
try:
    from flint import acb, arb
    def lam_arb(k, Om):
        z = (1 - (1 + acb(0, 4*nu*k*Om)).sqrt())/(2*nu); al = (-(z*z)).sqrt()
        if al.real < 0: al = -al
        return z, al
    ARB = True
except ImportError:
    ARB = False

# ---------------- street profiles phihat_k(eta) at r = R0 ----------------
if not a.model:
    A232 = os.path.join(SC, 'a232'); src = open(os.path.join(A232, 'trace232.py')).read()
    pre = src.split("col = [at(xv)")[0]
    argv0 = sys.argv; sys.argv = ['trace232.py', a.orbit, '1.0']
    g = {'__file__': os.path.join(A232, 'trace232.py'), '__name__': 't232'}
    exec(compile(pre, 'trace232_prefix', 'exec'), g); sys.argv = argv0
    R, Kor, om, mmv, Om = float(g['R']), g['K'], g['om'], g['mm'][0], float(g['Om'])
    rad_ring = float(np.max(g['er']))
else:
    R, Om, Kor, rad_ring = float(tr['R']), float(tr['Omega']), max(pk), 0.0
Kuse = min(a.K, Kor, max(pk))
if abs(R - float(tr['R'])) > 1e-9: print(f"WARNING: orbit R {R} != trace R {tr['R']}")
n, E = a.n, a.E; eta = np.linspace(-E, E, a.n); de = eta[1] - eta[0]
wgt = np.where(np.abs(eta) <= 6, np.exp(eta**2/4), np.exp(9.0)*(np.abs(eta)/6)**6.92)        # group-A weight
hb = np.exp(beta*eta**2)
def nrm(f, w=wgt): return math.sqrt(float(np.sum(np.abs(f)**2*w)*de))
sR = math.sqrt(nu*R)
prof = {}
for k in range(1, Kuse+1):
    if a.model:
        c = 1/math.sqrt(float(np.sum(np.exp(-eta**2/2)*hb)*de)); A = float(pk[k]['A'])
        ph = A*c*np.exp(-eta**2/4) + 0j; php = -eta/2*ph
    else:
        inside = np.abs(eta) <= a.ETA
        th = np.arcsin(np.clip(eta*sR/R, -1, 1))
        Ek = np.exp(1j*np.outer(th, mmv)); ck = om[k+Kor]
        ph = R*math.sqrt(nu)*(Ek @ ck); dth = sR/(R*np.cos(th))
        php = R*math.sqrt(nu)*((Ek*(1j*mmv)[None, :]) @ ck)*dth
        ph = np.where(inside, ph, 0); php = np.where(inside, php, 0)      # eta-tail beyond ETA dropped (IND, flagged)
    prof[k] = (ph, php)
A1 = nrm(prof[1][0], hb)
print(f"R0 = {R}  Omega = {Om:.6f}  D = {a.D}  K used = {Kuse}  mode = {'MODEL (Gaussian profiles)' if a.model else 'orbit ring'}  ring radius {rad_ring:.1e}")
print(f"A1 = ||phihat_1||_H1/8 = {A1:.6g}   (trace JSON A1 = {float(pk[1]['A']):.6g}; must agree if the JSON was made with BETA=0.125)")
for k in range(1, Kuse+1):
    ph = prof[k][0]; tail = nrm(ph*(np.abs(eta) > 6), hb)/max(nrm(ph, hb), 1e-300)
    print(f"  k={k} A_k {nrm(ph, hb):.4e}  A_k/A1 {nrm(ph, hb)/A1:.3e}  gam_k {float(pk[k]['gamma']):.4e}  ||phihat||_w {nrm(ph):.4e}  tail(|eta|>6) frac {tail:.2e}")

# ---------------- per-k street quantities ----------------
st = {}
for k in range(1, Kuse+1):
    gam = float(pk[k]['gamma'])
    ov = dict(t.split(':') for t in a.gam.split(',') if t)
    if str(k) in ov: gam = float(ov[str(k)]); print(f'  TEST override gam_{k} = {gam}')
    if ARB:
        lz, al = lam_arb(k, Om); lam = complex(float(lz.real.mid()), float(lz.imag.mid())); alpha = complex(float(al.real.mid()), float(al.imag.mid()))
    else:
        lam = (1 - np.sqrt(1 + 4j*nu*k*Om))/(2*nu); alpha = np.sqrt(-lam**2); alpha = alpha if alpha.real > 0 else -alpha
    st[k] = (gam, -gam + 1j*lam.imag, alpha)
    if not (gam > 0): print(f"  k={k}: gamma <= 0 -> street not decaying; c_N INFINITE in this model"); sys.exit(1)

def source(x, MODE):
    s = math.sqrt(nu*x); y = s*eta; q = np.zeros(n)
    for k in range(1, Kuse+1):
        gam, lamx, alpha = st[k]; ph, php = prof[k]; Ax = math.exp(-gam*(x - R))
        om = Ax*ph/(x*math.sqrt(nu)); omy = Ax*php/(x*math.sqrt(nu))/s
        Kk = np.exp(-alpha*np.abs(y[:, None]-y[None, :]))/(2*alpha)
        psi = Kk @ om*(s*de); psiy = (-np.sign(y[:, None]-y[None, :])*alpha*Kk) @ om*(s*de)
        u1, v1 = psiy, -lamx*psi
        if MODE == 'exact': q += 2*np.real(u1*np.conj(lamx)*np.conj(om) + v1*np.conj(omy))
        else: q += np.sign(eta)*2*(np.abs(u1)*abs(lamx)*np.abs(om) + np.abs(v1)*np.abs(omy))
    return math.sqrt(nu)*x*x*q

# OU operator, CN, Dirichlet at +-E
main = -2/de**2 + 1.0; up_ = 1/de**2 + eta/(4*de); lo_ = 1/de**2 - eta/(4*de)
Lm = np.diag(np.full(n, main)) + np.diag(up_[:-1], 1) + np.diag(lo_[1:], -1); Lm[0, :] = 0; Lm[-1, :] = 0
I = np.eye(n); dt = a.dt; nt = int(a.T/dt)
Ainv = np.linalg.inv(I - dt/2*Lm); Bm = I + dt/2*Lm
# log-norm of L in the weighted inner product, on the odd subspace (C_sg := sup_t ||e^{tL}||_w <= e^{max(mu,0) T})
Wh = np.sqrt(wgt); Ls = Wh[:, None]*Lm/Wh[None, :]; Ls = Ls[1:-1, 1:-1]; m = n - 2
P = np.zeros((m, m//2))                                  # odd basis (n odd grid symmetric)
for j in range(m//2): P[j, j] = -1/math.sqrt(2); P[m-1-j, j] = 1/math.sqrt(2)
Lo = P.T @ Ls @ P; muL = float(np.linalg.eigvalsh((Lo + Lo.T)/2).max())
from scipy.linalg import expm
specb = float(np.linalg.eigvals(Lo).real.max())
Csg = max(1.0, max(float(np.linalg.norm(expm(t*Lo), 2)) for t in (0.25, 0.5, 1, 2, 4, 8, 16, 32, 64)))   # sup_t ||e^{tL}||_w (FD, IND)

res = {}
for MODE in ('exact', 'mod'):
    phi = np.zeros(n); Sprev = None; Sw = []; N0 = N1 = 0.0
    for it in range(nt+1):
        x = R*math.exp(it*dt); S = source(x, MODE); Sw.append(nrm(S))
        if it > 0: phi = Ainv @ (Bm @ phi + dt/2*(S + Sprev))
        Sprev = S
        N0 = max(N0, nrm(phi)); N1 = max(N1, nrm(np.gradient(phi, de)))
    Sw = np.array(Sw); win = int(round(1/dt))
    Dw = max(math.sqrt(float(np.sum(Sw[i:i+win]**2))*dt) for i in range(0, max(len(Sw)-win, 1)))
    L1 = float(np.trapezoid(Sw, dx=dt)); tailfrac = Sw[-1]/Sw.max()
    res[MODE] = dict(N0=N0, N1=N1, rho=math.sqrt(N1/N0) if N0 > 0 else float('nan'), Dw=Dw, L1=L1,
                     cN=N0/A1**2, cN_chain=a.n0*Dw/A1**2, cN_duh=Csg*L1/A1**2, Sw_end_over_max=float(tailfrac))
print(f"\nOU on odd subspace, group-A weight (FD): log-norm {muL:.3e}, spectral bound {specb:.1e}, C_sg = sup_t||e^(tL)||_w = {Csg:.6f}  (pure Gaussian weight: exactly 1)")
print(f"{'':6s} {'N0':>10s} {'N1':>10s} {'rho':>7s} {'D_w(S)':>10s} {'int||S||':>10s} | {'c_N direct':>10s} {'c_N chain':>10s} {'c_N Duhamel':>11s}")
for MODE, r in res.items():
    print(f"{MODE:6s} {r['N0']:10.4e} {r['N1']:10.4e} {r['rho']:7.3f} {r['Dw']:10.4e} {r['L1']:10.4e} | {r['cN']:10.4f} {r['cN_chain']:10.4f} {r['cN_duh']:11.4f}")
print("thresholds (au315 at A1(300)=0.2228): c_N <= 3.79 (target 0.0633), 5.46 (cap 0.0911).  ALL ENTRIES IND.")
print("next: python3 a315/au315.py verdict --cN <c_N> --rho <rho> --trace <trace.json>")
out = dict(orbit=a.orbit, trace=os.path.basename(a.trace), R=R, Omega=Om, D=a.D, K=Kuse, A1=A1, muL=muL, Csg=Csg,
           n=a.n, dt=a.dt, T=a.T, ETA=a.ETA, model=a.model, res=res)
fn = os.path.join(HERE, f"cn320_{os.path.splitext(os.path.basename(a.orbit or a.trace))[0]}{'_model' if a.model else ''}_ETA{a.ETA:g}.json")
json.dump(out, open(fn, 'w'), indent=1); print('wrote', fn)
