"""D2 / 48_D2_EP: transient growth of the deflated error operator E_DEF in proof-like norms, and what a
diagonal rescaling can or cannot do.   usage:  SPEC_CORE_DIR=<rdeal-patched core> python3 d2p_measure.py N K m [pmax=8] [rhoX=1.0]
State: as d2_majorant.py (old orbit prolonged, S-projected).  Everything dense (sandbox).
Norms measured on E^p (p = 1..pmax):
  2      : spectral norm, unit core variables (what 36/d2_majorant report)
  X      : the proof-norm proxy  ||v||_X = sum_k w_k max_{i in block k} W(x_i)|v_i|,  w_k = rhoX^k (1+k), border weight 1.
           Induced norm = max_q w_q^-1 sum_k w_k ||[E^p]_kq||_{inf,W}.   (core coords = nodal pairs /sqrt2: within sqrt2 of nodal sup)
  Dopt   : inf over ALL positive diagonal D of ||D E^p D^-1||_inf = Perron root rho(|E^p|)   (lower bound for any diagonal rescaling,
           in particular any harmonic/radial/field weighting; also the best such certificate one could hope for).
  Dfam   : best member of the 4-parameter family D = W^a * beta^k * s^[field=psi] * t^[border]  (Nelder-Mead on log params).
Plus the singular-value profile of E^p (Schur/low-rank diagnostic)."""
import sys, os, time, numpy as np, scipy.optimize as so
HERE = os.path.dirname(os.path.abspath(__file__))
CORE = os.environ.get('SPEC_CORE_DIR')
assert CORE and os.path.exists(os.path.join(CORE, 'spec_core.py')), 'set SPEC_CORE_DIR to the rdeal-patched core'
sys.path.insert(0, HERE); sys.path.insert(0, CORE)
import spec_core, spec_newton as SN
assert getattr(spec_core.Spec, 'RDEALIAS', False), 'core is NOT rdeal-patched'
import lowk_lib as L
N, K, m = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
pmax = int(sys.argv[4]) if len(sys.argv) > 4 else 8; rhoX = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
ORB = os.environ.get('ORB', '/root/cyl/prod/orbit65_N24_Np25_K2.npy')
S0 = spec_core.Spec(24, 25, 2); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x = spec_core.prolong(S0, np.load(ORB), S)
R1 = float(os.environ.get('R1', 0))
if R1 > 0:      # lowk_test synthetic state (36 section 0): |om_1| = R1|om_0|, |om_2| = |om_1|, then x0.45 per step; k=1/k=2 shapes
    p_, o_, Dg, Om, Re = S.unpack(x); Hp, Ho = np.fft.fft(p_, axis=0)/S.NT, np.fft.fft(o_, axis=0)/S.NT; kl = list(S.kt)
    mx = lambda h: np.abs(h).max(); w0 = mx(Ho[0])
    sh = {1: (Hp[1]/mx(Ho[1]), Ho[1]/mx(Ho[1])), 0: (Hp[2]/mx(Ho[2]), Ho[2]/mx(Ho[2]))}
    for k in range(1, K+1):
        amp = R1*w0*(1 if k == 1 else 0.45**(k-2)); fp, fo = sh[k % 2]; e = np.exp(1j*0.7*k)
        for H, f in ((Hp, fp), (Ho, fo)): H[kl.index(k)] = amp*f*e; H[kl.index(-k)] = np.conj(amp*f*e)
    x = S.pack(np.real(np.fft.ifft(Hp*S.NT, axis=0)), np.real(np.fft.ifft(Ho*S.NT, axis=0)), Dg, Om, 65.0)
    print("state: lowk synthetic r1=%.3f" % R1)
else: print("state: raw old orbit (as d2_majorant; r1 ~ 0.34)")
x = SN.S_proj(S, x)
o = S.unpack(x)[1]; Ho = np.fft.fft(o, axis=0)/S.NT; w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
t0 = time.time(); D = L.build(S, x, ph); Jb = L.bordered(D); BJ = L.BlockSolver(D, 0); n = D['n']; Nn = n+3
print("N%d K%d m=%d  n=%d  build %.0fs" % (N, K, m, n, time.time()-t0), flush=True)

# ---- per-unknown metadata: harmonic k, field, radial node -> W(x) ----
pc = D['pc']; kof = np.zeros(Nn, int); fld = np.zeros(Nn, int); Wv = np.ones(Nn); brd = np.zeros(Nn, bool); brd[n:] = True
M_ = (S.Np-1)//2
for k in range(K+1):
    sg = -(-1)**(k % 2); per = (1 if sg == 1 else 0) + M_           # core columns per radial node
    cm = pc.cm[k]; assert cm == S.Nx*per
    for part in ((0,) if k == 0 else (0, 1)):
        base = D['off'][k] + part*2*cm
        for f in range(2):
            for i in range(S.Nx):
                sl = slice(base + f*cm + i*per, base + f*cm + (i+1)*per)
                kof[sl] = k; fld[sl] = f
                # W^2 = (1+|x|)(1+s), s = |x| - x1 ; take the max over the node pair's angles (conservative for sup-ratio use: we
                # only need a representative; the pair +-phi_j has equal W since x1 = r cos phi is even)
                r = S.r[i]; js = np.arange(0 if sg == 1 else 1, M_+1); x1 = r*np.cos(S.phi[js])
                Wv[sl] = np.sqrt((1+r)*(1+r-x1))
wk = np.array([rhoX**kk*(1+kk) for kk in range(K+1)])
blocks = [np.where((kof == k) & ~brd)[0] for k in range(K+1)]
blocks[0] = np.r_[blocks[0], np.arange(n, Nn)]

def Xnorm(A, Wd=Wv):
    """induced norm of A in sum_k w_k sup_{block k} Wd|v|  (border folded into k=0)."""
    B = np.abs(A) * Wd[:, None] / Wd[None, :]
    rs = np.zeros((K+1, Nn))                                       # rs[k, j] = sum_{i in block k} ... no: need max_i row sums per col-block
    best = 0.0
    for q, bq in enumerate(blocks):
        tot = 0.0
        for k, bk in enumerate(blocks):
            tot += wk[k] * B[np.ix_(bk, bq)].sum(1).max()
        best = max(best, tot/wk[q])
    return best

def perron(A, it=600):
    """rho(|A|) = inf_D ||D A D^-1||_inf.  Returns (power-iteration estimate, rigorous-in-exact-arith upper bound max_i (|A|v)_i/v_i
    for the strictly positive v = power vector + 1e-6 floor; hi is itself ||D A D^-1||_inf for D = diag(1/v))."""
    B = np.abs(A); v = np.ones(B.shape[0]); lam = 0
    for _ in range(it):
        u = B @ v; lam2 = u.max()/v.max(); v = u/u.max() + 1e-6
        if abs(lam2-lam) < 1e-8*lam2: break
        lam = lam2
    return lam2, (B @ v / v).max()                                                     # Collatz-Wielandt bracket of rho(|A|)

def fam_norm(A, th):
    a, lb, ls, lt = th
    d = Wv**a * np.exp(lb*kof) * np.exp(ls*fld) * np.exp(lt*brd)
    return np.abs(A * d[:, None] / d[None, :]).sum(1).max()

for mm in ([m] if os.environ.get('SKIPBJ') else [0, m]):
    t = time.time()
    if mm == 0: Eop = lambda v: v - BJ.solve(Jb @ v); nm = 'BJ'
    else: Eo, nc, _ = L.deflation_E(D, Jb, BJ, mm); Eop = Eo.matvec; nm = 'DEF m=%d' % mm
    E = np.column_stack([Eop(np.eye(Nn, 1, -c).ravel()) for c in range(Nn)])
    if os.environ.get('SAVE'): np.savez(os.environ['SAVE'], E=E, Jb=Jb, kof=kof, fld=fld, Wv=Wv, brd=brd, wk=wk, off=np.array(D['off']), sz=np.array(D['sz']), n=n)
    SIM = os.environ.get('SIM', '')
    if SIM:      # similarity E -> S E S^-1 : 'P' = bordered block-Jacobi (residual-of-smoother frame), 'J' = bordered Jacobian (residual frame)
        Pb = Jb.copy()
        if SIM == 'P':
            for k in range(K+1):
                for q in range(K+1):
                    if k != q: Pb[D['off'][k]:D['off'][k]+D['sz'][k], D['off'][q]:D['off'][q]+D['sz'][q]] = 0
        Sinv = np.linalg.inv(Pb); E = Pb @ E @ Sinv; nm += ' [SIM=%s, cond2=%.1e]' % (SIM, np.linalg.norm(Pb, 2)*np.linalg.norm(Sinv, 2))
    ev = np.linalg.eigvals(E); rE = np.abs(ev).max()
    # K x K block majorant in the X-proxy norm (the cheap certificate shape): Mb[k,q] = w_k/w_q ||E_kq||_{inf,W}
    Bw = np.abs(E) * Wv[:, None] / Wv[None, :]
    Mb = np.array([[wk[k]/wk[q]*Bw[np.ix_(bk, bq)].sum(1).max() for q, bq in enumerate(blocks)] for k, bk in enumerate(blocks)])
    print("  block majorant: rho(Mb)=%.3e  max colsum(Mb)=%.3e  colsum(Mb^8)=%.3e" % (np.abs(np.linalg.eigvals(Mb)).max(), Mb.sum(0).max(),
          np.linalg.matrix_power(Mb, 8).sum(0).max()), flush=True)
    print("\n[%s] dense E %.0fs  rho(E)=%.4f  #|lam|>1: %d" % (nm, time.time()-t, rE, (np.abs(ev) > 1).sum()), flush=True)
    print("  p   ||E^p||_2    ||E^p||_X  [W=1]     ||E^p||_inf  rho(|E^p|)[Dopt]  Dfam(best a,b,s,t)        sv: s1 s10 s100 #s>1e-3", flush=True)
    P = np.eye(Nn); th = np.zeros(4)
    for p in range(1, pmax+1):
        P = E @ P
        n2 = np.linalg.norm(P, 2); nX = Xnorm(P); nX1 = Xnorm(P, np.ones(Nn)); ni = np.abs(P).sum(1).max()
        plo, phi_ = perron(P)
        if Nn < 1500 and not os.environ.get('NOFAM'): r = so.minimize(lambda z: np.log(fam_norm(P, z)), th, method='Nelder-Mead', options=dict(maxiter=300, xatol=1e-3, fatol=1e-4)); th = r.x
        else: r = so.OptimizeResult(fun=np.log(fam_norm(P, th)))
        sv = np.linalg.svd(P, compute_uv=False) if Nn <= 1500 or p in (1, 4, pmax) else None
        svs = ("%.1e %.1e %.1e %d" % (sv[0], sv[9], sv[min(99, len(sv)-1)], (sv > 1e-3).sum())) if sv is not None else "-"
        print("  %-2d  %.3e   %.3e [%.2e]  %.3e   %.3e..%.3e   %.3e (%.2f %.2f %.2f %.2f)   %s" % (
            p, n2, nX, nX1, ni, plo, phi_, np.exp(r.fun), *th, svs), flush=True)
    print("  [%s] wall %.0fs" % (nm, time.time()-t), flush=True)
