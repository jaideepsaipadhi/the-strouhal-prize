"""loop.py -- 184 (item 29): the ring LOOP gain l_k = || E_{e->c} Pi_2 E_{c->e} Pi_1 || directly (the r = ||YX|| of 138, sigma_3 ~ 1 + r).
Core: pol_k16 time-mean linearisation (Dirichlet r=1,R), optional k=1 phase border; exterior: L_w (e1 + chi_w(Ubar-e1)), same grid.
Data: q = D psi (||q|| = ||Py||), core forcing G(chit1 psi); E_ce residual on S1 -> psi_E = G^-1 r -> exterior forcing G(chit2 psi_E)
-> E_ec residual on S2 -> output ||D G^-1 r||.  Lanczos (lower bound) + product y*x for comparison.  FLOAT, IND.
usage: python3 loop.py R hx Nth Om k1 k2 ...   (Om=0 -> orbit's)   env BORD=phase for k=1"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ke_resolvent import ops, thom, fields, interp
import lr_near
RD, hx0, Nth, OmIn = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); ks = [int(v) for v in sys.argv[5:]]
R0, R0P, RA, RB, RCP, RC = 20, 24, 28.9, 34.7, 37, 50
zf = sorted(f for f in os.listdir(HERE) if f.startswith(f'db_orbit_R{RD:g}_') and f.endswith(f'_N{Nth}.npz'))[0]
z = np.load(os.path.join(HERE, zf)); Om = OmIn if OmIn > 0 else float(z['Om']); lr_near.Om = Om
xi0, th0 = z['xi'], z['th']
def smooth(r, a, b):
    t = np.clip((np.log(r)-np.log(a))/np.log(b/a), 0, 1); return 3*t*t-2*t**3
Rg = np.exp(xi0)[:, None]; TH = th0[None, :]; cw = smooth(Rg, RA, RB); PSe = Rg*np.sin(TH)
Fc = fields(xi0, th0, z['PS0'], z['OM0']); Fe = fields(xi0, th0, PSe + cw*(z['PS0']-PSe), cw*z['OM0'])
mk = lambda F: (lambda X, T: tuple(interp(xi0, th0, F[q], np.minimum(X, xi0[-1]), T) for q in ('px', 'pt', 'wx', 'wt')))
n = int(round(np.log(RD)/hx0)); hx = np.log(RD)/n; hth = 2*np.pi/Nth; xi = hx*np.arange(n+1); m = n-1; N = m*Nth
O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
X = np.repeat(xi[1:n], Nth); T = np.tile(hth*np.arange(Nth), m); r = np.exp(X)
D = O['D'].tocsr(); G = (D.T@D).tocsc(); Glu = sla.splu(G)
Gs = lambda v: Glu.solve(v.real) + 1j*Glu.solve(v.imag)
c1 = 1 - smooth(r, RCP, RC); c2 = smooth(r, R0, R0P); t1 = 1 - smooth(r, RA, RB); t2 = 1 - t1
ps1 = z['PS1'][1:n].ravel(); om1 = z['OM1'][1:n].ravel(); Z = np.zeros(N, complex)
print(f"R={RD:g} N={N} Om={Om:.6f}", flush=True)
for k in ks:
    t0 = time.time(); ops_ = {}
    for nm, F, cut in (('c', Fc, c1), ('e', Fe, c2)):
        J11, J12, J21, J22 = lr_near.Jac(mk(F), k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx)
        S = sp.bmat([[J11, J12], [J21, J22]], format='csc').astype(complex); Cut = sp.diags(cut)
        Mc = (J21@Cut - J22@(J11@Cut)).tocsr(); nb = 0
        if nm == 'c' and k == 1 and os.environ.get('BORD') == 'phase':
            b = np.r_[Z, 1j*np.exp(2*X)*om1]; c = np.r_[ps1, Z]; b /= np.linalg.norm(b); c /= np.linalg.norm(c)
            S = sp.bmat([[S, sp.csc_matrix(b[:, None])], [sp.csc_matrix(c.conj()[None, :]), None]], format='csc'); nb = 1
        ops_[nm] = (sla.splu(S.tocsc(), permc_spec='COLAMD'), Mc, cut, nb)
        if nb: BM = b[N:2*N].copy()
    ZETA = os.environ.get('ZETA') == '1' and k == 1 and os.environ.get('BORD') == 'phase'
    if ZETA:   # 105 line 60: A y includes -dOmega(y) C_{chi2} zeta, zeta = X((1-chi1) * Omega-column); its ring residual E_z
        luE, McE, cE, _ = ops_['e']; fz = (1 - c1)*BM; pz = luE.solve(np.r_[Z, fz])[:N]; Ez = McE@pz - cE*fz
    def blk(nm, f):     # forcing f (vorticity rows) -> residual on the cut ring
        if nm == 'c' and ZETA:
            lu, Mc, cut, nb = ops_['c']; s_ = lu.solve(np.r_[Z, f, 0]); t = s_[2*N]
            return Mc@s_[:N] - cut*f + cut*BM*t - t*Ez
        lu, Mc, cut, nb = ops_[nm]; psi = lu.solve(np.r_[Z, f, np.zeros(nb)])[:N]; return Mc@psi - cut*f
    def blkH(nm, w):
        if nm == 'c' and ZETA:
            lu, Mc, cut, nb = ops_['c']; g = np.vdot(cut*BM - Ez, w)   # coefficient of t
            s_ = lu.solve(np.r_[Mc.conj().T@w, Z, g], trans='H'); return s_[N:2*N] - cut*w
        lu, Mc, cut, nb = ops_[nm]; s = lu.solve(np.r_[Mc.conj().T@w, Z, np.zeros(nb)], trans='H'); return s[N:2*N] - cut*w
    Ne = D.shape[0]
    Ic = np.where(t1 > 0)[0]; Ie = np.where(t2 > 0)[0]
    Gc = sla.splu(G[Ic][:, Ic].tocsc()); Ge = sla.splu(G[Ie][:, Ie].tocsc())
    def proj(q, I, lu):
        v = D.T@q; phi = np.zeros(N, complex); w = v[I]; phi[I] = lu.solve(w.real) + 1j*lu.solve(w.imag); return D@phi
    Pc = lambda q: proj(q, Ic, Gc); Pe = lambda q: proj(q, Ie, Ge)
    WN = os.environ.get('NORMW')     # weighted H^-1 pair space: coords = w*(t psi), w = r^{1+alpha} (so ||.|| = ||r^alpha t psi||_{L2(area)})
    if WN:
        al = float(WN); wv = r**(1+al); mc = (t1 > 0).astype(float); me = (t2 > 0).astype(float)
        def Eop(v, th):
            a, bt = mc*v[:N], me*v[N:]
            r_ = blk('c', G@(a/wv)) + blk('e', G@(bt/(th*wv))); pe = Gs(r_)
            return np.r_[mc*wv*t1*pe, th*me*wv*t2*pe]
        def EopH(w, th):
            u, ut = mc*w[:N], me*w[N:]; rb = Gs(wv*t1*u + th*wv*t2*ut)
            return np.r_[mc*(G@blkH('c', rb))/wv, me*(G@blkH('e', rb))/(th*wv)]
        Ne = N
    MF = int(os.environ.get('FILT', '-1'))
    def filt(p):   # remove angular modes |m| <= MF (the moment-bordered part, 116-B)
        if MF < 0: return p
        P = np.fft.fft(p.reshape(m, Nth), axis=1); mm = np.fft.fftfreq(Nth, 1/Nth); P[:, np.abs(mm) <= MF] = 0
        return np.fft.ifft(P, axis=1).ravel()
    def Eop_d(v, th):      # pair (a, b~) with b = b~/th  ->  pair
        a, bt = Pc(v[:Ne]), Pe(v[Ne:]); r_ = blk('c', D.T@a) + blk('e', D.T@(bt/th)); pe = Gs(r_)
        return np.r_[Pc(D@(t1*filt(pe))), th*Pe(D@(t2*pe))]
    def EopH_d(w, th):
        u, ut = w[:Ne], w[Ne:]; rb = Gs(filt(t1*(D.T@u)) + th*t2*(D.T@ut))
        return np.r_[Pc(D@blkH('c', rb)), Pe(D@blkH('e', rb))/th]
    if not WN: Eop, EopH = Eop_d, EopH_d
    def pw(j, th):
        def f(v):
            for _ in range(j): v = Eop(v, th)
            return v
        def fh(w):
            for _ in range(j): w = EopH(w, th)
            return w
        return f, fh
    for th in [float(t) for t in os.environ.get('THETAS', '0.1,1,10').split(',')]:
        res = {}
        for j in [int(t) for t in os.environ.get('POWS', '1,2,3').split(',')]:
            f, fh = pw(j, th); res[j] = lr_near.lanczos(f, fh, 2*Ne, tol=2e-3, itmax=50)
        MM = int(os.environ.get('MORD', '3'))
        def S(v):
            acc = v.copy(); cur = v
            for j in range(1, MM): cur = -Eop(cur, th); acc = acc + cur
            return acc
        def SH(w):
            acc = w.copy(); cur = w
            for j in range(1, MM): cur = -EopH(cur, th); acc = acc + cur
            return acc
        s3 = lr_near.lanczos(S, SH, 2*Ne, tol=2e-3, itmax=50)
        print(f"k={k:3d} th={th:7.3g}: " + ' '.join(f'||E^{j}||={v:.3g}' for j, v in res.items()) + f"  sigma_{MM}={s3:.4g}   [{time.time()-t0:.0f}s]", flush=True)
