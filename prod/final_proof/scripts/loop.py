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
    def blk(nm, f):     # forcing f (vorticity rows) -> residual on the cut ring
        lu, Mc, cut, nb = ops_[nm]; psi = lu.solve(np.r_[Z, f, np.zeros(nb)])[:N]; return Mc@psi - cut*f
    def blkH(nm, w):
        lu, Mc, cut, nb = ops_[nm]; s = lu.solve(np.r_[Mc.conj().T@w, Z, np.zeros(nb)], trans='H'); return s[N:2*N] - cut*w
    Pi = lambda t, psi: G@(t*psi)
    def mv(q):          # q (edges) -> output edges
        f1 = Pi(t1, Gs(D.T@q)); r1 = blk('c', f1); f2 = Pi(t2, Gs(r1)); r2 = blk('e', f2); return D@Gs(r2)
    def rmv(v):
        w2 = Gs(D.T@v); g2 = blkH('e', w2); w1 = Gs(t2*(G@g2)); g1 = blkH('c', w1); return D@Gs(t1*(G@g1))
    lk = lr_near.lanczos(mv, rmv, D.shape[0], tol=1e-3, itmax=60)
    print(f"k={k:3d} {'(phase border)' if (k==1 and os.environ.get('BORD')=='phase') else '':15s} loop l_k = ||E_ec Pi2 E_ce Pi1|| = {lk:.4g}   [{time.time()-t0:.0f}s]", flush=True)
