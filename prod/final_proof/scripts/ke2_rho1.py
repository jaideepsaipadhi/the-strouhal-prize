"""108 task 1 (INDICATIVE float): FD rho1(k) = ||grad L_k(Ubar)^{-1}||_{H->L2} (and rho0 in the same run) on the
steady Re=65 proxy Ubar (ke_base65.npz), same discretisation as ke_resolvent.py (psi-omega, log-polar, Thom, Dirichlet
psi=psi_r=0 at r=1 and r=Rc).  For v = curl^perp psi with v=0 on the boundary: ||grad v||_2 = ||omega'||_2, so
rho1 = sigma_max( diag(r) * omega-block * S^{-1} * [0; D^T] )  (wall/outer Thom omega included with trapezoid weight 1/2).
Compared with: Lemma 3L rho1 (85, PROVED formula, proxy sups), Lemma 2 from FD rho0, whole-plane Oseen symbol at U=1 and U=Umax.
usage: python3 ke2_rho1.py Rc hx Nth Om k1 k2 ...
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ke_resolvent import ops, thom, fields, interp
from ke_threshold import rho_oseen
nu = 2/65

def build(Ufun, k, Rc, hx, Nth, Om):
    n = int(round(np.log(Rc)/hx)); hx = np.log(Rc)/n; hth = 2*np.pi/Nth
    xi = hx*np.arange(n+1); m = n-1; N = m*Nth
    O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
    X = np.repeat(xi[1:n], Nth); T = np.tile(hth*np.arange(Nth), m)
    px, pt, wx, wt = Ufun(X, T); w = k*Om; Lap = O['Dxx'] + O['Dtt']
    J11 = sp.diags(np.exp(-2*X))@Lap; J12 = sp.identity(N)
    J21 = sp.diags(wx)@O['Dt'] - sp.diags(wt)@O['Dx'] + sp.diags(pt)@Bx - nu*Bxx
    J22 = sp.diags(1j*w*np.exp(2*X)) + sp.diags(pt)@O['Dx'] - sp.diags(px)@O['Dt'] - nu*Lap
    S = sp.bmat([[J11, J12], [J21, J22]], format='csc').astype(complex)
    D = O['D'].astype(complex)
    # outputs: rho0 -> D psi ; rho1 -> r*omega (interior) + wall/outer Thom omega (weight sqrt(1/2) r)
    Q0 = sp.hstack([D, sp.csr_matrix((D.shape[0], N))]).tocsr()
    rows_in = sp.hstack([sp.csr_matrix((N, N)), sp.diags(np.exp(X))])
    w0 = -2*np.exp(-2*xi[0])/hx**2; wn = -2*np.exp(-2*xi[n])/hx**2
    i0 = np.arange(Nth); i1 = (m-1)*Nth + np.arange(Nth)
    Wb = sp.csr_matrix((np.r_[w0*np.exp(xi[0])*np.ones(Nth), wn*np.exp(xi[n])*np.ones(Nth)]/np.sqrt(2),
                        (np.arange(2*Nth), np.r_[i0, i1])), shape=(2*Nth, 2*N))
    Q1 = sp.vstack([rows_in, Wb]).tocsr().astype(complex)
    return S, D, Q0, Q1, N

def smax(lu, D, Q, N, tol=1e-3, it_max=40):
    Z = np.zeros(N, complex)
    mv = lambda y: Q@lu.solve(np.r_[Z, D.T@y])
    rmv = lambda z: D.conj()@lu.solve(Q.conj().T@z, trans='H')[N:]
    rng = np.random.default_rng(0); q = rng.standard_normal(D.shape[0]) + 0j; q /= np.linalg.norm(q)
    Qs = [q]; al = []; be = []; qp = 0*q; b = 0.0; est = []
    for it in range(it_max):
        z = rmv(mv(Qs[-1])); a = np.vdot(Qs[-1], z).real; z = z - a*Qs[-1] - b*qp
        for qq in Qs: z -= np.vdot(qq, z)*qq
        al.append(a); b = np.linalg.norm(z); be.append(b)
        Tm = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1); est.append(np.sqrt(np.linalg.eigvalsh(Tm).max()))
        if len(est) > 3 and abs(est[-1]-est[-2]) < tol*est[-1]: break
        qp = Qs[-1]; Qs.append(z/b)
    return est[-1]

def lemma3L(xi, th, PS, OM, Om, k, Uff=1.0, gff=0.02):
    F = fields(xi, th, PS, OM); r = np.exp(xi)[:, None]; hx = xi[1]-xi[0]; hth = th[1]-th[0]
    ur = F['pt']/r; ut = -F['px']/r
    d_x = lambda A: np.gradient(A, hx, axis=0, edge_order=2)/r
    d_t = lambda A: (np.roll(A, -1, 1) - np.roll(A, 1, 1))/(2*hth)/r
    A11 = d_x(ur); A12 = d_t(ur) - ut/r; A21 = d_x(ut); A22 = d_t(ut) + ur/r
    sig = np.sqrt(((A11-A22)/2)**2 + ((A12+A21)/2)**2).ravel(); gam = (np.abs(A21-A12)/2).ravel(); u = np.hypot(ur, ut).ravel()
    sig = np.r_[sig, gff/2]; gam = np.r_[gam, gff]; u = np.r_[u, Uff]
    S = np.geomspace(1e-3, 30, 300); b0 = b1 = np.inf
    for e in (0.3, 0.5, 0.7, 0.85, 0.95):
        c = np.array([(sig + s*gam + s*s*u*u/(4*e*nu)).max() for s in S]); mm = S*k*Om - c; ok = mm > 0
        if ok.any():
            b0 = min(b0, (np.sqrt(1+S[ok]**2)/mm[ok]).min()); b1 = min(b1, (np.sqrt(1+S[ok]**2)/(2*np.sqrt((1-e)*nu*mm[ok]))).min())
    return b0, b1, sig.max(), u.max()

if __name__ == '__main__':
    Rc, hx, Nth, Om = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); ks = [int(v) for v in sys.argv[5:]]
    z = np.load(os.path.join(HERE, os.environ.get('KE_BASE', 'ke_base65.npz'))); xi, th, PS, OM = z['xi'], z['th'], z['PS'], z['OM']
    F = fields(xi, th, PS, OM)
    Ufun = lambda X, T: tuple(interp(xi, th, F[q], X, T) for q in ('px', 'pt', 'wx', 'wt'))
    for k in ks:
        t0 = time.time(); S, D, Q0, Q1, N = build(Ufun, k, Rc, hx, Nth, Om); lu = sla.splu(S, permc_spec='COLAMD')
        r0 = smax(lu, D, Q0, N); r1 = smax(lu, D, Q1, N)
        L0, L1, Gs, Um = lemma3L(xi, th, PS, OM, Om, k)
        l2 = np.sqrt((r0 + Gs*r0**2)/nu)
        o0, o1 = rho_oseen(k*Om); o0u, o1u = rho_oseen(k*Om, Um)
        print("Rc=%g hx=%g Nth=%d Om=%.3f k=%d: FD rho0=%.4f rho1=%.4f | L3L rho0=%.4f rho1=%.4f (L3L/FD: %.2f, %.2f) | Lemma2(FD rho0) rho1=%.3f | Oseen U=1 rho0=%.4f rho1=%.4f ; U=%.2f rho1=%.4f | 1/(nu k Om)=%.3f [N=%d %.0fs]" % (
            Rc, hx, Nth, Om, k, r0, r1, L0, L1, L0/r0, L1/r1, l2, o0, o1, Um, o1u, 1/(nu*k*Om), N, time.time()-t0), flush=True)
