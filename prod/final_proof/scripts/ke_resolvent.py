"""85 (A1 part 1), INDICATIVE float: rho0(k) = ||L_k(Ubar)^{-1}||_{H->H} for a proxy Ubar.
Proxy Ubar: (i) steady symmetric NS base flow at Re=65 (computed here, FD psi-omega, log-polar), or (ii) potential flow.
Disturbance problem on 1<r<Rc, psi'=psi'_r=0 at both ends (Thom), 2nd-order FD in (xi=log r, theta).
H-norm = Dirichlet integral of the stream function (conformally invariant); forcing f = curl^perp chi, chi=0 on both circles.
rho0 = sigma_max(D X D^T), X = psi-block of the inverse (see 85 section 4).
usage: python3 ke_resolvent.py [flow=steady|potential] [Rc] [hxi] [Nth] k1 k2 ...
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, time, os
from scipy.interpolate import RegularGridInterpolator
nu, Om = 2/65, 0.42
HERE = os.path.dirname(os.path.abspath(__file__))

def ops(n, Nth, hx, hth):
    m = n - 1
    I_x = sp.identity(m); I_t = sp.identity(Nth)
    e = np.ones(m)
    Dx = sp.diags([-e[1:], e[1:]], [-1, 1])/(2*hx)            # Dirichlet zero ends
    Dxx = sp.diags([e[1:], -2*e, e[1:]], [-1, 0, 1])/hx**2
    et = np.ones(Nth)
    Dt = sp.diags([-et[1:], et[1:]], [-1, 1]).tolil(); Dt[0, Nth-1] = -1; Dt[Nth-1, 0] = 1; Dt = Dt.tocsr()/(2*hth)
    Dtt = sp.diags([et[1:], -2*et, et[1:]], [-1, 0, 1]).tolil(); Dtt[0, Nth-1] = 1; Dtt[Nth-1, 0] = 1; Dtt = Dtt.tocsr()/hth**2
    K = lambda A, B: sp.kron(A, B, format='csr')
    # forward-difference gradient for the energy form E = D^T D (psi = 0 at i=0,n)
    Fx = (sp.diags([-np.ones(m), np.ones(m)], [0, -1], shape=(m+1, m)))/hx
    Ft = (sp.diags([-et, et[1:]], [0, 1]).tolil()); Ft[Nth-1, 0] = 1; Ft = Ft.tocsr()/hth
    Dgrad = sp.vstack([K(Fx, I_t), K(I_x, Ft)]).tocsr()
    return dict(Dx=K(Dx, I_t), Dxx=K(Dxx, I_x.shape and I_t), Dt=K(I_x, Dt), Dtt=K(I_x, Dtt), D=Dgrad, m=m)

def thom(n, Nth, hx, xi, outer=True):
    """boundary omega from psi_1 / psi_{n-1}: contributions to Dx(omega) and Dxx(omega) at rows i=1, n-1."""
    m = n - 1; N = m*Nth
    r0 = np.arange(Nth); r1 = (m-1)*Nth + np.arange(Nth)
    w0 = -2*np.exp(-2*xi[0])/hx**2; wn = -2*np.exp(-2*xi[n])/hx**2 if outer else 0.0
    # omega_0 = w0*psi_1 enters row i=1: Dx: -omega_0/(2hx), Dxx: +omega_0/hx^2
    Bx = sp.csr_matrix((np.r_[-w0/(2*hx)*np.ones(Nth), wn/(2*hx)*np.ones(Nth)], (np.r_[r0, r1], np.r_[r0, r1])), shape=(N, N))
    Bxx = sp.csr_matrix((np.r_[w0/hx**2*np.ones(Nth), wn/hx**2*np.ones(Nth)], (np.r_[r0, r1], np.r_[r0, r1])), shape=(N, N))
    return Bx, Bxx

def base_flow(Re_t=65.0, R=float(os.environ.get('KE_BR', 40)), hx=float(os.environ.get('KE_BH', 0.03)), Nth=int(os.environ.get('KE_BN', 192)), verbose=True):
    n = int(round(np.log(R)/hx)); hx = np.log(R)/n; hth = 2*np.pi/Nth
    xi = hx*np.arange(n+1); th = hth*np.arange(Nth); m = n-1; N = m*Nth
    O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi, outer=False)
    X = np.repeat(xi[1:n], Nth); T = np.tile(th, m); E2 = np.exp(-2*X)
    # psi = psi_h + ps, psi_h carries the outer boundary value (r - 1/r) sin th at i = n (Dirichlet lift, only in row n-1)
    Rn = np.exp(xi[n]); gb = (Rn - 1/Rn)*np.sin(th)
    liftx = np.zeros(N); liftx[(m-1)*Nth:] = gb/(2*hx); liftxx = np.zeros(N); liftxx[(m-1)*Nth:] = gb/hx**2
    Lap = O['Dxx'] + O['Dtt']
    def parts(ps):
        px = O['Dx']@ps + liftx; pt = O['Dt']@ps + (0 if False else 0)
        return px, pt
    ps = ((np.exp(X) - np.exp(-X))*np.sin(T))       # potential-flow guess
    om = np.zeros(N)
    def RJ(ps, om, nuR, jac=True):
        px = O['Dx']@ps + liftx; pt = O['Dt']@ps
        Wx = O['Dx']@om + Bx@ps; Wt = O['Dt']@om
        r1 = om + E2*(Lap@ps + liftxx)
        r2 = pt*Wx - px*Wt - nuR*(Lap@om + Bxx@ps)
        if not jac: return np.r_[r1, r2]
        J11 = sp.diags(E2)@Lap; J12 = sp.identity(N)
        J21 = sp.diags(Wx)@O['Dt'] - sp.diags(Wt)@O['Dx'] + sp.diags(pt)@Bx - nuR*Bxx
        J22 = sp.diags(pt)@O['Dx'] - sp.diags(px)@O['Dt'] - nuR*Lap
        return np.r_[r1, r2], sp.bmat([[J11, J12], [J21, J22]], format='csc')
    if os.environ.get('KE_FDCHECK'):
        r0, J = RJ(ps, om, 0.1); d = np.random.default_rng(1).standard_normal(2*N)*1e-6
        r1_ = RJ(ps + d[:N], om + d[N:], 0.1, False); print('FD check', np.abs(r1_ - r0 - J@d).max()/np.abs(J@d).max()); return None
    for Re in (5, 10, 20, 30, 40, 50, 58, 65):
        nuR = 2.0/Re
        for it in range(30):
            res, J = RJ(ps, om, nuR); nr = np.abs(res).max()
            if os.environ.get("KE_V"): print("    it", it, nr, flush=True)
            if nr < 1e-9: break
            d = sla.spsolve(J, -res); ps += d[:N]; om += d[N:]
        if verbose: print("  base Re=%g it=%d |res|=%.1e" % (Re, it, nr), flush=True)
    # full fields on (n+1) x Nth grid
    PS = np.zeros((n+1, Nth)); PS[1:n] = ps.reshape(m, Nth); PS[n] = gb
    OM = np.zeros((n+1, Nth)); OM[1:n] = om.reshape(m, Nth); OM[0] = -2*PS[1]/hx**2
    return xi, th, PS, OM

def fields(xi, th, PS, OM):
    hx = xi[1]-xi[0]; hth = th[1]-th[0]
    def dx(F):
        G = np.gradient(F, hx, axis=0, edge_order=2); return G
    def dt(F): return (np.roll(F, -1, 1) - np.roll(F, 1, 1))/(2*hth)
    return dict(px=dx(PS), pt=dt(PS), wx=dx(OM), wt=dt(OM))

def interp(xi, th, F, Xf, Tf):
    thp = np.r_[th[-3:] - 2*np.pi, th, th[:3] + 2*np.pi]; Fp = np.concatenate([F[:, -3:], F, F[:, :3]], 1)
    return RegularGridInterpolator((xi, thp), Fp, method='cubic')(np.c_[Xf, Tf])

def sups(xi, th, PS, OM, Rmax):
    f = fields(xi, th, PS, OM); r = np.exp(xi)[:, None]
    ur = f['pt']/r; ut = -f['px']/r
    sel = (np.exp(xi) <= Rmax)
    spd = np.hypot(ur, ut)[sel]
    # grad U in polar: need derivs; use cartesian via finite differences on (xi,th)
    hx = xi[1]-xi[0]; hth = th[1]-th[0]
    d_x = lambda F: np.gradient(F, hx, axis=0, edge_order=2)/r
    d_t = lambda F: (np.roll(F, -1, 1) - np.roll(F, 1, 1))/(2*hth)/r
    # polar velocity gradient tensor
    A11 = d_x(ur); A12 = d_t(ur) - ut/r; A21 = d_x(ut); A22 = d_t(ut) + ur/r
    Gn = np.sqrt(np.maximum(0, (A11**2 + A12**2 + A21**2 + A22**2 + np.sqrt(((A11**2+A12**2+A21**2+A22**2))**2 - 4*(A11*A22-A12*A21)**2))/2))
    S11, S12 = A11, (A12 + A21)/2; sig = np.sqrt(S11**2 + S12**2)   # tr S = 0 (div free)
    return spd.max(), Gn[sel].max(), sig[sel].max(), np.abs(OM[0]).max()

def rho0(Ufun, k, Rc, hx, Nth, tol=1e-3):
    n = int(round(np.log(Rc)/hx)); hx = np.log(Rc)/n; hth = 2*np.pi/Nth
    xi = hx*np.arange(n+1); th = hth*np.arange(Nth); m = n-1; N = m*Nth
    O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
    X = np.repeat(xi[1:n], Nth); T = np.tile(th, m)
    px, pt, wx, wt = Ufun(X, T)
    w = k*Om; Lap = O['Dxx'] + O['Dtt']
    J11 = sp.diags(np.exp(-2*X))@Lap; J12 = sp.identity(N)
    J21 = sp.diags(wx)@O['Dt'] - sp.diags(wt)@O['Dx'] + sp.diags(pt)@Bx - nu*Bxx
    J22 = sp.diags(1j*w*np.exp(2*X)) + sp.diags(pt)@O['Dx'] - sp.diags(px)@O['Dt'] - nu*Lap
    S = sp.bmat([[J11, J12], [J21, J22]], format='csc').astype(complex)
    t0 = time.time(); lu = sla.splu(S, permc_spec='COLAMD'); tf = time.time()-t0
    D = O['D'].astype(complex); Z = np.zeros(N, complex)
    def mv(y):
        b = np.r_[Z, D.T@y]; s = lu.solve(b); return D@s[:N]
    def rmv(y):
        b = np.r_[D.T@y, Z]; s = lu.solve(b, trans='H'); return D@s[N:]
    # Lanczos on M^H M (Hermitian PSD), start random; largest Ritz value -> sigma_max^2
    rng = np.random.default_rng(0); q = rng.standard_normal(D.shape[0]) + 0j; q /= np.linalg.norm(q)
    Q = [q]; al = []; be = []; qprev = 0*q; b = 0.0; est = []
    for it in range(40):
        z = rmv(mv(Q[-1].ravel())); a_ = np.vdot(Q[-1], z).real; z = z - a_*Q[-1] - b*qprev
        for qq in Q: z -= np.vdot(qq, z)*qq          # full reorthogonalisation
        al.append(a_); b = np.linalg.norm(z); be.append(b)
        Tm = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
        est.append(np.sqrt(np.linalg.eigvalsh(Tm).max()))
        if len(est) > 3 and abs(est[-1] - est[-2]) < tol*est[-1] or b < 1e-14: break
        qprev = Q[-1]; Q.append(z/b)
    return est[-1], N, tf

if __name__ == '__main__':
    a = sys.argv[1:]
    flow = a[0]; Rc = float(a[1]); hx = float(a[2]); Nth = int(a[3]); ks = [int(v) for v in a[4:]]
    if flow == 'potential':
        def Ufun(X, T):
            r = np.exp(X); return ((r - 1/r)*np.cos(T)*0 + (r + 1/r)*np.sin(T), (r - 1/r)*np.cos(T), 0*X, 0*X)
            # psi = (r-1/r) sin th: psi_xi = r dpsi/dr = (r + 1/r) sin th ; psi_th = (r - 1/r) cos th ; omega = 0
    else:
        cache = os.path.join(HERE, os.environ.get('KE_BASE', 'ke_base65.npz'))
        if os.path.exists(cache):
            z = np.load(cache); xi, th, PS, OM = z['xi'], z['th'], z['PS'], z['OM']
        else:
            t0 = time.time(); xi, th, PS, OM = base_flow(); np.savez(cache, xi=xi, th=th, PS=PS, OM=OM)
            print("base flow %.0fs" % (time.time()-t0))
        F = fields(xi, th, PS, OM)
        for Rm in (4.0, 10.0, 40.0):
            print("  proxy-Ubar sups on r<=%g: Cbar=sup|U|=%.3f  Gbar=sup|gradU|=%.3f  Gs_bar=sup|symgradU|=%.3f  sup|omega_wall|=%.3f" % ((Rm,) + sups(xi, th, PS, OM, Rm)))
        # recirculation length: psi on theta=0 axis (downstream) negative-u region
        j0 = 0; ur_axis = F['pt'][:, j0]/np.exp(xi)
        neg = np.where(ur_axis[1:] < 0)[0]
        print("  recirculation: u_r<0 on the downstream axis up to r = %.2f" % (np.exp(xi[1:][neg]).max() if len(neg) else 1.0))
        def Ufun(X, T): return tuple(interp(xi, th, F[q], X, T) for q in ('px', 'pt', 'wx', 'wt'))
    sys.path.insert(0, HERE); from ke_threshold import rho_oseen
    for k in ks:
        t0 = time.time(); s, N, tf = rho0(Ufun, k, Rc, hx, Nth)
        ro, _ = rho_oseen(k*Om)
        print("flow=%s Rc=%g hx=%g Nth=%d k=%d w=%.2f: rho0=%.4f  Oseen(U=1)=%.4f  kappa=%.2f  1/w=%.4f  [N=%d, LU %.0fs, total %.0fs]" % (
            flow, Rc, hx, Nth, k, k*Om, s, ro, s/ro, 1/(k*Om), N, tf, time.time()-t0), flush=True)
