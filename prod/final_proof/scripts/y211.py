"""y211.py -- doc 211 item 5: copy of y_direct2.py with (i) FROZEN=1 -> Ubar = 0, (ii) FLUX=1 -> m=0 free-flux gauge:
psi(R) = c (unknown, all theta) with the single-valued-pressure row  sum_theta (omega_n - omega_{n-1}) = 0 at r = R
(omega_n = Thom wall vorticity with psi_n = c).  Output json prefixed y211_.  FLOAT, IND.
(original doc follows)
y_direct2.py -- 182 (items 4-7): ring couplings with the real mean-flow core, in the 105/154 norms.
Blocks (105 table): y = ||E_{c->e}|| : core data (r <= rho_b, class Y_c) -> S1 residual (class Y_e)
                    x = ||E_{e->c}|| : exterior data (rho_a <= r <= RX-5, class Y_e) -> S2 residual (class Y_c)
Norms (105 l.90/136: Y spaces are taken MOD GRADIENTS; 154: Y_c = H^-1(D2), Y_e = L^2-type):
   L2 quotient   ||E||  = ||grad psi_E||,  psi_E = G^-1 r_E        (G = D^T D, r_E = vorticity-row residual)
   H-1 quotient  ||E||  = ||e^x psi_E||  (physical L2 of psi_E)
Data parametrised by a stream function chi (Pf = grad^perp chi, chi in H^1_0, supported in the data region):
   L2 data  ||f|| = ||D chi||;   H-1 data ||f|| = ||e^x chi||;   forcing rows = G chi.
Core operator: linearisation about the pol_k16 time-mean (Dirichlet at r = 1 and R).  Exterior operator (x): Ubar =
e1 + chi_w (Umean - e1), chi_w = log-smoothstep on [rho_a, rho_b] (112's L_w); wall at r = 1 kept (IND: X-hat is whole-plane).
k = 1 borders: 'phase' (Omega column / phase row), 'eig' (deflation of the nearest mean-flow eigenpair: column = left
eigvec w, row = right eigvec v), 'both'.  FLOAT, IND.
usage: python3 y_direct2.py block R hx Nth dataclass outclass rho0 rho0p rho_a rho_b rcp rc Om k1 k2 ...
   block in {y, x};  classes in {L2, Hm1};  Om = 0 -> orbit's."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ke_resolvent import ops, thom, fields, interp
import lr_near; nu_ = lr_near.nu
a = sys.argv[1:]; block = a[0]; RD, hx0, Nth = float(a[1]), float(a[2]), int(a[3]); dcl, ocl = a[4], a[5]
R0, R0P, RA, RB, RCP, RC, OmIn = map(float, a[6:13]); ks = [int(v) for v in a[13:]]
zf = [f for f in os.listdir(HERE) if f.startswith(f'db_orbit_R{RD:g}_') and f.endswith(f'_N{Nth}.npz')]
z = np.load(os.path.join(HERE, sorted(zf)[0])); Om = OmIn if OmIn > 0 else float(z['Om']); lr_near.Om = Om
xi0, th0 = z['xi'], z['th']
n = int(round(np.log(RD)/hx0)); hx = np.log(RD)/n; hth = 2*np.pi/Nth; xi = hx*np.arange(n+1); m = n-1; N = m*Nth
def smooth(r, a_, b_):
    t = np.clip((np.log(r) - np.log(a_))/np.log(b_/a_), 0, 1); return 3*t*t - 2*t**3
if block == 'y':
    F = fields(xi0, th0, z['PS0'], z['OM0'])
else:   # L_w: e1 + chi_w (mean - e1)
    Rg = np.exp(xi0)[:, None]; TH = th0[None, :]; cw = smooth(Rg, RA, RB)
    PSe = Rg*np.sin(TH); F = fields(xi0, th0, PSe + cw*(z['PS0'] - PSe), cw*z['OM0'])
def Uf(X, T):
    if os.environ.get('FROZEN'): return tuple(np.zeros_like(X) for _ in range(4))
    return tuple(interp(xi0, th0, F[q], np.minimum(X, xi0[-1]), T) for q in ('px', 'pt', 'wx', 'wt'))
O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
X = np.repeat(xi[1:n], Nth); T = np.tile(hth*np.arange(Nth), m); r = np.exp(X)
D = O['D'].tocsr(); G = (D.T@D).tocsc(); Glu = sla.splu(G); W2 = np.exp(2*X)
if block == 'y':
    dmask = (r <= RB).astype(float); cut = 1 - smooth(r, RCP, RC)          # chi1
else:
    dmask = ((r >= RA) & (r <= RD*np.exp(-0.05))).astype(float); cut = smooth(r, R0, R0P)   # chi2
Cut = sp.diags(cut)
def _pad(c):
    v = np.zeros(N, complex); v[Iin] = c; return v
def Gsolve(v): return Glu.solve(v.real) + 1j*Glu.solve(v.imag)
# data map chi -> forcing rows; data norm weights
if dcl == 'L2':   Dn = lambda c: D@c;                 Dn_adj = lambda v: D.T@v          # ||f|| = ||D chi||
else:             Dn = lambda c: np.sqrt(W2)*c;       Dn_adj = lambda v: np.sqrt(W2)*v  # ||f|| = ||e^x chi||
# parametrise by q = Dn(chi) -> chi = Dn^{-1} q ; implement via chi = K^{-1} Dn^H q  with K = Dn^H Dn restricted (use solves)
K = (G if dcl in ('L2','Q') else sp.diags(W2)).tocsc(); Klu = sla.splu(K)
if dcl == 'R0':  # m=0 field-cut data: q = emask * D(chi_rad), chi_rad radial (one value per ring)
    P0 = sp.kron(sp.eye(m), np.ones((Nth, 1))).tocsr()          # ring -> nodes
    Dq = (D@P0).tocsr(); cols = np.where(np.abs(Dq).sum(0).A1 > 0)[0]
    emid = np.abs(D).T@np.ones(D.shape[0]) if False else None
    rowsel = (np.abs(D)@dmask) > 0                              # edges touching the data region
    Dq = sp.diags(rowsel.astype(float))@Dq
    Qb, Rb = np.linalg.qr(Dq.toarray()); keep = np.abs(np.diag(Rb)) > 1e-12*np.abs(np.diag(Rb)).max(); Qb = Qb[:, keep]
if dcl == 'S0':  # m=0 stream cut, psi(1)=0: data q = D(chit1 * psi_ext), norm ||D psi|| on r<=rho_b (psi const beyond, free energy)
    P0 = sp.kron(sp.eye(m), np.ones((Nth, 1))).tocsr(); rr = np.exp(xi[1:n]); jb = np.searchsorted(rr, RB)
    Ext = np.zeros((m, jb+1)); Ext[:jb+1, :] = np.eye(jb+1); Ext[jb+1:, jb] = 1.0     # ring values -> extended
    chit = 1 - smooth(r, RA, RB)
    Mdat = (sp.diags(chit)@P0@sp.csr_matrix(Ext)); Dfull = (D@P0@sp.csr_matrix(Ext)).toarray()
    enorm = (np.abs(D)@(r <= RB).astype(float)) > 0
    Nrm = Dfull[enorm]; Uq, Sq, Vq = np.linalg.svd(Nrm, full_matrices=False)       # ||Nrm c|| = ||Sq Vq c||
    Tmap = Vq.conj().T@np.diag(1/Sq)                                               # q -> c
    Qb = (D@Mdat).toarray()@Tmap                                                   # data edges per unit-norm q
if dcl == 'SPH':  # stream partition, H^-1 data: ||q|| = ||r^WALPHA psi_f||_{L2(area)}, forcing G(chit psi)
    chit = (1 - smooth(r, RA, RB)) if block == 'y' else smooth(r, RA, RB)
    if block == 'x' and os.environ.get('XRMAX'):
        xr = float(os.environ['XRMAX']); chit = chit*(1 - smooth(np.maximum(r, 1e-9), xr, 1.2*xr))
if dcl == 'SP':  # full stream partition: psi = G^-1 D^T q (whole grid, psi(1)=0), data = D(chit_i psi); ||q|| = ||D psi||
    chit = (1 - smooth(r, RA, RB)) if block == 'y' else smooth(r, RA, RB)
    if block == 'x' and os.environ.get('XRMAX'):   # truncate exterior data at XRMAX (saturation test for the R_D truncation)
        xr = float(os.environ['XRMAX']); chit = chit*(1 - smooth(np.maximum(r, 1e-9), xr, 1.2*xr))
if dcl == 'Q':   # quotient data: f = D^T y supported in dmask region, chi = G^-1 f general (harmonic outside)
    Iin = np.where(dmask > 0)[0]; Iout = np.where(dmask == 0)[0]
    GOO = sla.splu(G[Iout][:, Iout].tocsc()); GOI = G[Iout][:, Iin].tocsr(); GIO = G[Iin][:, Iout].tocsr()
    def cs(lu_, v): return lu_.solve(v.real) + 1j*lu_.solve(v.imag)
    def Hext(c): chi = np.zeros(N, complex); chi[Iin] = c; chi[Iout] = -cs(GOO, GOI@c); return chi
    def HextH(w): return w[Iin] - GIO@cs(GOO, w[Iout])
def Ksolve(v): return Klu.solve(v.real) + 1j*Klu.solve(v.imag)
ps1 = z['PS1'][1:n].ravel(); om1 = z['OM1'][1:n].ravel(); Z = np.zeros(N, complex); out = {}
print(f"block={block} R={RD:g} N={N} Om={Om:.6f} data={dcl} out={ocl} rho0/rho0'={R0}/{R0P} rho_a/b={RA}/{RB} S1=[{RCP},{RC}]", flush=True)
for k in ks:
    t0 = time.time()
    J11, J12, J21, J22 = lr_near.Jac(Uf, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx)
    S = sp.bmat([[J11, J12], [J21, J22]], format='csc').astype(complex)
    Mcut = (J21@Cut - J22@(J11@Cut)).tocsr()
    for bord in ((os.environ['BORDS'].split(',') if os.environ.get('BORDS') else ['none', 'phase', 'eig', 'both']) if (k == 1 and block == 'y') else ['none']):
        cols, rows = [], []
        if bord in ('phase', 'both'):
            b = np.r_[Z, 1j*np.exp(2*X)*om1]; c = np.r_[ps1, Z]; bnorm = np.linalg.norm(b); cols.append(b/bnorm); rows.append(c/np.linalg.norm(c))
        if bord in ('eig', 'both'):
            Mass = sp.bmat([[sp.csr_matrix((N, N)), None], [None, sp.diags(np.exp(2*X))]], format='csc').astype(complex)
            lu0 = sla.splu(S.tocsc(), permc_spec='COLAMD')
            ev, V = sla.eigs(sla.LinearOperator(S.shape, matvec=lambda v: lu0.solve(Mass@v), dtype=complex), k=1, which='LM', tol=1e-9, maxiter=8000)
            evl, Wl = sla.eigs(sla.LinearOperator(S.shape, matvec=lambda v: Mass.conj().T@lu0.solve(v, trans='H'), dtype=complex), k=1, which='LM', tol=1e-9, maxiter=8000)
            v = V[:, 0]/np.linalg.norm(V[:, 0]); w = Wl[:, 0]/np.linalg.norm(Wl[:, 0])
            cols.append(w); rows.append(v)
            eig = 1j*k*Om - 1/ev[0]
        corner = None
        if os.environ.get('FLUX'):
            L = (m-1)*Nth + np.arange(Nth); e2 = np.exp(-2*xi[n-1]); wn = -2*np.exp(-2*xi[n])/hx**2
            pxv, ptv, wxv, wtv = Uf(X, T)
            col = np.zeros(2*N, complex); col[L] = e2/hx**2                                   # psi-row: e^{-2x} Dxx c-part
            col[N+L] = -wtv[L]/(2*hx) + ptv[L]*(-wn/(2*hx)) - nu_*(-wn/hx**2)               # omega-row: J21 c-part
            # single-valued pressure <=> theta-averaged azimuthal momentum balance at an interior radius r* (data-free, resolved):
            #   lam <u_th> - nu d_r<omega> + r^-2 d_r(r^2 <U_r u_th + u_r U_th>) = 0,  u_th = -psi_x/r, u_r = psi_th/r (code convention)
            js = int(np.argmin(np.abs(xi - np.log(float(os.environ.get('RSTAR', 70))))))
            ring = lambda j: (j-1)*Nth + np.arange(Nth)
            lam_ = 1j*k*Om; row = np.zeros(2*N, complex); rj = np.exp(xi[js])
            row[ring(js+1)] += -lam_/(2*hx*rj*Nth); row[ring(js-1)] += lam_/(2*hx*rj*Nth)
            row[N+ring(js+1)] += -nu_/(rj*2*hx*Nth); row[N+ring(js-1)] += nu_/(rj*2*hx*Nth)
            Dxr = O['Dx'].tocsr(); Dtr = O['Dt'].tocsr()
            def qrow(j):
                I_ = ring(j); return -(sp.diags(ptv[I_])@Dxr[I_] + sp.diags(pxv[I_])@Dtr[I_]).sum(0).A1/Nth
            row[:N] += np.exp(-3*xi[js])/(2*hx)*(np.exp(2*xi[js+1])*qrow(js+1) - np.exp(2*xi[js-1])*qrow(js-1))
            cn = np.linalg.norm(col); rn = np.linalg.norm(row)
            cols.append(col/cn); rows.append(row.conj()/rn)      # A uses rows.conj()
        nb = len(cols)
        if nb:
            A = sp.bmat([[S] + [sp.csc_matrix(cc[:, None]) for cc in cols]] +
                        [[sp.csc_matrix(rr.conj()[None, :])] + [None]*nb for rr in rows], format='lil')
            if corner is not None: A[2*N + nb - 1, 2*N + nb - 1] = corner
            A = A.tocsc()
            cond_border = np.linalg.cond(np.array([[np.vdot(rr, cc) for cc in cols] for rr in rows])) if nb > 1 else 1.0
        else:
            A = S
        pad = np.zeros(nb, complex); lu = sla.splu(A.tocsc(), permc_spec='COLAMD')
        def mv(q):
            if dcl == 'SPH':
                f = G@(chit*q/(np.sqrt(W2)*r**float(os.environ.get('WALPHA', '0'))))
            elif dcl == 'SP':
                f = G@(chit*Gsolve(D.T@q))
            elif dcl in ('R0','S0'):
                f = D.T@(Qb@q)
            elif dcl == 'Q':
                c = Ksolve(np.r_[0]*0 + _pad(HextH(D.T@q)))[Iin]; chi = Hext(c)
            else:
                chi = Ksolve(Dn_adj(q)) if dcl == 'L2' else q/np.sqrt(W2); chi = dmask*chi
            if dcl not in ('R0','S0','SP','SPH'): f = G@chi
            psi = lu.solve(np.r_[Z, f, pad])[:N]
            rE = Mcut@psi - (Cut@f if block == 'y' else f*cut)   # E = L(v) - chi f  (f supported where cut = 1 for y; x: f = 0 on S2 by gap)
            return rE
        def outnorm_op(rE):   # returns vector whose 2-norm is the output norm
            psiE = Gsolve(rE)
            return (D@psiE) if ocl == 'L2' else np.sqrt(W2)*psiE
        def outnorm_adj(v):
            if ocl == 'L2': return Gsolve(D.T@v)
            return Gsolve(np.sqrt(W2)*v)
        def mvT(q): return outnorm_op(mv(q))
        def rmvT(v):
            return adjR(outnorm_adj(v))
        def adjR(w_):
            a_ = Mcut.conj().T@w_
            sol = lu.solve(np.r_[a_, Z, pad], trans='H')
            gpart = sol[N:2*N] - ((Cut.conj().T@w_) if block == 'y' else cut*w_)
            if dcl == 'SPH':
                return chit*(G@gpart)/(np.sqrt(W2)*r**float(os.environ.get('WALPHA', '0')))
            if dcl == 'SP':
                return D@Gsolve(chit*(G@gpart))
            if dcl in ('R0','S0'):
                return Qb.conj().T@(D@gpart)
            if dcl == 'Q':
                gc = HextH(G.T@gpart); return D@Hext(Ksolve(_pad(gc))[Iin])
            gchi = dmask*(G.T@gpart)
            return Dn(Ksolve(gchi)) if dcl == 'L2' else gchi/np.sqrt(W2)
        if block == 'y' and bord in ('phase', 'both') and dcl == 'SP':
            eo = np.zeros(2*N + nb, complex); eo[2*N] = 1; wv = lu.solve(eo, trans='H')[N:2*N]
            dOm = np.linalg.norm(D@Gsolve(chit*(G@wv)))/bnorm; print(f"   |dOmega| functional norm on Pi_1 data = {dOm:.5g}", flush=True)
        dim = Qb.shape[1] if dcl in ('R0','S0') else D.shape[0] if dcl in ('L2','Q','SP') else N
        val = lr_near.lanczos(lambda q: rmvT(mvT(q)) if False else mvT(q), rmvT, dim, tol=1e-3, itmax=60)
        if os.environ.get('EXACT') and ocl == 'L2' and dcl == 'SP':
            # discrete-exact norm: residual lives on the cut ring (+2-ring margin); ||T||^2 = lmax(W^1/2 R R^H W^1/2), W = (G^-1)_{ring}
            dc = np.abs(np.gradient(cut.reshape(m, Nth)[:, 0])) > 0; ir = np.where(dc)[0]; ir = np.arange(max(ir.min()-2, 0), min(ir.max()+3, m))
            Rr = (ir[:, None]*Nth + np.arange(Nth)[None, :]).ravel(); nr = len(Rr)
            rng = np.random.default_rng(1); qt = rng.standard_normal(dim)+1j*rng.standard_normal(dim); rt = mv(qt)
            leak = np.linalg.norm(np.delete(rt, Rr))/np.linalg.norm(rt)
            K = np.zeros((nr, nr), complex); Wm = np.zeros((nr, nr), complex)
            for j in range(nr):
                e = np.zeros(N, complex); e[Rr[j]] = 1
                K[:, j] = mv(adjR(e))[Rr]; Wm[:, j] = Gsolve(e)[Rr]
            K = 0.5*(K+K.conj().T); Wm = 0.5*(Wm+Wm.conj().T)
            import scipy.linalg as sl
            Lc = sl.cholesky(Wm, lower=True); lam = sl.eigvalsh(Lc.conj().T@K@Lc)
            ex = np.sqrt(lam.max())
            # a-posteriori: rounding-level check via symmetry defect of K
            print(f"   EXACT discrete norm = {ex:.6g}  (Lanczos {val:.4g}; ring nodes {nr}; off-ring leak {leak:.1e})", flush=True)
            val = ex
        key = f"{k}{'' if bord == 'none' else '_' + bord}"
        out[key] = dict(val=val, **({'eig': [eig.real, eig.imag]} if bord in ('eig', 'both') else {}), cond_border=(cond_border if nb > 1 else None))
        print(f"k={k:3d} border={bord:5s}: {block} = {val:10.4g}" + (f"  eig={eig:.5f}" if bord in ('eig', 'both') else "")
              + (f"  border-cond={cond_border:.2e}" if nb > 1 else "") + f"  [{time.time()-t0:.0f}s]", flush=True)
json.dump(out, open(os.path.join(HERE, f"y211_{os.environ.get('FROZEN','')}{os.environ.get('FLUX','')}_{block}_{dcl}{ocl}_R{RD:g}_N{Nth}_{RCP:g}_{RC:g}_Om{Om:.5f}.json"), 'w'), indent=1)
