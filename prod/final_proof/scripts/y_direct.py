"""y_direct.py -- 179 (option A): DIRECT measurement of y_b = ||P E_{c->e}|| with the REAL mean-flow core at R_D = 100.
Per-harmonic linearisation about the pol_k16 time-mean (db_meanflow), psi-omega log-polar FD (lr_near.Jac), psi = psi_r = 0 at
r = 1 and r = R_D (Dirichlet core, 108 Thm 1-D2).  Data y: L2 velocity-type edge field supported in r <= rho_b (core), forcing
D^T y (as db_near).  u = C_k y.  Stream cut v = grad^perp(chi1 psi) with chi1 = 1 (r <= rc'), log-smoothstep to 0 at rc.
E_{c->e} y = L(v) - chi1 f  (pressure chi1 p);  its curl is the vorticity-row residual  r_E = S_w(chi1 psi) - D^T y,  and
||P E|| = min{||z|| : D^T z = r_E} = sqrt(r_E^H (D^T D)^{-1} r_E)   (the Leray-solenoidal part: all an exterior Leray inverse sees).
Includes the full psi-term and the vortical transport; the gradient part of E (pressure) is quotiented out (103).
k = 1 also bordered (Omega column / phase row, as db_near).   FLOAT, IND (per-harmonic, no harmonic coupling).
usage: python3 y_direct.py R_D hx Nth rho_b rc' rc k1 k2 ..."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ke_resolvent import ops, thom, fields, interp
import lr_near
a = sys.argv[1:]; RD, hx0, Nth = float(a[0]), float(a[1]), int(a[2]); RB, RCP, RC = map(float, a[3:6]); ks = [int(v) for v in a[6:]]
zf = [f for f in os.listdir(HERE) if f.startswith(f'db_orbit_R{RD:g}_') and f.endswith(f'_N{Nth}.npz')]
z = np.load(os.path.join(HERE, sorted(zf)[0])); Om = float(z['Om']); lr_near.Om = Om
xi0, th0 = z['xi'], z['th']; F = fields(xi0, th0, z['PS0'], z['OM0'])
def Umean(X, T): return tuple(interp(xi0, th0, F[q], np.minimum(X, xi0[-1]), T) for q in ('px', 'pt', 'wx', 'wt'))
n = int(round(np.log(RD)/hx0)); hx = np.log(RD)/n; hth = 2*np.pi/Nth; xi = hx*np.arange(n+1); m = n-1; N = m*Nth
O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
X = np.repeat(xi[1:n], Nth); T = np.tile(hth*np.arange(Nth), m); r = np.exp(X)
D = O['D'].tocsr(); nE = D.shape[0]
# edge radii: x-edges between nodes i, i+1 (i = 0..m), theta-edges at interior nodes
rx = np.repeat(np.exp(hx*(np.arange(m+1) + 0.5)), Nth); rt = np.repeat(np.exp(xi[1:n]), Nth)
mask = (np.r_[rx, rt] <= RB).astype(float)
L = np.log(RC/RCP); t = np.clip((np.log(r) - np.log(RCP))/L, 0, 1); chi = 1 - (3*t*t - 2*t**3)
Chi = sp.diags(chi)
G = (D.T@D).tocsc(); Glu = sla.splu(G)
ps1 = z['PS1'][1:n].ravel(); om1 = z['OM1'][1:n].ravel()
Z = np.zeros(N, complex); out = {}
print(f"R_D={RD:g} n={n} Nth={Nth} N={N} Om={Om:.5f} core r<={RB} S1=[{RCP},{RC}] (data dofs {int(mask.sum())}/{nE})", flush=True)
for k in ks:
    t0 = time.time()
    J11, J12, J21, J22 = lr_near.Jac(Umean, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx)
    S = sp.bmat([[J11, J12], [J21, J22]], format='csc').astype(complex)
    Mcut = (J21@Chi - J22@(J11@Chi)).tocsr()          # psi -> vorticity-row residual of (chi psi, omega' = -J11 chi psi)
    for bord in ([False, True, 2] if k == 1 else [False]):
        if bord == 2:
            # 2-D border (137: phase + amplitude): Omega column / phase row + nearest mean-flow eigenpair (right e_r, left e_l)
            Mass = sp.bmat([[sp.csr_matrix((N, N)), None], [None, sp.diags(np.exp(2*X))]], format='csc').astype(complex)
            lu0 = sla.splu(S.tocsc(), permc_spec='COLAMD')
            opR = sla.LinearOperator(S.shape, matvec=lambda v: lu0.solve(Mass@v), dtype=complex)
            ev, V = sla.eigs(opR, k=1, which='LM', tol=1e-8, maxiter=5000)
            opL = sla.LinearOperator(S.shape, matvec=lambda v: Mass.conj().T@lu0.solve(v, trans='H'), dtype=complex)
            evl, W = sla.eigs(opL, k=1, which='LM', tol=1e-8, maxiter=5000)
            er = V[:, 0]/np.linalg.norm(V[:, 0]); el = W[:, 0]/np.linalg.norm(W[:, 0])
            print(f"   nearest mean-flow eigenvalue: {1j*k*Om - 1/ev[0]:.5f}", flush=True)
            b = np.r_[Z, 1j*np.exp(2*X)*om1]; c = np.r_[ps1, Z]; b /= np.linalg.norm(b); c /= np.linalg.norm(c)
            A = sp.bmat([[S, sp.csc_matrix(b[:, None]), sp.csc_matrix(er[:, None])],
                         [sp.csc_matrix(c.conj()[None, :]), None, None],
                         [sp.csc_matrix(el.conj()[None, :]), None, None]], format='csc'); pad = np.zeros(2, complex)
        elif bord:
            b = np.r_[Z, 1j*np.exp(2*X)*om1]; c = np.r_[ps1, Z]; b /= np.linalg.norm(b); c /= np.linalg.norm(c)
            A = sp.bmat([[S, sp.csc_matrix(b[:, None])], [sp.csc_matrix(c.conj()[None, :]), None]], format='csc'); pad = np.zeros(1, complex)
        else:
            A = S; pad = np.zeros(0, complex)
        lu = sla.splu(A.tocsc(), permc_spec='COLAMD')
        def mv(y):
            y = mask*y; sol = lu.solve(np.r_[Z, D.T@y, pad]); psi = sol[:N]
            return Mcut@psi - D.T@y
        def rmv(w):
            w = Glu.solve(w.real) + 1j*Glu.solve(w.imag)      # G^{-1} w  (norm weight)
            a_ = Mcut.conj().T@w
            v = lu.solve(np.r_[a_, Z, pad], trans='H')
            return mask*(D@v[N:2*N] - D@w)
        # Lanczos on T^H T, T = G^{-1/2} M : z = rmv(mv(q))
        yv = lr_near.lanczos(mv, rmv, nE, tol=1e-3, itmax=60)
        # also the unsplit core norm ||C_k|| (data core-masked) for reference
        def mvc(y): y = mask*y; return D@lu.solve(np.r_[Z, D.T@y, pad])[:N]
        def rmvc(v): return mask*(D@lu.solve(np.r_[D.T@v, Z, pad], trans='H')[N:2*N])
        cn = lr_near.lanczos(mvc, rmvc, nE, tol=2e-3, itmax=40)
        key = f"{k}" + ("b2" if bord == 2 else "b" if bord else ""); out[key] = dict(y=yv, Cnorm=cn)
        print(f"k={k:3d}{' 2D-border' if bord == 2 else ' bordered' if bord else '         '}: y_b = ||P E_c->e|| = {yv:10.4g}   ||C_k||(core data) = {cn:9.4g}   [{time.time()-t0:.0f}s]", flush=True)
json.dump(out, open(os.path.join(HERE, f"y_direct_R{RD:g}_N{Nth}_{RB:g}_{RCP:g}_{RC:g}.json"), 'w'), indent=1)
