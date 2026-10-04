# we_solve: edge mismatch of the Oseen-e1 DtN vs the true mean-wake operator L_w, per harmonic k.  IND (float).
# Per k (lam = i k Omega), perturbation vorticity form on a stretched Cartesian box (psi-omega, omega=-Lap psi):
#   lam w + d1 w - nu Lap w + curl( M * B u ) = curl f,   B u = (ubar-e1).grad u + u.grad ubar,  u = (psi_y, -psi_x)
# TRUTH  (transparent):  M = chi_in(r)                    (L_w everywhere outside the r<6 Oseen core cut)
# HYBRID (exact Oseen-e1 DtN at r=R2): M = chi_in(r) * chi_out(r; R2)   (operator switched to Oseen-e1 for r>R2;
#   the exterior Oseen solve on r>R2 IS the Oseen DtN, so HYBRID|_{r<R2} = core solution with gal_bc-type exact edge).
# Reflection d = u_hyb - u_true;  rho_R = ||d||_{H1(S1)} / ||u_true||_{H1(S1)},  S1 = [0.74 rc, rc].
# curl(M B u) = M[(ubar-e1).grad w + u.grad wbar] + M_x (Bu)_2 - M_y (Bu)_1   (exact for div-free u, ubar).
# Convection d1 (by total ubar1>0) 2nd-order backward; rest central.  Box BC: psi=0; w=0 inflow/lateral, w_x=0 outflow.
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, json, time
from we_mean import Mean, NU
def grid1(a, b, h0, frac, hcap=None):
    """nodes in [a,b] with h(s) = clip(frac*|s|, h0, hcap(s)); hcap(s) callable or None."""
    def h(s):
        v = max(h0, frac*abs(s))
        if hcap is not None: v = min(v, max(hcap(s), h0*0.5))
        return v
    L = [0.0]
    while L[-1] < b: L.append(L[-1] + h(L[-1]))
    R = [0.0]
    while R[-1] > a: R.append(R[-1] - h(R[-1]))
    g = np.array(sorted(set(R[::-1] + L)))
    g[0] = min(g[0], a); g[-1] = max(g[-1], b); return g
def d1w(x):
    """nonuniform 3-point first/second derivative (central) and 2nd-order backward first derivative."""
    n = len(x); i = np.arange(1, n-1); hm = x[i]-x[i-1]; hp = x[i+1]-x[i]
    C = sp.csr_matrix((np.concatenate([-hp/(hm*(hm+hp)), (hp-hm)/(hm*hp), hm/(hp*(hm+hp))]),
                       (np.tile(i, 3), np.concatenate([i-1, i, i+1]))), shape=(n, n))
    S = sp.csr_matrix((np.concatenate([2/(hm*(hm+hp)), -2/(hm*hp), 2/(hp*(hm+hp))]),
                       (np.tile(i, 3), np.concatenate([i-1, i, i+1]))), shape=(n, n))
    j = np.arange(2, n-1); h1 = x[j]-x[j-1]; h2 = x[j]-x[j-2]
    b_ = h2/(h1*(h2-h1)); c_ = -h1/(h2*(h2-h1))
    Bk = sp.csr_matrix((np.concatenate([b_+c_, -b_, -c_, [1/(x[1]-x[0]), -1/(x[1]-x[0])]]),
                        (np.concatenate([j, j, j, [1, 1]]), np.concatenate([j, j-1, j-2, [1, 0]]))), shape=(n, n))
    return C, S, Bk
def run(k, R2, forcings=('fx', 'fy'), frac=0.06, h0=0.3, box=(3, 4, 3), rin=(6., 9.), wfrac=0.02, hres=8, verbose=True, return_fields=False):
    t0 = time.time(); Om = MEAN.Om; lam = 1j*k*Om
    Lx0, Lx1, Ly = max(box[0]*R2, 300), max(box[1]*R2, 400), max(box[2]*R2, 300)
    if k == 0: hcap = None
    else:
        wl = 2*np.pi/(k*Om); Xk = 3/(NU*(k*Om)**2) + 20
        hcap = lambda s: wl/hres if (-5 < s < Xk) else 1e9
    xg = grid1(-Lx0, Lx1, h0, frac, hcap); yg = grid1(-Ly, Ly, h0, frac*1.1)
    nx, ny = len(xg), len(yg); N = nx*ny
    Cx, Sx, Bx = d1w(xg); Cy, Sy, _ = d1w(yg)
    Ix, Iy = sp.identity(nx, format='csr'), sp.identity(ny, format='csr')
    DX, DY = sp.kron(Cx, Iy, 'csr'), sp.kron(Ix, Cy, 'csr'); DXB = sp.kron(Bx, Iy, 'csr')
    DXX, DYY = sp.kron(Sx, Iy, 'csr'), sp.kron(Ix, Sy, 'csr'); LAP = DXX + DYY; DXY = DX @ DY
    X, Y = np.meshgrid(xg, yg, indexing='ij'); X, Y = X.ravel(), Y.ravel(); Rr = np.hypot(X, Y)
    u1b, u2b, wb = MEAN(X, Y); u1m, u2m, wm = MEAN(X, -Y)
    u1b, u2b, wb = (u1b + u1m)/2, (u2b - u2m)/2, (wb - wm)/2      # y-symmetrised mean (fold below needs it)
    # base gradients by FD on the grid
    g = lambda A, D: D @ A
    u1x, u1y, u2x, u2y = g(u1b, DX), g(u1b, DY), g(u2b, DX), g(u2b, DY); wbx, wby = g(wb, DX), g(wb, DY)
    def smooth(t): t = np.clip(t, 0, 1); return t*t*(3-2*t)
    chi_in = smooth((Rr - rin[0])/(rin[1]-rin[0]))
    w = wfrac*R2
    chi_out = 1 - smooth((Rr - (R2 - w))/(2*w))       # 1 for r<R2-w, 0 for r>R2+w
    # operator blocks acting on psi: velocities, gradients
    U1, U2 = DY, -DX                                   # u = (psi_y, -psi_x)
    U1x, U1y, U2x, U2y = DXY, DYY, -DXX, -DXY
    dg = sp.diags
    a1, a2 = u1b - 1, u2b
    Bu1 = dg(a1) @ U1x + dg(a2) @ U1y + dg(u1x) @ U1 + dg(u1y) @ U2
    Bu2 = dg(a1) @ U2x + dg(a2) @ U2y + dg(u2x) @ U1 + dg(u2y) @ U2
    Wadv_psi = dg(wbx) @ U1 + dg(wby) @ U2            # u.grad wbar  (acts on psi)
    # boundary masks
    ix = np.repeat(np.arange(nx), ny); jy = np.tile(np.arange(ny), nx)
    bnd = (ix == 0) | (ix == nx-1) | (jy == 0) | (jy == ny-1)
    outflow = (ix == nx-1) & (jy > 0) & (jy < ny-1)
    # upwinded convection by the TOTAL mean flow: ubar1 d1 w (backward where ubar1>0) + ubar2 d2 w (central)
    def build(M):
        Mx, My = DX @ M, DY @ M
        Aww = lam*sp.identity(N) + dg(1 + M*a1) @ DXB + dg(M*a2) @ DY - NU*LAP
        Awp = dg(M) @ Wadv_psi + dg(Mx) @ Bu2 - dg(My) @ Bu1
        # rows: [psi eq: Lap psi + w = 0 ; w eq]; boundary rows replaced (vectorised)
        keep = sp.diags(np.concatenate([~bnd, ~bnd]).astype(float))
        A = keep @ sp.bmat([[LAP, sp.identity(N)], [Awp, Aww]], format='csr')
        bi = np.where(bnd)[0]; of = outflow[bi]
        rows = np.concatenate([bi, N + bi, N + bi[of]])
        cols = np.concatenate([bi, N + bi, N + bi[of] - ny])
        vals = np.concatenate([np.ones(len(bi)), np.ones(len(bi)), -np.ones(of.sum())])
        A = A + sp.csr_matrix((vals, (rows, cols)), shape=(2*N, 2*N))
        return A.tocsc().astype(complex)
    sig = 1.0; gg = np.exp(-(X**2 + Y**2)/sig**2)/(np.pi*sig**2)
    rhs = {'fx': -(-2*Y/sig**2)*gg, 'fy': (-2*X/sig**2)*gg}   # curl f = d1 f2 - d2 f1
    out = {'k': k, 'R2': R2, 'nx': nx, 'ny': ny}
    sols = {}
    # parity fold y -> -y: fx (drag) => psi, w odd; fy (lift) => even.  A_half = R A_full E (exact on symmetric data)
    jmid = ny//2; assert abs(yg[jmid]) < 1e-12
    def fold(par):
        keep_j = np.arange(jmid + (1 if par < 0 else 0), ny)
        idx = (ix[:, None] if False else None)
        half = np.where(np.isin(jy, keep_j))[0]                       # half-grid nodes (full index)
        pos = -np.ones(N, int); pos[half] = np.arange(len(half))
        mir = ix*ny + (ny-1-jy)                                        # mirror node
        rows, cols, vals = [], [], []
        for full in (np.arange(N),):
            h = pos[full]; hm = pos[mir[full]]
            a = h >= 0; rows += [full[a]]; cols += [h[a]]; vals += [np.ones(a.sum())]
            b = (h < 0) & (hm >= 0); rows += [full[b]]; cols += [hm[b]]; vals += [par*np.ones(b.sum())]
        E1 = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, len(half)))
        E = sp.block_diag([E1, E1], format='csr')
        Rm = sp.block_diag([E1.T.multiply(E1.T > 0)]*2, format='csr')  # restriction = pick own rows
        Rm = sp.csr_matrix(Rm)
        return E, Rm, half
    for f in forcings:
        par = -1 if f == 'fx' else 1
        E, Rm, half = fold(par)
        for tag, M in (('true', chi_in), ('hyb', chi_in*chi_out)):
            A = build(M); Ah = (Rm @ A @ E)
            nh = Ah.shape[0]; P = np.arange(nh).reshape(2, nh//2).T.ravel()
            ts = time.time()
            lu = spl.splu(Ah[P][:, P].tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.01, options=dict(SymmetricMode=True))
            b = np.zeros(2*N, complex); b[N:] = np.where(bnd, 0, rhs[f]); bh = Rm @ b
            xh = np.empty(nh, complex); xh[P] = lu.solve(bh[P]); x = E @ xh
            out.setdefault('resid', []).append(float(np.linalg.norm(A @ x - b)/np.linalg.norm(b)))
            sols[(tag, f)] = x[:N]; out['lu_s'] = round(time.time()-ts, 1); out['Nh'] = nh; del lu
    # H1 ring norms
    area = np.outer(np.gradient(xg), np.gradient(yg)).ravel()
    def h1(psi, mask):
        u1, u2 = U1 @ psi, U2 @ psi
        dd = [U1x @ psi, U1y @ psi, U2x @ psi, U2y @ psi]
        return np.sqrt(np.sum(area*mask*(abs(u1)**2 + abs(u2)**2 + sum(abs(q)**2 for q in dd))))
    rings = {'S1_scaled': (0.37*R2, 0.5*R2), 'S1_37_50': (37., 50.), 'S1_15_20': (15., 20.)}
    for f in forcings:
        for rn, (a, b) in rings.items():
            if b > 0.6*R2 + 1e-9 and rn != 'S1_scaled': continue
            mask = ((Rr >= a) & (Rr <= b)).astype(float)
            nt = h1(sols[('true', f)], mask); nd = h1(sols[('hyb', f)] - sols[('true', f)], mask)
            out['rho_%s_%s' % (f, rn)] = float(nd/nt)
        # edge-relative mismatch: ||d|| on the edge ring [0.9R2, R2] vs ||u_true|| there
        mask = ((Rr >= 0.9*R2) & (Rr <= R2)).astype(float)
        out['edge_%s' % f] = float(h1(sols[('hyb', f)] - sols[('true', f)], mask)/h1(sols[('true', f)], mask))
        mask = ((Rr >= 1.5*R2) & (Rr <= 2*R2)).astype(float)
        out['far_%s' % f] = float(h1(sols[('hyb', f)] - sols[('true', f)], mask)/h1(sols[('true', f)], mask))
    out['sec'] = round(time.time()-t0, 1)
    if verbose: print(json.dumps(out), flush=True)
    if return_fields: return out, sols, (xg, yg)
    return out
MEAN = Mean()
if __name__ == '__main__':
    ks = [int(a) for a in sys.argv[1].split(',')]; Rs = [float(a) for a in sys.argv[2].split(',')]
    kw = json.loads(sys.argv[3]) if len(sys.argv) > 3 else {}
    for R2 in Rs:
        for k in ks: run(k, R2, **kw)
