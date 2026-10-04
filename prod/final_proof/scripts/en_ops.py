# en_ops: operator assembly for 155 (edge-norm).  IND (float).
# Same discretisation as we_solve.py (134) -- psi-omega FD on a stretched box, mask-exact curl(M B u) --
# refactored so that (i) the LU is reused for a BASIS of right-hand sides, (ii) several time harmonics
# j in J can be coupled through the orbit's k=1 oscillation (Floquet block-tridiagonal operator).
#   block j:  (i j Om) w_j + d1 w_j - nu Lap w_j + curl(M B0 u_j)
#             + eps * curl(M B1 u_{j-1}) + eps * curl(M B1* u_{j+1}) = curl f_j
#   B0 u = (ubar0-e1).grad u + u.grad ubar0,   B1 u = ubar1.grad u + u.grad ubar1  (real field = ubar0 + 2Re ubar1 e^{i t})
#   curl(M B1 u) = M[ubar1.grad w + u.grad wbar1] + M_x (B1u)_2 - M_y (B1u)_1   (exact, div-free)
# TRUE: M = chi_in(r);  HYBRID: M = chi_in*chi_out(r;R2)  (Oseen-e1 exterior, harmonics decoupled = exact per-k DtN).
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from we_solve import grid1, d1w, MEAN
from we_mean import NU
from scipy.interpolate import RegularGridInterpolator
HERE = os.path.dirname(os.path.abspath(__file__))
C1 = os.path.join(HERE, 'en_mean1_cache.npz')
RB1 = 90.0   # pol_k16 k=1 harmonic trusted for r <= RB1 (edge layer of the r=100 Galerkin domain beyond)

def load_h1():
    """k=1 harmonic of pol_k16 on a polar grid (u_r, u_th, zeta), complex; coefficient of e^{i Om t}."""
    if os.path.exists(C1):
        z = np.load(C1); return z['r'], z['th'], z['Ur'], z['Ut'], z['Z']
    sys.path.insert(0, os.path.join(HERE, 'gal')); os.environ.setdefault('GAL_LIFT', '0')
    import gal_core as gc
    d = np.load('/root/cyl/dnsval/pol_k16.npz', allow_pickle=True); meta = json.loads(str(d['meta'])); s = meta['size']
    size = '%d,%d,%d,%d' % (s['elems'], s['p'], s['M'], s['K']); C = gc._core_for(size); c, Om = gc.unpack_x(d['x'], size)
    r = np.concatenate([np.geomspace(1, 10, 200, endpoint=False), np.linspace(10, 100, 500)])
    th = 2*np.pi*np.arange(1024)/1024
    ur, ut, z, _ = C.fields(c, r); E = np.exp(1j*np.outer(C.mv, th)); K = C.K
    f = lambda a: np.einsum('mr,mt->rt', a, E)
    Ur, Ut, Z = f(ur[K+1]), f(ut[K+1]), f(z[K+1])
    np.savez(C1, r=r, th=th, Ur=Ur, Ut=Ut, Z=Z); return r, th, Ur, Ut, Z

class Mean1:
    """ubar1 (u1,u2,omega) complex. r<=RB1: pol_k16. r>RB1, x>0: convected continuation
    f(x,y) = f(x_b(y),y) exp(i alpha (x-x_b)), alpha complex, fitted on the axis between x=70 and x=RB1.
    r>RB1, x<=0: radial projection * (RB1/r)^2 (potential decay; upstream fluctuation is ~1e-3)."""
    def __init__(self):
        r, th, Ur, Ut, Z = load_h1()
        thp = np.concatenate([th, [2*np.pi]]); w = lambda A: np.concatenate([A, A[:, :1]], 1)
        self.I = [RegularGridInterpolator((r, thp), w(A)) for A in (Ur, Ut, Z)]
        # fit alpha from u2 (largest on axis for the even-psi harmonic) along y in [-8,8]
        y = np.linspace(-8, 8, 33)
        a = self.pol(np.full_like(y, 70.0), y)[1]; b = self.pol(np.full_like(y, RB1 - 1e-6), y)[1]
        ratio = np.vdot(a, b)/np.vdot(a, a)
        self.alpha = np.log(ratio)/(1j*(RB1 - 70.0))
    def pol(self, x, y):
        r = np.clip(np.hypot(x, y), 1, 100); t = np.mod(np.arctan2(y, x), 2*np.pi); p = np.stack([r, t], -1)
        Ur, Ut, Z = (I(p) for I in self.I)
        return Ur*np.cos(t) - Ut*np.sin(t), Ur*np.sin(t) + Ut*np.cos(t), Z
    def __call__(self, x, y):
        x = np.asarray(x, float); y = np.asarray(y, float); r = np.hypot(x, y)
        u1, u2, om = self.pol(x, y)
        out = r > RB1
        dn = out & (x > 0)
        yb = np.clip(y[dn], -RB1*0.999, RB1*0.999); xb = np.sqrt(RB1**2 - yb**2)
        a1, a2, a3 = self.pol(xb, yb); ph = np.exp(1j*self.alpha*(x[dn] - xb))
        u1[dn], u2[dn], om[dn] = a1*ph, a2*ph, a3*ph
        up = out & (x <= 0); s = (RB1/r[up]); xs, ys = x[up]*s, y[up]*s
        a1, a2, a3 = self.pol(xs, ys)
        u1[up], u2[up], om[up] = a1*s**2, a2*s**2, a3*s**3
        return u1, u2, om

class Setup:
    def __init__(self, k, R2=100.0, J=None, frac=0.1, h0=0.4, box=(2, 3, 2), rin=(6., 9.), wfrac=0.02, hres=8, eps=1.0):
        Om = MEAN.Om; self.k, self.R2, self.Om = k, R2, Om
        self.J = [k] if J is None else list(J); self.eps = eps
        Lx0, Lx1, Ly = max(box[0]*R2, 300), max(box[1]*R2, 400), max(box[2]*R2, 300)
        ks = [j for j in self.J if j != 0]
        if ks:
            caps = [(2*np.pi/(j*Om)/hres, 3/(NU*(j*Om)**2) + 20) for j in ks]
            hcap = lambda s: min([c for c, X in caps if -5 < s < X] + [1e9])
        else: hcap = None
        xg = grid1(-Lx0, Lx1, h0, frac, hcap); yg = grid1(-Ly, Ly, h0, frac*1.1)
        self.xg, self.yg = xg, yg; nx, ny = len(xg), len(yg); N = nx*ny; self.nx, self.ny, self.N = nx, ny, N
        Cx, Sx, Bx = d1w(xg); Cy, Sy, _ = d1w(yg)
        Ix, Iy = sp.identity(nx, format='csr'), sp.identity(ny, format='csr')
        DX, DY = sp.kron(Cx, Iy, 'csr'), sp.kron(Ix, Cy, 'csr'); DXB = sp.kron(Bx, Iy, 'csr')
        DXX, DYY = sp.kron(Sx, Iy, 'csr'), sp.kron(Ix, Sy, 'csr'); LAP = DXX + DYY; DXY = DX @ DY
        X, Y = np.meshgrid(xg, yg, indexing='ij'); X, Y = X.ravel(), Y.ravel(); Rr = np.hypot(X, Y)
        self.X, self.Y, self.Rr = X, Y, Rr
        self.DX, self.DY = DX, DY
        u1b, u2b, wb = MEAN(X, Y); u1m, u2m, wm = MEAN(X, -Y)
        u1b, u2b, wb = (u1b + u1m)/2, (u2b - u2m)/2, (wb - wm)/2
        def smooth(t): t = np.clip(t, 0, 1); return t*t*(3-2*t)
        chi_in = smooth((Rr - rin[0])/(rin[1]-rin[0])); w = wfrac*R2
        chi_out = 1 - smooth((Rr - (R2 - w))/(2*w))
        self.M = {'true': chi_in, 'hyb': chi_in*chi_out}
        U1, U2 = DY, -DX; U1x, U1y, U2x, U2y = DXY, DYY, -DXX, -DXY
        self.U = (U1, U2, U1x, U1y, U2x, U2y)
        dg = sp.diags; a1, a2 = u1b - 1, u2b
        g = lambda A, D: D @ A
        def Bops(v1, v2, wv):
            v1x, v1y, v2x, v2y = g(v1, DX), g(v1, DY), g(v2, DX), g(v2, DY); wx, wy = g(wv, DX), g(wv, DY)
            B1 = dg(v1) @ U1x + dg(v2) @ U1y + dg(v1x) @ U1 + dg(v1y) @ U2
            B2 = dg(v1) @ U2x + dg(v2) @ U2y + dg(v2x) @ U1 + dg(v2y) @ U2
            return B1, B2, dg(wx) @ U1 + dg(wy) @ U2
        self.B0 = Bops(a1, a2, wb)
        self.a1, self.a2 = a1, a2
        self.DXB, self.LAP = DXB, LAP
        if len(self.J) > 1:
            M1 = Mean1(); self.alpha = M1.alpha
            v1, v2, wv = M1(X, Y); m1, m2, mw = M1(X, -Y)
            v1, v2, wv = (v1 - m1)/2, (v2 + m2)/2, (wv + mw)/2       # k=1 harmonic: psi even in y
            self.ub1 = (v1, v2, wv)
            self.B1 = Bops(v1, v2, wv); self.B1c = Bops(v1.conj(), v2.conj(), wv.conj())
            self.DXc, self.DYc = DX, DY
        ix = np.repeat(np.arange(nx), ny); jy = np.tile(np.arange(ny), nx); self.ix, self.jy = ix, jy
        self.bnd = (ix == 0) | (ix == nx-1) | (jy == 0) | (jy == ny-1)
        self.outflow = (ix == nx-1) & (jy > 0) & (jy < ny-1)
        self.area = np.outer(np.gradient(xg), np.gradient(yg)).ravel()

    def block_diag_op(self, j, M):
        N, dg = self.N, sp.diags; DX, DY = self.DX, self.DY
        lam = 1j*j*self.Om
        Mx, My = DX @ M, DY @ M
        B1, B2, Wa = self.B0
        Aww = lam*sp.identity(N) + dg(1 + M*self.a1) @ self.DXB + dg(M*self.a2) @ DY - NU*self.LAP
        Awp = dg(M) @ Wa + dg(Mx) @ B2 - dg(My) @ B1
        return Aww, Awp
    def coup_op(self, M, conj=False):
        """curl(M B1 u) acting on psi of the neighbour harmonic, plus ubar1.grad w on its omega."""
        dg = sp.diags; DX, DY = self.DX, self.DY; Mx, My = DX @ M, DY @ M
        v1, v2, wv = self.ub1
        if conj: v1, v2 = v1.conj(), v2.conj()
        B1, B2, Wa = self.B1c if conj else self.B1
        # B1 op here = v.grad u + u.grad v  (includes the v.grad(u) velocity terms); vorticity form:
        Cww = self.eps*(dg(M*v1) @ DX + dg(M*v2) @ DY)
        Cwp = self.eps*(dg(M) @ Wa + dg(Mx) @ B2 - dg(My) @ B1)
        return Cww, Cwp
    def build(self, tag):
        M = self.M[tag]; N = self.N; nb = len(self.J)
        keep = sp.diags(np.concatenate([~self.bnd, ~self.bnd]).astype(float))
        bi = np.where(self.bnd)[0]; of = self.outflow[bi]
        rows = np.concatenate([bi, N + bi, N + bi[of]]); cols = np.concatenate([bi, N + bi, N + bi[of] - self.ny])
        vals = np.concatenate([np.ones(len(bi)), np.ones(len(bi)), -np.ones(of.sum())])
        BC = sp.csr_matrix((vals, (rows, cols)), shape=(2*N, 2*N))
        blocks = [[None]*nb for _ in range(nb)]
        if nb > 1: Cp = self.coup_op(M); Cm = self.coup_op(M, conj=True)
        Z = sp.csr_matrix((N, N))
        for a, j in enumerate(self.J):
            Aww, Awp = self.block_diag_op(j, M)
            blocks[a][a] = (keep @ sp.bmat([[self.LAP, sp.identity(N)], [Awp, Aww]], format='csr') + BC)
            if nb > 1:
                if a > 0:        # from j-1 via ubar1
                    Cww, Cwp = Cp; blocks[a][a-1] = keep @ sp.bmat([[Z, Z], [Cwp, Cww]], format='csr')
                if a < nb - 1:   # from j+1 via conj(ubar1)
                    Cww, Cwp = Cm; blocks[a][a+1] = keep @ sp.bmat([[Z, Z], [Cwp, Cww]], format='csr')
        return sp.bmat(blocks, format='csc').astype(complex)
    def fold(self, par):
        """y-parity fold; block a gets parity par*(-1)^(J[a]-J[0]) (shedding symmetry)."""
        N, ny, ix, jy = self.N, self.ny, self.ix, self.jy; jmid = ny//2
        Es, Rs = [], []
        for j in self.J:
            p = par*(-1)**(j - self.J[0])
            keep_j = np.arange(jmid + (1 if p < 0 else 0), ny)
            half = np.where(np.isin(jy, keep_j))[0]; pos = -np.ones(N, int); pos[half] = np.arange(len(half))
            mir = ix*ny + (ny-1-jy); full = np.arange(N); h = pos[full]; hm = pos[mir]
            a = h >= 0; b = (h < 0) & (hm >= 0)
            E1 = sp.csr_matrix((np.concatenate([np.ones(a.sum()), p*np.ones(b.sum())]),
                                (np.concatenate([full[a], full[b]]), np.concatenate([h[a], hm[b]]))), shape=(N, len(half)))
            R1 = sp.csr_matrix((np.ones(a.sum()), (h[a], full[a])), shape=(len(half), N))
            Es += [E1, E1]; Rs += [R1, R1]
        return sp.block_diag(Es, format='csr'), sp.block_diag(Rs, format='csr')
    def ring_op(self, a, b):
        """sparse G with ||G psi||_2 = H1(ring [a,b]) seminorm+L2 of u = grad^perp psi (126/134 definition)."""
        m = (self.Rr >= a) & (self.Rr <= b); idx = np.where(m)[0]; s = sp.diags(np.sqrt(self.area[idx]))
        return sp.vstack([s @ U[idx] for U in self.U], format='csr')
    def data_nodes(self, rmax, smin, upper=True):
        """force-data nodes: subsample of grid nodes in r<=rmax (y>=0) with spacing >= smin."""
        def sub(g):
            out = [];
            for i, v in enumerate(g):
                if abs(v) <= rmax + 1e-9 and (not out or v - g[out[-1]] >= smin - 1e-12): out.append(i)
            return np.array(out)
        I = sub(self.xg); Jy = sub(self.yg)
        if upper: Jy = Jy[self.yg[Jy] >= -1e-12]
        nodes = (I[:, None]*self.ny + Jy[None, :]).ravel()
        return nodes[self.Rr[nodes] <= rmax]
    def rhs_basis(self, nodes):
        """curl of nodal forces e_x delta_p, e_y delta_p:  curl f = d1 f2 - d2 f1 (same FD).  (N, 2n) sparse."""
        return sp.hstack([-self.DY[:, nodes], self.DX[:, nodes]], format='csc')

def lu(A):
    nh = A.shape[0]
    return spl.splu(A.tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.01, options=dict(SymmetricMode=True))

def gsvd_max(At, Ad, tols=(1e-3, 1e-5, 1e-7, 1e-9)):
    """sup_x ||Ad x||/||At x|| over x in the span, with At's small directions truncated at tol*smax."""
    U, s, Vh = np.linalg.svd(At, full_matrices=False)
    out = {}
    for t in tols:
        r = int((s > t*s[0]).sum()); P = Vh[:r].conj().T/s[:r]
        sv = np.linalg.svd(Ad @ P, compute_uv=False)
        out[t] = (float(sv[0]), r, [float(x) for x in sv[:4]])
    return out, s
