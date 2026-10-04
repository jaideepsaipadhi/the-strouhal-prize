"""er_box.py -- 126 §2: Dirichlet-edge reflection d (Lemma 117-R) for the Oseen far-field operator, computed directly.
d solves the HOMOGENEOUS Oseen problem  (lam + d_1 - nu Lap) u + grad p = 0, div u = 0  inside the core edge (square
[-Re,Re]^2), with Dirichlet data d = -u^T on the edge, u^T an EXACT outgoing Oseen field (closed form):
   dip  : u = grad(x/r^2)                     (potential dipole; any k)
   W0   : psi = theta,      theta = e^{Kx} K0(kap r), K = 1/(2nu), kap^2 = K^2 + lam/nu   (circulation/lift-type wake)
   W1   : psi = d_1 theta                                                             (zero-circulation wake)
   drag : u = grad(ln r)/(2K) + grad(theta)/(2K) - theta e1   (k = 0 only: Lamb's drag Oseenlet, source + wake flux)
psi-omega FD, nonuniform tensor grid clustered to nu at the edge, first-order upwind d_1 in the vorticity equation
(numerical viscosity h/2 in the bulk: flagged), cubic one-sided Thom condition for the wall vorticity.
Output: rho_R = ||d||_{H1(S1)} / ||u^T||_{H1(S1)} on the ring S1 = {rho_c' < r < rho_c}, per (k, family, R_e).
IND (float, discretisation-dependent; refinement check in the log).  usage: python3 er_box.py [h0=0.25] [quick]"""
import sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.special import kve
import os
NU = 2/65; OM = 0.436271; KW = 1/(2*NU)
SCHEME = os.environ.get('ER_SCHEME', 'central')

def grid1(Re, h0, hmin):
    """nodes on [-Re, Re]: geometric refinement (ratio 1.2) from h0 down to hmin at both ends."""
    hs = []; h = hmin
    while h < h0: hs.append(h); h *= 1.2
    edge = np.cumsum([0] + hs); Lc = Re - edge[-1]
    n = max(2, int(np.ceil(2*Lc/h0))); mid = np.linspace(-Lc, Lc, n + 1)
    return np.concatenate([-Re + edge[:-1], mid, (Re - edge[:-1])[::-1]])

def fields(fam, lam, X, Y):
    """exact outgoing Oseen field: returns (u1, u2)."""
    r = np.hypot(X, Y); kap = np.sqrt(KW**2 + lam/NU + 0j)
    E = np.exp(KW*X - kap*r); k0 = kve(0, kap*r)*E; k1 = kve(1, kap*r)*E
    th = k0; thx = KW*k0 - kap*X/r*k1; thy = -kap*Y/r*k1
    if fam == 'dip':
        return (Y**2 - X**2)/r**4 + 0j, -2*X*Y/r**4 + 0j
    if fam == 'W0':
        return -thy, thx
    if fam == 'drag':
        return X/r**2/(2*KW) + thx/(2*KW) - th, Y/r**2/(2*KW) + thy/(2*KW)
    if fam == 'W1':   # psi = theta_x : u = (-theta_xy, theta_xx)
        k2 = kap**2*k0 + kap*k1/r            # helpers for second derivatives of K0(kap r)e^{Kx}
        # d_ij [e^{Kx}K0] = e^{Kx}[K^2 d_i1 d_j1 K0 + K(d_i1 dK0_j + d_j1 dK0_i) + dK0_ij]
        dK0x = -kap*X/r*k1; dK0y = -kap*Y/r*k1
        dxx = kap**2*k0*X*X/r**2 + kap*k1*(2*X*X/r**3 - 1/r)
        dxy = kap**2*k0*X*Y/r**2 + kap*k1*(2*X*Y/r**3)
        thxx = KW**2*k0 + 2*KW*dK0x + dxx; thxy = KW*dK0y + dxy
        return -thxy, thxx
    raise ValueError(fam)

def d1mat(x, upwind=False):
    n = len(x); rows, cols, vals = [], [], []
    for i in range(1, n - 1):
        hm, hp = x[i] - x[i-1], x[i+1] - x[i]
        if upwind: rows += [i, i]; cols += [i-1, i]; vals += [-1/hm, 1/hm]
        else:
            rows += [i]*3; cols += [i-1, i, i+1]; vals += [-hp/(hm*(hm+hp)), (hp-hm)/(hm*hp), hm/(hp*(hm+hp))]
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
def d2mat(x):
    n = len(x); rows, cols, vals = [], [], []
    for i in range(1, n - 1):
        hm, hp = x[i] - x[i-1], x[i+1] - x[i]
        rows += [i]*3; cols += [i-1, i, i+1]; vals += [2/(hm*(hm+hp)), -2/(hm*hp), 2/(hp*(hm+hp))]
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
def dgrid(f, x, axis):
    return np.gradient(f, x, axis=axis, edge_order=2)

def solve_reflection(lam, Re, h0, fams):
    x = grid1(Re, h0, NU/2); n = len(x); X, Y = np.meshgrid(x, x, indexing='ij')
    I = sp.identity(n, format='csr'); D2 = d2mat(x); D1u = d1mat(x, True)
    Lap = sp.kron(D2, I) + sp.kron(I, D2); Dx = sp.kron(d1mat(x, SCHEME == 'upwind'), I)
    N = n*n; idx = np.arange(N).reshape(n, n)
    bnd = np.zeros((n, n), bool); bnd[0, :] = bnd[-1, :] = bnd[:, 0] = bnd[:, -1] = True
    inter = ~bnd; bi = idx[bnd]; ii = idx[inter]
    # unknowns: psi (all nodes; boundary rows = identity to data), omega (all nodes)
    Z = sp.csr_matrix((N, N))
    Rp = sp.lil_matrix((N, 2*N), dtype=complex)
    A_int_psi = sp.hstack([Lap, sp.identity(N)]).tocsr()            # omega + Lap psi = 0
    A_int_om = sp.hstack([Z, lam*sp.identity(N) + Dx - NU*Lap]).tocsr()
    rows = [A_int_psi[ii], A_int_om[ii]]
    # boundary psi rows: psi = g
    Bpsi = sp.csr_matrix((np.ones(len(bi)), (np.arange(len(bi)), bi)), shape=(len(bi), 2*N))
    rows.append(Bpsi)
    # boundary omega rows (Thom, cubic): omega_b + psi_nn + psi_tt = 0; psi_nn = 2 a2 from psi_b, psi_1, psi_2, g_s
    # psi(s) = pb + gs s + a2 s^2 + a3 s^3 through (s1, p1), (s2, p2):  a2 = c0 pb + c1 p1 + c2 p2 + cg gs
    br, bc, bv = [], [], []; bmeta = []
    def add_side(ib_list, i1_list, i2_list, s1, s2, sidetag, tang):
        M = np.array([[s1**2, s1**3], [s2**2, s2**3]]); Mi = np.linalg.inv(M)
        for (ib, i1, i2) in zip(ib_list, i1_list, i2_list):
            # [a2,a3] = Mi @ [p1 - pb - gs s1, p2 - pb - gs s2]
            c1, c2 = Mi[0]; c0 = -(c1 + c2); cg = -(c1*s1 + c2*s2)
            r = len(bmeta); bmeta.append((ib, sidetag, 2*cg))
            br.extend([r]*4); bc.extend([N + ib, ib, i1, i2]); bv.extend([1.0, 2*c0, 2*c1, 2*c2])
    s1, s2 = x[1] - x[0], x[2] - x[0]
    js = np.arange(1, n - 1)
    add_side(idx[0, js], idx[1, js], idx[2, js], s1, s2, 'L', js)
    add_side(idx[-1, js], idx[-2, js], idx[-3, js], s1, s2, 'R', js)
    add_side(idx[js, 0], idx[js, 1], idx[js, 2], s1, s2, 'B', js)
    add_side(idx[js, -1], idx[js, -2], idx[js, -3], s1, s2, 'T', js)
    for (ci, (a, b)) in enumerate([((0, 0), ((1, 0), (0, 1))), ((0, -1), ((1, -1), (0, -2))), ((-1, 0), ((-2, 0), (-1, 1))), ((-1, -1), ((-2, -1), (-1, -2)))]):
        r = len(bmeta); bmeta.append((idx[a], 'C', 0.0))
        br += [r]*3; bc += [N + idx[a], N + idx[b[0]], N + idx[b[1]]]; bv += [1.0, -0.5, -0.5]
    Bom = sp.csr_matrix((bv, (br, bc)), shape=(len(bmeta), 2*N))
    rows.append(Bom)
    A = sp.vstack(rows).tocsr().astype(complex)
    # banded reordering: unknown (psi_p, om_p) -> (2p, 2p+1); equation rows keyed by (node, type)
    rkey = np.concatenate([2*ii, 2*ii + 1, 2*bi, 2*np.array([m[0] for m in bmeta]) + 1])
    rperm = np.argsort(rkey, kind='stable'); cperm = np.empty(2*N, int); cperm[0::2] = np.arange(N); cperm[1::2] = N + np.arange(N)
    Ab = A[rperm][:, cperm].tocsc()
    t = time.time(); lub = sla.splu(Ab, permc_spec='NATURAL', diag_pivot_thresh=0.0, options=dict(SymmetricMode=True)); tf = time.time() - t
    class _LU:
        def solve(self, b):
            z = lub.solve(b[rperm]); out_ = np.empty_like(z); out_[cperm] = z; return out_
    lu = _LU()
    # ring S1 geometry
    out = {}
    for fam in fams:
        u1, u2 = fields(fam, lam, X, Y)
        # perimeter psi^T: counterclockwise walk, d psi = u2 dx - u1 dy
        walk = [(i, 0) for i in range(n)] + [(n-1, j) for j in range(1, n)] + [(i, n-1) for i in range(n-2, -1, -1)] + [(0, j) for j in range(n-2, 0, -1)]
        wi = np.array([w[0] for w in walk]); wj = np.array([w[1] for w in walk])
        px, py = X[wi, wj], Y[wi, wj]; a1, a2 = u1[wi, wj], u2[wi, wj]
        # trapezoid; closure check against the first node
        dpsi = 0.5*(a2[1:] + a2[:-1])*np.diff(px) - 0.5*(a1[1:] + a1[:-1])*np.diff(py)
        close = 0.5*(a2[0] + a2[-1])*(px[0] - px[-1]) - 0.5*(a1[0] + a1[-1])*(py[0] - py[-1])
        psiw = np.concatenate([[0], np.cumsum(dpsi)]); closure = abs(psiw[-1] + close)/max(np.abs(psiw).max(), 1e-300)
        gT = np.zeros((n, n), complex); gT[wi, wj] = psiw
        g = -gT                                     # d = -u^T on the edge
        # inward normal derivative of psi_d: L: psi_x = u2 ; R: -psi_x = -u2 ; B: psi_y = -u1 ; T: -psi_y = u1   (for u^T), negate for d
        rhs = np.zeros(2*N + 0, complex)
        nint = 2*len(ii); rhs_full = np.zeros(A.shape[0], complex)
        rhs_full[nint:nint + len(bi)] = g[bnd]
        # tangential second derivative of g along each side
        gtt = np.zeros((n, n), complex)
        for sl, ax in (((0, slice(None)), 'y'), ((-1, slice(None)), 'y'), ((slice(None), 0), 'x'), ((slice(None), -1), 'x')):
            line = g[sl]; gtt[sl] = np.gradient(np.gradient(line, x), x)
        off = nint + len(bi)
        for r, (ib, tag, cgt) in enumerate(bmeta):
            if tag == 'C': continue
            i, j = divmod(ib, n)
            gs = {'L': -u2[i, j], 'R': u2[i, j], 'B': u1[i, j], 'T': -u1[i, j]}[tag]   # d: negated u^T value
            rhs_full[off + r] = -(cgt*gs) - gtt[i, j]
        sol = lu.solve(rhs_full)
        psi = sol[:N].reshape(n, n)
        du1 = -dgrid(psi, x, 1); du2 = dgrid(psi, x, 0)
        out[fam] = dict(du1=du1, du2=du2, u1=u1, u2=u2, closure=closure)
    return x, X, Y, out, tf, A.shape[0]

def h1_ring(a1, a2, x, X, Y, lo, hi):
    msk = (np.hypot(X, Y) >= lo) & (np.hypot(X, Y) <= hi)
    w = np.outer(np.gradient(x), np.gradient(x))
    s = 0.0
    for f in (a1, a2):
        s += (abs(f)**2*w)[msk].sum() + (abs(dgrid(f, x, 0))**2*w)[msk].sum() + (abs(dgrid(f, x, 1))**2*w)[msk].sum()
    return np.sqrt(s)

if __name__ == '__main__':
    h0 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
    quick = len(sys.argv) > 2
    R1, rc = 2.0, 12.0; rcp = rc*np.exp(-np.log(rc/R1)/5)
    Res = [float(v) for v in os.environ.get('ER_RES', '13,14,16,20,28').split(',')]
    ks = [(k, 1j*k*OM) for k in map(int, os.environ.get('ER_KS', '0,1,2,4,16').split(','))]
    print(f"# er_box h0={h0} nu={NU:.4f} S1=[{rcp:.2f},{rc}] (R1={R1}, 112 equal layout scaled)")
    for (k, lam) in ks:
        fams = ['dip', 'W0', 'W1'] + (['drag'] if k == 0 else [])
        for Re in Res:
            t = time.time(); x, X, Y, out, tf, nA = solve_reflection(lam, Re, h0, fams)
            line = f"k={k:2d} R_e={Re:5.1f} gap={Re-rc:5.1f} n={nA:7d} ({time.time()-t:4.0f}s) |"
            for fam in fams:
                o = out[fam]
                num = h1_ring(o['du1'], o['du2'], x, X, Y, rcp, rc); den = h1_ring(o['u1'], o['u2'], x, X, Y, rcp, rc)
                line += f" {fam}: {num/den:.2e}"
            print(line + f"  | psi closure {max(o['closure'] for o in out.values()):.0e}", flush=True)
