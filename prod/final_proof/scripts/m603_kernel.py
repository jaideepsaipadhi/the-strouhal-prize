"""m603_kernel.py -- scaled-down prototype of the per-harmonic time-mean block at the doc-80 layout (86_COST_M603).

Builds a SYNTHETIC operator with the exact sparsity structure of gal_jac.time_mean_block on
RadialBasis.from_layout('doc80', scale=s) (C^2 element-local radial coupling, m-band bm through the
mean-field angular modes), with Stokes-like values:
    A[m,m'] = nu <Lap_m phi_i, Lap_m phi_j>_W d_{mm'} + i k Om <grad phi_i, grad phi_j>_m d_{mm'}
              + <Lap_m phi_i, U_d(r) (phi_j' + i m' phi_j / r)>_W,   d = m - m', |d| <= bm
with U_d(r) = base (d = +-1) + Oseen-wake mean field A(r) exp(-d^2 sig(r)^2 / 2), sig = sqrt(2 nu / r).
The eight global 'pi rows' per m (72 pairing; measured rank 2, see 86 sec.1) are NOT included: they are
bordered (86 sec.3.3).  Values are a stand-in; only structure / scaling are measured here.

Usage:
  python3 m603_kernel.py lu    <scale> <M list> <bm> [orders]      # pc LU fill/time per ordering
  python3 m603_kernel.py cert  <scale> <M list> <bm>               # certinv2 time/RSS on the element partition
  python3 m603_kernel.py band  [tol]                               # mean-field angular bandwidth d_e(tol) per element
Read-only use of certinv2.py and gal/.
"""
import os, sys, time, resource, json
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'gal'))
from gal_basis import RadialBasis

NU = 2/65; OM = 0.876


def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6


def sig(r): return np.sqrt(2*NU/r)


def wake_amp(r): return 0.6*(1 - np.exp(-(r - 1)))/np.sqrt(r)


def Ud(d, r):
    u = wake_amp(r)*np.exp(-0.5*d*d*sig(r)**2)
    if abs(d) == 1: u = u + 0.5*(1 - 1/r**2)
    return u


def radial(basis):
    rq, wq = basis.quad()
    E = [sp.csr_matrix(np.where(np.abs(Ed := basis.eval(rq, d)) > 0, Ed, 0.0)) for d in range(3)]
    return rq, wq*rq, E


def build(basis, M, bm, k=1):
    rq, W, (E0, E1, E2) = radial(basis)
    nj = basis.n; nm = 2*M + 1
    ri = sp.diags(1/rq); Wd = sp.diags(W)
    blocks = {}
    lap = {}
    for m in range(-M, M + 1):
        lap[m] = (E2 + ri @ E1 - m*m*(ri @ ri @ E0)).tocsr()
    for m in range(-M, M + 1):
        Lm = lap[m]
        visc = NU*(Lm.T @ Wd @ Lm)
        grad = E1.T @ Wd @ E1 + m*m*(E0.T @ Wd @ ri @ ri @ E0)
        for mp in range(max(-M, m - bm), min(M, m + bm) + 1):
            d = m - mp
            adv = Lm.T @ Wd @ sp.diags(Ud(d, rq)) @ (E1 + 1j*mp*(ri @ E0))
            B = adv if d else (visc + 1j*k*OM*grad + adv)
            blocks[(m + M, mp + M)] = sp.csr_matrix(B)
    A = sp.bmat([[blocks.get((i, j)) for j in range(nm)] for i in range(nm)], format='csc')
    return A.astype(complex)


def parts_for(basis, M, realified=True):
    nj = basis.n; nm = 2*M + 1
    el = np.array([basis.elem_of(j) for j in range(nj)])
    isv = np.zeros(nj, bool)
    for (i, q), j in basis.vertex_idx.items(): isv[j] = True
    isv[np.asarray(basis.trace_idx)] = True
    node = {}
    for (i, q), j in basis.vertex_idx.items(): node[j] = i
    for q, j in enumerate(basis.trace_idx): node[j] = len(basis.nodes) - 1
    reps = 2 if realified else 1
    N = nm*nj
    idx = np.arange(N*reps); jr = idx % nj
    E = el.max() + 1
    elems = [idx[(~isv[jr]) & (el[jr] == e)] for e in range(E)]
    elems = [I for I in elems if len(I)]
    nodes = sorted(set(node.values()))
    nd = np.array([node.get(j, -1) for j in range(nj)])
    iface = [idx[isv[jr] & (nd[jr] == i)] for i in nodes]
    return dict(elems=elems, iface=[g for g in iface if len(g)])


def nd_perm(basis, M, leaf=256):
    """Geometric nested dissection on the (m, radial) grid: separators are one radial node's vertex dofs for an
    m-range (size 3*dm) or one m-line over an element range (size ~ nj_range); the smaller is chosen."""
    nj = basis.n; nm = 2*M + 1
    el = np.array([basis.elem_of(j) for j in range(nj)])
    vnode = -np.ones(nj, int)
    for (i, q), j in basis.vertex_idx.items(): vnode[j] = i
    for q, j in enumerate(basis.trace_idx): vnode[j] = len(basis.nodes) - 1
    nE = len(basis.nodes) - 1
    # radial 'cells': cell 2e+1 = bubbles of element e, cell 2i = vertex dofs of node i
    cell = np.where(vnode >= 0, 2*vnode, 2*el + 1)
    bycell = [np.where(cell == c)[0] for c in range(2*nE + 1)]
    out = []
    def rec(m0, m1, c0, c1):          # m in [m0,m1), cells in [c0,c1]
        size = (m1 - m0)*sum(len(bycell[c]) for c in range(c0, c1 + 1))
        if size <= leaf or (m1 - m0 <= 1 and c1 - c0 <= 2):
            for m in range(m0, m1):
                for c in range(c0, c1 + 1): out.extend(m*nj + bycell[c])
            return
        # candidate radial separator: an even cell (node) near the middle, strictly inside
        nodes = [c for c in range(c0 + 1, c1) if c % 2 == 0]
        sr = None
        if nodes:
            cm = min(nodes, key=lambda c: abs(c - (c0 + c1)/2)); sr = (m1 - m0)*len(bycell[cm])
        sm = sum(len(bycell[c]) for c in range(c0, c1 + 1)) if m1 - m0 >= 3 else None
        if sr is not None and (sm is None or sr <= sm):
            rec(m0, m1, c0, cm - 1); rec(m0, m1, cm + 1, c1)
            for m in range(m0, m1): out.extend(m*nj + bycell[cm])
        elif sm is not None:
            mm = (m0 + m1)//2
            rec(m0, mm, c0, c1); rec(mm + 1, m1, c0, c1)
            for c in range(c0, c1 + 1): out.extend(mm*nj + bycell[c])
        else:
            for m in range(m0, m1):
                for c in range(c0, c1 + 1): out.extend(m*nj + bycell[c])
    rec(0, nm, 0, 2*nE)
    p = np.array(out); assert len(p) == nm*nj and len(np.unique(p)) == len(p)
    return p


def realify(B):
    return sp.bmat([[B.real, -B.imag], [B.imag, B.real]], format='csr')


def run_lu(scale, Ms, bm, orders=('NATURAL', 'MMD_AT_PLUS_A', 'COLAMD')):
    b = RadialBasis.from_layout('doc80', scale=scale)
    out = []
    for M in Ms:
        t = time.time(); A = build(b, M, bm); tb = time.time() - t
        for o in orders:
            t = time.time()
            try:
                if o.startswith('ND'):          # ND bm-aware: bm>1 m-lines need bm-wide separators (approx.: use as is)
                    pp = nd_perm(b, M); B = A[pp][:, pp].tocsc()
                    lu = spla.splu(B, permc_spec='NATURAL', diag_pivot_thresh=0.01); A_ = B
                else:
                    lu = spla.splu(A, permc_spec=o, diag_pivot_thresh=(1.0 if o == 'NATURAL' else 0.1)); A_ = A
                nnz = lu.L.nnz + lu.U.nnz; tf = time.time() - t
                x = lu.solve(np.ones(A.shape[0], complex)); rr = np.linalg.norm(A_ @ x - 1)/np.sqrt(A.shape[0])
            except Exception as e:
                nnz, tf, rr = -1, time.time() - t, str(e)[:40]
            r = dict(scale=scale, nj=b.n, M=M, bm=bm, n=A.shape[0], nnzA=A.nnz, order=o, nnzLU=nnz,
                     fill_per_row=nnz/A.shape[0], t_fact=round(tf, 2), t_build=round(tb, 2), res=rr, rss=rss_gb())
            print(json.dumps(r), flush=True); out.append(r)
    return out


def run_cert(scale, Ms, bm):
    import certinv2 as C2
    b = RadialBasis.from_layout('doc80', scale=scale)
    for M in Ms:
        A = build(b, M, bm); L = realify(A); P = parts_for(b, M)
        n = L.shape[0]; w = np.ones(n)
        t = time.time(); r0 = rss_gb()
        o = C2.certify2(L, P, w, near=1)
        tt = time.time() - t
        ne = max(len(I) for I in P['elems']); s = max(len(g) for g in P['iface'])
        rec = dict(scale=scale, nj=b.n, M=M, bm=bm, n=n, E=len(P['elems']), ne_max=ne, s_max=s, n_G=sum(len(g) for g in P['iface']),
                   t=round(tt, 2), rss=rss_gb(), bound=o['bound'], c_F=o.get('c_F'), refined=o.get('rows_refined'))
        if n <= 6000:
            Li = np.linalg.inv(L.toarray()); rec['true'] = float(np.abs(Li).sum(1).max()); rec['ratio'] = rec['bound']/rec['true']
        print(json.dumps(rec, default=float), flush=True)


def run_band(tol=1e-12):
    b = RadialBasis.from_layout('doc80')
    rows = []
    for e in range(len(b.nodes) - 1):
        a, c = b.nodes[e], b.nodes[e + 1]
        r = a                                   # sig decreasing in r: widest band at the outer node c; use c
        dmax = int(np.ceil(np.sqrt(2*np.log(1/tol))/sig(c)))
        rows.append((e, round(a, 3), round(c, 3), dmax))
        print("elem %2d [%8.3f,%8.3f]  d_e(tol=%.0e) = %d" % (e, a, c, tol, dmax))
    return rows


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'lu':
        orders = sys.argv[5].split(',') if len(sys.argv) > 5 else ('NATURAL', 'MMD_AT_PLUS_A', 'COLAMD')
        run_lu(float(sys.argv[2]), [int(x) for x in sys.argv[3].split(',')], int(sys.argv[4]), orders)
    elif cmd == 'cert':
        run_cert(float(sys.argv[2]), [int(x) for x in sys.argv[3].split(',')], int(sys.argv[4]))
    elif cmd == 'band':
        run_band(float(sys.argv[2]) if len(sys.argv) > 2 else 1e-12)


# ---------------------------------------------------------------- pc quality (86 sec.4): condensed pc with m-band-truncated Schur
def run_pcq(scale, M, bm_true, bm_pc, wS_list, k=1):
    b = RadialBasis.from_layout('doc80', scale=scale)
    A = build(b, M, bm_true, k=k).tocsr(); nj = b.n; N = A.shape[0]
    Apc = build(b, M, bm_pc, k=k).tocsr()
    isv = np.zeros(nj, bool)
    for (_, _), j in b.vertex_idx.items(): isv[j] = True
    isv[np.asarray(b.trace_idx)] = True
    idx = np.arange(N); jr = idx % nj; mI = idx//nj
    I = idx[~isv[jr]]; G = idx[isv[jr]]
    AII = Apc[I][:, I].tocsc(); AIG = Apc[I][:, G]; AGI = Apc[G][:, I]; AGG = Apc[G][:, G]
    luI = spla.splu(AII, permc_spec='COLAMD')
    S = AGG.toarray() - AGI @ luI.solve(AIG.toarray())
    mG = mI[G]
    rhs = np.random.default_rng(0).standard_normal(N) + 0j
    res = {}
    def gm(Pop, tag):
        cnt = [0]
        def cb(x): cnt[0] += 1
        x, info = spla.gmres(A, rhs, M=Pop, rtol=float(os.environ.get('PCQ_RTOL','1e-6')), restart=120, maxiter=40, callback=cb, callback_type='pr_norm')
        rr = np.linalg.norm(A @ x - rhs)/np.linalg.norm(rhs)
        res[tag] = (cnt[0], float(rr)); print(tag, cnt[0], '%.1e' % rr, flush=True)
    luF = spla.splu(Apc.tocsc(), permc_spec='COLAMD')
    gm(spla.LinearOperator(A.shape, luF.solve, dtype=complex), 'exact LU of bm_pc=%d' % bm_pc)
    for wS in wS_list:
        St = np.where(np.abs(mG[:, None] - mG[None, :]) <= wS, S, 0)
        luS = spla.splu(sp.csc_matrix(St), permc_spec='COLAMD')
        nnzS = int((St != 0).sum())
        def ap(r, luS=luS):
            rI, rG = r[I], r[G]
            yI = luI.solve(rI); xG = luS.solve(rG - AGI @ yI); xI = yI - luI.solve(AIG @ xG)
            x = np.empty(N, complex); x[I] = xI; x[G] = xG; return x
        gm(spla.LinearOperator(A.shape, ap, dtype=complex), 'condensed wS=%d (S nnz %d / %d)' % (wS, nnzS, S.size))
    gm(None, 'no pc')
    return res


if __name__ == '__main__' and sys.argv[1] == 'pcq':
    run_pcq(float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), [int(x) for x in sys.argv[6].split(',')])
