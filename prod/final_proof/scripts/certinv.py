"""certinv.py -- certified inverse bounds for per-harmonic blocks B_k (and block-tridiagonal-in-k couplings).
38_CERTINV.md is the documentation.

PROBLEM.  L is a real n x n matrix, sparse or dense (for a complex block B_k, use realify(B_k)).  Optionally there is
an entrywise radius matrix Lrad >= 0, where the TRUE operator is some L* with |L* - L| <= Lrad.  The weighted inf-norm is
    ||x||_w = max_i |x_i| / w_i ,     ||M||_w = max_i  (1/w_i) sum_j |M_ij| w_j     (induced norm; w > 0 are floats).
OUTPUT, rigorous:
    alpha >= ||A||_w ,  delta >= ||I - A L*||_w ,  and, if delta < 1,  ||L*^{-1}||_w <= alpha / (1 - delta).
Here A is the (never stored) float matrix whose ROWS are the computed columns y_i ~ L^{-T} e_i.
Every i-th row of A and of E = I - A L* is produced from ONE column solve, so the work splits over column ranges
(`--cols a:b`), with no communication.  A job reports max_i over its range, and `combine` takes the max.

RIGOR (round-to-nearest IEEE double; no directed rounding needed).  Let u = 2^-53 and gamma_p = p u/(1 - p u).
  * Y is whatever the solver returns.  It is only required to be finite, and the bound does not trust its accuracy.
  * r~ = fl(E_cols - fl(L^T Y)).  L^T has at most p nonzeros per row.  For every summation order (FMA allowed):
      |fl(L^T y) - L^T y| <= gamma_p |L^T||y| ,  and the subtraction adds at most u|r~|.
    With the radius:  |e_i - L*^T y| <= |r~|(1+u) + gamma_p |L^T||y| + Lrad^T |y|.
  * The nonnegative quantities G = |L^T||Y| and H = Lrad^T|Y| and the weighted sums are evaluated in float.  Any
    float expression tree of depth <= d built from nonnegative terms with + and * underestimates its exact value by at most
    the factor (1+u)^d.  So the final scalars are multiplied by (1+u)^d with d = n + p + 16, and gamma_p is doubled
    (2 >= (1+u)^(p+2)).  A final absolute 1e-280*max(w)/min(w) covers underflow and flush-to-zero.
  The proof owns the statement that L (with Lrad) encloses the exact operator.  This script owns everything after that.

FACTORISATIONS.  The approximate solve y = L^{-T} b may be any of these (rigor never depends on which one):
  'dense'  LAPACK getrf (BLAS-3).  Fastest for dense spectral blocks.
  'splu'   SuperLU on the sparse L^T.
  'cond'   element-wise static condensation.  Each element's interior DOFs I_e are eliminated by dense LU, and the
           interface Schur complement S = M_GG - sum_e M_Ge M_ee^{-1} M_eG is factored dense.  This requires M[I_e, I_f] = 0
           for e != f, which is asserted.

CLI
  python3 certinv.py cert  L.npz [--rad R.npz] [--w w.npy] [--fac dense|splu|cond] [--elems E.npz] [--cols a:b]
                           [--chunk c] [--workers P] [--out part.json]
  python3 certinv.py combine part*.json
  python3 certinv.py model n [--nnzlu X --nnzL Y] [--chunk c] [--workers P]   # memory/time model
  python3 certinv.py selftest {rand|spec|tridiag|cond}                  # sandbox tests (each <= 60 s)
L.npz is a scipy.sparse.save_npz file, or an np.savez file holding 'L' (dense).  E.npz holds 'iface' plus 'e0','e1',...
"""
import sys, os, json, time, math, argparse
import numpy as np, scipy.sparse as sp, scipy.linalg as sla, scipy.sparse.linalg as spla

U = 2.0**-53


def gam(p): return p*U/(1 - p*U)


def realify(B):
    """complex (n,n) -> real (2n,2n) acting on (Re z, Im z)."""
    if sp.issparse(B):
        return sp.bmat([[B.real, -B.imag], [B.imag, B.real]], format='csr')
    return np.block([[B.real, -B.imag], [B.imag, B.real]])


def block_tridiag(blocks, nk):
    """blocks[(k,kp)] -> a sparse matrix with block rows/cols 0..nk-1.  Absent blocks are zero."""
    return sp.bmat([[blocks.get((k, kp)) for kp in range(nk)] for k in range(nk)], format='csr')


# ------------------------------------------------------------------ factorisations of M = L^T (solve M y = b)
class DenseF:
    def __init__(self, M):
        self.lu = sla.lu_factor(M.toarray() if sp.issparse(M) else np.array(M, order='F'), check_finite=False)
        self.nbytes = self.lu[0].nbytes

    def solve(self, B): return sla.lu_solve(self.lu, B, check_finite=False)


class SpluF:
    def __init__(self, M):
        self.lu = spla.splu(sp.csc_matrix(M), permc_spec='COLAMD')
        self.nbytes = 12*(self.lu.L.nnz + self.lu.U.nnz)

    def solve(self, B): return self.lu.solve(np.asfortranarray(B))


class CondF:
    """static condensation.  elems = list of index arrays (element interiors); iface = index array; disjoint cover."""
    def __init__(self, M, elems, iface):
        M = sp.csr_matrix(M); n = M.shape[0]; self.n = n
        self.E = [np.asarray(e) for e in elems]; self.G = np.asarray(iface)
        cover = np.concatenate(self.E + [self.G]); assert len(cover) == n and len(np.unique(cover)) == n, "not a partition"
        lab = np.full(n, -1); [lab.__setitem__(e, i) for i, e in enumerate(self.E)]
        C = M.tocoo(); li, lj = lab[C.row], lab[C.col]
        assert not np.any((li >= 0) & (lj >= 0) & (li != lj) & (C.data != 0)), "interiors of different elements couple"
        Mc = M.tocsc(); self.MGe, self.MeG, self.lue, self.W = [], [], [], []
        Sg = M[self.G][:, self.G].toarray()
        for e in self.E:
            Mee = M[e][:, e].toarray(); lu = sla.lu_factor(Mee, check_finite=False)
            MeG = M[e][:, self.G].toarray(); MGe = sp.csr_matrix(M[self.G][:, e])
            W = sla.lu_solve(lu, MeG, check_finite=False)
            Sg -= MGe @ W
            self.lue.append(lu); self.MGe.append(MGe); self.MeG.append(MeG); self.W.append(W)
        self.luS = sla.lu_factor(Sg, check_finite=False)
        self.nbytes = sum(l[0].nbytes + w.nbytes + m.nbytes for l, w, m in zip(self.lue, self.W, self.MeG)) + self.luS[0].nbytes

    def solve(self, B):
        B = np.asarray(B); X = np.empty_like(B, dtype=float); bG = B[self.G].astype(float).copy(); ze = []
        for e, lu, MGe in zip(self.E, self.lue, self.MGe):
            z = sla.lu_solve(lu, B[e], check_finite=False); ze.append(z); bG -= MGe @ z
        xG = sla.lu_solve(self.luS, bG, check_finite=False); X[self.G] = xG
        for e, z, W in zip(self.E, ze, self.W): X[e] = z - W @ xG
        return X


def make_factor(L, fac='dense', elems=None, iface=None):
    M = L.T
    if fac == 'dense': return DenseF(M)
    if fac == 'splu': return SpluF(M)
    if fac == 'cond': return CondF(M, elems, iface)
    raise ValueError(fac)


# ------------------------------------------------------------------ the certificate
def _chunk_bounds(Lt, Ltabs, Lradt, F, w, winv, cols, p, n):
    """rigorous per-column bounds for columns `cols`: eta_i >= (1/w_i) sum_j |E_ij| w_j and al_i >= (1/w_i) sum_j |A_ij| w_j."""
    c = len(cols)
    B = np.zeros((n, c)); B[cols, np.arange(c)] = 1.0
    Y = F.solve(B)
    if not np.all(np.isfinite(Y)): raise FloatingPointError("non-finite solve")
    R = B - Lt @ Y                         # r~ = fl(E - fl(L^T Y))
    Ya = np.abs(Y)
    T = np.abs(R) + (2*gam(p))*(Ltabs @ Ya)  # |r| <= |r~|(1+u) + gamma_p|L^T||Y|  ((1+u) absorbed in the depth factor)
    if Lradt is not None: T += Lradt @ Ya
    eta = (w @ T)*winv[cols]
    al = (w @ Ya)*winv[cols]
    return eta, al


def certify(L, w=None, Lrad=None, fac='dense', elems=None, iface=None, cols=None, chunk=512, workers=1, F=None, verbose=False):
    L = sp.csr_matrix(L); n = L.shape[0]
    w = np.ones(n) if w is None else np.asarray(w, float); assert np.all(w > 0) and np.all(np.isfinite(w))
    winv = 1.0/w
    Lt = L.T.tocsr(); Ltabs = abs(Lt).tocsr(); p = int(np.diff(Lt.indptr).max())
    if L.nnz > 0.25*n*n:                     # dense block: BLAS-3 residuals (same error model, p <= n)
        Lt = Lt.toarray(); Ltabs = np.abs(Lt)
    Lradt = None
    if Lrad is not None:
        Lradt = sp.csr_matrix(Lrad).T.tocsr(); assert Lradt.data.min(initial=0) >= 0
        if not np.all(np.isfinite(Lradt.data)): raise ValueError("non-finite Lrad")
    if not np.all(np.isfinite(L.data)): raise ValueError("non-finite L")
    t0 = time.time()
    if F is None: F = make_factor(L, fac, elems, iface)
    tf = time.time() - t0
    cols = np.arange(n) if cols is None else np.asarray(cols)
    parts = [cols[i:i+chunk] for i in range(0, len(cols), chunk)]
    global _G; _G = (Lt, Ltabs, Lradt, F, w, winv, p, n)
    if workers > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(workers) as pool: res = pool.map(_work, parts)
    else:
        res = [_work(c) for c in parts]
    eta = np.concatenate([r[0] for r in res]); al = np.concatenate([r[1] for r in res])
    d = n + p + 16; fac_up = (1 + U)**d * (1 + 4*U)             # depth factor, plus pow/round slack
    fac_up = float(np.nextafter(fac_up, 2)); fl0 = 1e-280*float(w.max()/w.min())   # underflow / FTZ floor
    out = dict(n=n, p=p, ncols=int(len(cols)), cols=[int(cols.min()), int(cols.max())+1],
               delta=float(eta.max())*fac_up + fl0, alpha=float(al.max())*fac_up + fl0,
               argmax_delta=int(cols[eta.argmax()]), argmax_alpha=int(cols[al.argmax()]),
               t_factor=tf, t_cert=time.time()-t0-tf, fac=type(F).__name__, factor_GB=F.nbytes/1e9)
    out.update(_final(out['delta'], out['alpha']))
    if verbose: print(json.dumps(out))
    return out


def _work(c):
    Lt, Ltabs, Lradt, F, w, winv, p, n = _G
    return _chunk_bounds(Lt, Ltabs, Lradt, F, w, winv, c, p, n)


def _final(delta, alpha):
    if not delta < 1: return dict(inv_bound=None)
    # alpha/(1-delta) rounded up: compute with a guard of 4 ulps
    b = alpha/(1 - delta); return dict(inv_bound=float(b*(1 + 8*U)))


def combine(files):
    P = [json.load(open(f)) for f in files]
    n = P[0]['n']; assert all(q['n'] == n for q in P)
    cov = np.zeros(n, bool)
    for q in P: cov[q['cols'][0]:q['cols'][1]] = True
    delta = max(q['delta'] for q in P); alpha = max(q['alpha'] for q in P)
    out = dict(n=n, complete=bool(cov.all()), delta=delta, alpha=alpha, **_final(delta, alpha))
    if not out['complete']: out['inv_bound'] = None; out['missing'] = int((~cov).sum())
    return out


# ------------------------------------------------------------------ model
def model(n, nnzlu=None, chunk=256, workers=64, nnzL=None, sec_per_nnz=2.5e-9):
    """memory (GB) / time model.
    dense (nnzlu None): factor n^2*8 B, work = 2n^3/3 + 6n^3 flop (solve + two residual GEMMs), at 0.13 TF (pod measured).
    sparse/cond: factor 12*nnzlu B, L and |L| (plus transposes) 4*12*nnzL B, shared by fork.  Per column the cost is
    sec_per_nnz*(nnzlu + 2*nnzL) single-core seconds (sandbox-measured 2.5e-9 s/nnz on condensed element blocks).
    Per worker: 5 dense n x chunk float64 arrays."""
    wGB = 5*n*chunk*8/1e9
    if nnzlu is None:
        fGB = n*n*8/1e9; flop = 2*n**3/3 + 6*float(n)**3
        return dict(n=n, factor_GB=fGB, per_worker_GB=wGB, total_GB=2*fGB + workers*wGB, flop=flop, hours_at_0p13TF=flop/0.13e12/3600)
    nnzL = nnzL or nnzlu; fGB = 12*nnzlu/1e9; lGB = 48*nnzL/1e9
    core_s = n*sec_per_nnz*(nnzlu + 2*nnzL)
    return dict(n=n, factor_GB=fGB, L_GB=lGB, per_worker_GB=wGB, total_GB=fGB + lGB + workers*wGB,
                core_hours=core_s/3600, wall_min_ideal=core_s/workers/60)


# ------------------------------------------------------------------ arb reference (small n only)
def arb_reference(L, Y, w, prec=256, inverse=True):
    """exact (ball) ||I - Y^T L||_w and ||L^{-1}||_w using python-flint arb_mat.  Returns the (lower, upper) of each."""
    import flint
    flint.ctx.prec = prec
    Ld = L.toarray() if sp.issparse(L) else np.asarray(L); n = Ld.shape[0]
    La = flint.arb_mat(Ld.tolist()); At = flint.arb_mat(Y.T.tolist())
    E = flint.arb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)]) - At*La
    def wnorm(M):
        lo = hi = 0.0
        for i in range(n):
            s = flint.arb(0)
            for j in range(n): s += abs(M[i, j])*flint.arb(w[j])
            s = s/flint.arb(w[i]); m = float(s.mid()); r = float(s.rad())
            lo = max(lo, m - r); hi = max(hi, m + r)
        return lo, hi
    out = dict(delta=wnorm(E))
    if inverse: out['inv'] = wnorm(La.inv())
    return out


def _wnorm_np(M, w): return float(((np.abs(M)*w[None, :]).sum(1)/w).max())


# ------------------------------------------------------------------ self-tests
SPEC_N = (24, 25, 2)


def spec_blocks(ks=(0, 1, 2), coupled=False):
    """per-harmonic raw blocks (PcHarm keep_raw) at N24/Np25/K2 about the stored orbit; optionally the harm2 matrix."""
    sys.path.insert(0, '/root/cyl/prod')
    import spec_core, spec_pc, spec_newton as SN
    S = spec_core.Spec(*SPEC_N); S.set_conj(on=False); S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
    spec_pc.PcHarm.WAKE_DEFAULT = True
    x = SN.S_proj(S, np.load('/root/cyl/prod/orbit65_N24_Np25_K2.npy'))
    o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np; w1 = 0.5*(w1 + w1[:, rv])
    ph = (w1/np.vdot(w1, w1).real).ravel()
    if coupled:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import spec_pc2
        spec_pc2.PcCoupled.KEEP_A = True
        pc = spec_pc2.PcCoupled(S, None, x, 'fixRe', 0.0, ph, 50.0, verbose=False)
        return pc.A_raw, pc.coff
    pc = spec_pc.PcHarm(S, None, x, 'fixRe', 0.0, ph, 50.0, xi='exact', parity=True, keep_raw=set(ks), dealias=True)
    return {k: pc.raw[k][0] for k in ks}


def _report(tag, c, ref=None, true_inv=None):
    s = "%s n=%d  delta<=%.3e alpha<=%.4e  ||L^-1||<=%.4e" % (tag, c['n'], c['delta'], c['alpha'], c['inv_bound'] or np.nan)
    if ref:
        s += "\n   arb: delta in [%.3e,%.3e]  ||L^-1|| in [%.6e,%.6e]" % (*ref['delta'], *ref.get('inv', (np.nan, np.nan)))
        ok = c['delta'] >= ref['delta'][1] and ('inv' not in ref or c['inv_bound'] >= ref['inv'][1])
        s += "\n   RIGOROUS: %s   tightness inv_bound/true = %.6f" % (ok, c['inv_bound']/ref['inv'][0] if 'inv' in ref else np.nan)
        assert ok
    if true_inv: s += "\n   float ||L^-1|| = %.6e   ratio %.6f" % (true_inv, c['inv_bound']/true_inv)
    s += "\n   times: factor %.2fs cert %.2fs (%s)" % (c['t_factor'], c['t_cert'], c['fac'])
    print(s, flush=True)


def _Y(L, fac='dense', **kw):
    F = make_factor(sp.csr_matrix(L), fac, **kw); return F.solve(np.eye(L.shape[0])), F


def selftest(which):
    rng = np.random.default_rng(1)
    if which == 'rand':
        for n, fac in ((150, 'splu'), (150, 'dense')):
            L = sp.random(n, n, 0.05, random_state=2, format='csr') + sp.diags(3 + rng.random(n)); L = L.tocsr()
            w = 10**rng.uniform(-2, 2, n)
            Lrad = abs(L)*2**-50
            for rad in (None, Lrad):
                Y, F = _Y(L, fac)
                c = certify(L, w, rad, F=F, chunk=64)
                ref = arb_reference(L, Y, w, inverse=True)
                if rad is not None:   # arb check of the worst corner is not an enclosure test; only report
                    print("  (with Lrad=2^-50|L|: delta<=%.3e)" % c['delta']); continue
                _report("rand/%s" % fac, c, ref)
    elif which == 'spec':
        t = time.time(); B = spec_blocks((1,))[1]; print("extract %.1fs" % (time.time()-t))
        L = realify(B); n = L.shape[0]
        w = 10**np.random.default_rng(3).uniform(-1, 1, n)   # a nontrivial weight
        Ls = sp.csr_matrix(L)
        c = certify(Ls, w, fac='dense', chunk=256); Y, F = _Y(Ls)
        t = time.time(); ref = arb_reference(Ls, Y, w, prec=192, inverse=True); print("arb %.1fs" % (time.time()-t))
        _report("spec k=1 N24/Np25 (realified)", c, ref, true_inv=_wnorm_np(np.linalg.inv(L), w))
    elif which == 'tridiag':
        A, off = spec_blocks(coupled=True); n = A.shape[0]
        w = np.ones(n)
        L = sp.csr_matrix(A)
        c = certify(L, w, fac='dense', chunk=512, workers=2)
        _report("harm2 coupled k=0..2 N24/K2 (block-tridiag+)", c, true_inv=_wnorm_np(np.linalg.inv(A), w))
        # arb spot check of the residual on the argmax column and 20 random columns
        import flint; flint.ctx.prec = 192
        Y, F = _Y(L); La = flint.arb_mat(A.tolist()); cols = [c['argmax_delta']] + list(rng.choice(n, 20, replace=False))
        worst = 0.0
        for i in cols:
            yi = flint.arb_mat([[v] for v in Y[:, i]]); ri = flint.arb_mat.transpose(La)*yi
            s = sum((abs((1.0 if j == i else 0.0) - ri[j, 0]) for j in range(n)), flint.arb(0))
            worst = max(worst, float(s.mid() + s.rad()))
        print("   arb spot-check max_i sum_j|E_ij| on %d cols = %.3e  <= delta: %s" % (len(cols), worst, worst <= c['delta']))
        assert worst <= c['delta']
    elif which == 'cond':
        # synthetic radial-element structure: ne elements x (pi interior + shared interface) in r, Np-dense in phi
        ne, pe, Np = 12, 6, 13; nr = ne*pe + 1; n = nr*Np
        Dr = np.zeros((nr, nr))
        for e in range(ne):
            s = slice(e*pe, e*pe + pe + 1); Dr[s, s] += rng.standard_normal((pe+1, pe+1)) + 8*np.eye(pe+1)
        Dp = rng.standard_normal((Np, Np)) + 6*np.eye(Np)
        L = sp.csr_matrix(sp.kron(sp.csr_matrix(Dr), sp.identity(Np)) + sp.kron(sp.identity(nr), sp.csr_matrix(Dp)))
        ifn = np.arange(0, nr, pe)                     # interface radial nodes
        iface = (ifn[:, None]*Np + np.arange(Np)).ravel()
        elems = [((e*pe + np.arange(1, pe))[:, None]*Np + np.arange(Np)).ravel() for e in range(ne)]
        w = 10**rng.uniform(-1, 1, n)
        cs = certify(L, w, fac='cond', elems=elems, iface=iface, chunk=256)
        cd = certify(L, w, fac='splu', chunk=256)
        Y, _ = _Y(L, 'cond', elems=elems, iface=iface)
        ref = arb_reference(L, Y, w, inverse=True)
        _report("cond (static condensation, n=%d, |iface|=%d)" % (n, len(iface)), cs, ref)
        _report("splu same matrix", cd, None, true_inv=_wnorm_np(np.linalg.inv(L.toarray()), w))
    else:
        raise ValueError(which)


def _load(path):
    if path.endswith('.npz'):
        try: return sp.load_npz(path).tocsr()
        except Exception: return sp.csr_matrix(np.load(path)['L'])
    return sp.csr_matrix(np.load(path))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('args', nargs='*')
    ap.add_argument('--rad'); ap.add_argument('--w'); ap.add_argument('--fac', default='dense'); ap.add_argument('--elems')
    ap.add_argument('--cols'); ap.add_argument('--chunk', type=int, default=256); ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--out'); ap.add_argument('--nnzlu', type=float); ap.add_argument('--nnzL', type=float)
    a = ap.parse_args()
    if a.cmd == 'selftest': return selftest(a.args[0] if a.args else 'rand')
    if a.cmd == 'combine': print(json.dumps(combine(a.args), indent=1)); return
    if a.cmd == 'model':
        print(json.dumps(model(int(float(a.args[0])), a.nnzlu, a.chunk, a.workers, a.nnzL), indent=1)); return
    if a.cmd == 'cert':
        L = _load(a.args[0]); n = L.shape[0]
        Lrad = _load(a.rad) if a.rad else None; w = np.load(a.w) if a.w else None
        el = ifc = None
        if a.fac == 'cond':
            Z = np.load(a.elems); ifc = Z['iface']; el = [Z['e%d' % i] for i in range(len(Z.files) - 1)]
        cols = None
        if a.cols: c0, c1 = (int(v) for v in a.cols.split(':')); cols = np.arange(c0, min(c1, n))
        out = certify(L, w, Lrad, a.fac, el, ifc, cols, a.chunk, a.workers)
        s = json.dumps(out, indent=1); print(s)
        if a.out: open(a.out, 'w').write(s)
        return
    raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
