"""378: reduced (frozen-scale hybrid) outer zone as a LINEAR MAP on gal's packed unknowns.
Per radial dof j: x[:, j] = Q_j y_j (Q_j real orthonormal in gal's Fix(S)-packed layout).
  inner dofs (support touches r < r_d):  Fourier band |m| <= M_in   (+ frozen hybrid columns of outer elements they touch)
  outer dofs:                            union over supporting outer elements e of frozen hybrid columns at r_e = sqrt(a_e b_e)
F_red(y) = [Q_j^T R_packed[:, j]]_j (+ phase row),  J_red v = Q^T J (Q v)  -- gal's own residual / jac_action at band M."""
import numpy as np, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
sys.path[:0] = [os.path.join(SC, 'gal'), os.path.join(SC, 'a377')]
if 'GAL_RE' not in os.environ: raise SystemExit('[galred] set GAL_RE explicitly (gal_core silently defaults to 65; docs 858-889 were measured at the wrong Re, see 891)')
import gal_core as gc, gal_fourier as gf, gal_jac as gj
import hbasis as hb
def _svd(A, full_matrices=False):
    """gesdd, falling back to the slower but robust gesvd (894: gesdd failed to converge at K=10, Re 50)"""
    try: return np.linalg.svd(A, full_matrices=full_matrices)
    except np.linalg.LinAlgError:
        import scipy.linalg as _sl
        return _sl.svd(A, full_matrices=full_matrices, lapack_driver='gesvd')
def _kept_band(C, Om, k, bm):
    """v101: gal_pc._closure_parts(...)[:2] without its dense (nm, nm, n) einsums and the unused low-rank part."""
    import gal_jac as J, gal_bc as bc
    M, n = C.M, C.n; nm = 2*M + 1
    ti = np.asarray(C.basis.trace_idx)
    band = J._trace_rows_c(C, Om, k, k, bm)
    Omh = getattr(C, "Omega_current", None) if not J._rows_use_omega() else Om
    Omh = float(Om if Omh is None else Omh)
    b = C.basis
    cl = bc.closure_for(M, b.nodes[-1], 2.0 / C.nu)
    Ad, Bd = cl.dense_blocks(k, Omh)
    E = np.stack([b.eval(np.array([b.nodes[-1]]), d)[0] for d in range(4)], 0)
    mm = np.arange(nm); inb = np.abs(mm[:, None] - mm[None, :]) <= bm
    if (cl.dtn == "exact" or (k == 0 and getattr(cl, "k0", "off") == "arb")) and \
            os.environ.get("GAL_PC_OSEEN_SPLIT", "local") == "local":
        Bk = []
        for d in range(4):
            T = np.zeros((4, nm), complex); T[d] = 1.0
            _, b_ = bc.omega_from_psi(T, cl.R, M)
            Bk.append(cl.rows_from_omega(k, Omh, np.zeros((nm, nm), complex), np.diag(b_)).T.copy())
    else:
        Bk = [np.where(inb, B_, 0) for B_ in Bd]
    Akd = np.array([np.diag(A_) for A_ in Ad]); Bk = np.array(Bk)                    # (4, nm), (4, nm, nm)
    kept = {}
    for mo in range(nm):
        for mi in range(max(0, mo - bm), min(nm, mo + bm + 1)):
            blk = np.zeros((len(ti), n), complex)
            if mo == mi and mo != M: blk[0] = Akd[:, mo] @ E
            blk[1] = Bk[:, mo, mi] @ E
            if np.any(blk): kept[(mo, mi)] = blk
    return kept, band

class _BandLU:
    """LU of a sparse matrix with small bandwidth after reverse Cuthill-McKee reordering, via LAPACK zgbtrf/zgbtrs."""
    def __init__(self, A):
        from scipy.linalg import lapack
        from scipy.sparse.csgraph import reverse_cuthill_mckee
        A = A.tocsr(); n = A.shape[0]
        P = abs(A); self.p = np.asarray(reverse_cuthill_mckee((P + P.T).tocsr(), symmetric_mode=True))
        A = A[self.p][:, self.p].tocoo(); d = A.row - A.col
        self.kl, self.ku, self.n = int(max(d.max(), 0)), int(max((-d).max(), 0)), n
        f32 = os.environ.get('RED_BAND_F32') == '1'                 # 858: single-precision band LU (PC only)
        ab = np.zeros((2*self.kl + self.ku + 1, n), np.complex64 if f32 else complex)
        ab[self.kl + self.ku + A.row - A.col, A.col] = A.data
        self.lu, self.piv, info = (lapack.cgbtrf if f32 else lapack.zgbtrf)(ab, self.kl, self.ku)
        if info != 0: raise RuntimeError(f"zgbtrf info {info}")
        md = os.environ.get('RED_BAND_MMAP')                       # 859: keep band factors on disk (page cache), not in RSS
        if md:
            import uuid; os.makedirs(md, exist_ok=True); fn = os.path.join(md, 'band_%s.npy' % uuid.uuid4().hex)
            with open(fn, 'wb') as fh_:
                np.save(fh_, np.asfortranarray(self.lu)); fh_.flush(); os.fsync(fh_.fileno()); os.posix_fadvise(fh_.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
            del self.lu; self.lu = np.load(fn, mmap_mode='r')
        self.gb = (0 if md else self.lu.nbytes)/2**30; self._trs = lapack.cgbtrs if f32 else lapack.zgbtrs; self._dt = self.lu.dtype
    def __getstate__(self):                                          # 883: picklable (drop the LAPACK handle)
        d = dict(self.__dict__); d.pop('_trs', None); return d
    def __setstate__(self, d):
        from scipy.linalg import lapack
        self.__dict__.update(d); self._trs = lapack.cgbtrs if self._dt == np.complex64 else lapack.zgbtrs
    def solve(self, b):
        x, info = self._trs(self.lu, self.kl, self.ku, np.asarray(b)[self.p].astype(self._dt), self.piv); x = x.astype(complex)
        mm_ = getattr(self.lu, '_mmap', None)                        # 859: drop the mapped factor pages after use
        if mm_ is not None and os.environ.get('RED_MMAP_KEEP') != '1':
            import mmap as _mm
            try: mm_.madvise(_mm.MADV_DONTNEED)
            except Exception: pass
        out = np.empty_like(x); out[self.p] = x
        return out

class _BorderBandLU:
    """Outer-block solver: rows of a few boundary dofs (trace rows) couple globally; border them off.
    A = [[A_PP, A_PS], [A_SP, A_SS]]: A_PP banded (RCM + zgbtrf), Schur complement on S dense."""
    def __init__(self, A, dof, cen, gap=3.0):
        import scipy.linalg as sla
        A = A.tocsr(); Ac = A.tocoo()
        far = np.abs(cen[dof[Ac.row]] - cen[dof[Ac.col]]) > gap
        bd = np.unique(dof[Ac.row[far]]); Sm = np.isin(dof, bd)
        self.S, self.P = np.nonzero(Sm)[0], np.nonzero(~Sm)[0]
        App = A[self.P][:, self.P]; self.Aps = A[self.P][:, self.S].toarray(); self.Asp = A[self.S][:, self.P]
        self.band = _BandLU(App)
        Z = np.column_stack([self.band.solve(self.Aps[:, i]) for i in range(len(self.S))]) if len(self.S) else np.zeros((len(self.P), 0))
        Sc = A[self.S][:, self.S].toarray() - self.Asp @ Z
        self.sc = sla.lu_factor(Sc) if len(self.S) else None
        if os.environ.get('RED_C64_COUPLING') == '1': self.Aps = self.Aps.astype(np.complex64); self.Asp = self.Asp.astype(np.complex64)
        self.kl, self.ku = self.band.kl, self.band.ku
        self.gb = self.band.gb + (self.Aps.nbytes + Sc.nbytes)/2**30
        self.nS = len(self.S)
    def solve(self, b):
        import scipy.linalg as sla
        b = np.asarray(b, complex); bP, bS = b[self.P], b[self.S]
        y = self.band.solve(bP)
        if self.nS:
            xS = sla.lu_solve(self.sc, bS - self.Asp @ y)
            xP = (y - self.Z @ xS) if getattr(self, 'Z', None) is not None else self.band.solve(bP - self.Aps @ xS)   # 862: one band solve
        else:
            xS, xP = bS[:0], y
        x = np.empty_like(b); x[self.P] = xP; x[self.S] = xS
        return x

def _trim_heap():                                          # v114: glibc keeps freed medium arrays in its arenas -> RSS creep per k
    import gc as _gc, ctypes
    _gc.collect()
    try: ctypes.CDLL("libc.so.6").malloc_trim(0)
    except Exception: pass

def _pc_cache_save(cf, tag, A11, A21, A22, A12):          # v112: atomic write (tmp + rename) so a crash never leaves a torn file
    import scipy.sparse as sp
    d = {}
    for nm_, A in (('A11', A11), ('A21', A21), ('A22', A22), ('A12', A12)):
        A = A.tocsr(); dt = np.complex64 if os.environ.get('PC_CACHE_F32', '1') == '1' else A.dtype      # v112: f32 on disk (PC only; LU stays f64)
        d[nm_ + '_d'], d[nm_ + '_i'], d[nm_ + '_p'], d[nm_ + '_s'] = A.data.astype(dt), A.indices.astype(np.int32), A.indptr.astype(np.int64), np.array(A.shape)
    import shutil
    need = sum(v.nbytes for v in d.values()) + float(os.environ.get('PC_CACHE_MIN_FREE_GB', '8'))*2**30
    if shutil.disk_usage(os.path.dirname(cf)).free < need: return False          # v112: never fill the disk; just skip caching
    tmp = cf + '.tmp.npz'; np.savez(tmp, tag=np.array(tag), **d); os.replace(tmp, cf); return True

def _pc_cache_ok(cf, tag):
    try:
        with np.load(cf) as z: return str(z['tag']) == tag
    except Exception: return False

def _pc_cache_load(cf):
    import scipy.sparse as sp
    with np.load(cf) as z:
        g = lambda nm_: sp.csr_matrix((z[nm_ + '_d'].astype(complex), z[nm_ + '_i'], z[nm_ + '_p']), shape=tuple(z[nm_ + '_s']))
        return g('A11').tocsc(), g('A21'), g('A22').tocsc(), g('A12')


class Reduced:
    def __init__(self, size, r_d, M_in, n=20, s=0.8, m0=8, tol=1e-10, log=print):
        self.S = size; C = gc._core_for(size); self.C = C; K, M = C.K, C.M; b = C.basis; self.K, self.M = K, M
        nu = C.nu; self.nS = gf.fixS_dim(K, M, -1); self.n = C.n
        el = b.elems; self.el = el
        outer = [e for e, (a, bb) in enumerate(el) if a >= r_d - 1e-9]
        # dof supports
        sup = [set() for _ in range(C.n)]
        for e, (a, bb) in enumerate(el):
            r = np.linspace(a, bb, 7)[1:-1]
            V = np.abs(np.asarray(b.eval(r, 0))).max(0) + np.abs(np.asarray(b.eval(r, 1))).max(0)
            for j in np.nonzero(V > 1e-14)[0]: sup[j].add(e)
        self.dofcen = np.array([np.mean(sorted(sj)) if sj else -1.0 for sj in sup])        # v101: radial position (element units)
        NT = 4*M + 4; th = 2*np.pi*np.arange(NT)/NT
        def packcols(fcoef_list):
            """fcoef_list: list of (2M+1,) complex Fourier coefficient vectors -> real packed columns (all k, x {1, i})"""
            cols = []
            for fc in fcoef_list:
                for k in range(K+1):
                    for ph in (1.0, 1j):
                        c = np.zeros((2*K+1, 2*M+1, 1), complex); c[K+k, :, 0] = ph*fc
                        if k > 0: c[K-k, :, 0] = np.conj(ph*fc)[::-1]
                        c = gf.P_S(gf.make_real(c), -1); cols.append(gf.pack(c, -1)[:, 0])
            return np.array(cols).T
        def orth(A):
            if not np.isfinite(A).all(): raise ValueError(f"orth: {(~np.isfinite(A)).sum()} non-finite entries")
            try: U, sv, _ = _svd(A, full_matrices=False)
            except np.linalg.LinAlgError:                        # v101: gesdd can fail to converge; QR + gesvd fallback
                import scipy.linalg as sla
                Qa, Ra = np.linalg.qr(A); Ur, sv, _ = sla.svd(Ra, full_matrices=False, lapack_driver='gesvd'); U = Qa @ Ur
            return U[:, sv > tol*sv.max()]
        def orth_blocks(A):
            """v101: same span as orth(A), but the columns split into groups with disjoint row supports (one per harmonic k,
            or per (k, m) for Fourier-band columns): SVD each group, one global relative threshold."""
            if os.environ.get('RED_ORTH_BLOCKS', '0') != '1': return orth(A)
            import scipy.sparse as sp_, scipy.sparse.csgraph as cg
            nzr, nzc = np.nonzero(A); nr_, nc_ = A.shape
            G = sp_.coo_matrix((np.ones(len(nzr)), (nzr, nr_ + nzc)), shape=(nr_ + nc_,)*2)
            ncomp, lab = cg.connected_components(G, directed=False)
            clab = lab[nr_:]; parts = []
            for g in np.unique(clab):
                cols = np.nonzero(clab == g)[0]; rows = np.nonzero(lab[:nr_] == g)[0]
                if len(rows) == 0: continue
                Ug, svg, _ = _svd(A[np.ix_(rows, cols)], full_matrices=False)
                parts.append((rows, Ug, svg))
            smax = max(p[2].max() for p in parts)
            keep = [(rows, Ug[:, svg > tol*smax]) for rows, Ug, svg in parts]
            Qo = np.zeros((nr_, sum(u.shape[1] for _, u in keep))); o = 0
            for rows, u in keep:
                Qo[rows, o:o + u.shape[1]] = u; o += u.shape[1]
            return Qo
        # frozen hybrid columns -> Fourier coefficients |m| <= M
        mm = np.arange(-M, M+1); E = np.exp(-1j*np.outer(mm, th))/NT
        self.trunc = {}
        Hcols = {}
        for e in outer:
            re = np.sqrt(el[e][0]*el[e][1]); thc = th - 2*np.pi*(th > np.pi)          # centre theta at 0
            _w = os.environ.get('RED_WOUT' if re >= 24 else 'RED_WIN'); m0_, n_, s_ = (m0, n, s) if not _w else (int(_w.split(',')[0]), int(_w.split(',')[1]), float(_w.split(',')[2]))   # 896: richer angular basis for r > 24
            B = hb.basis_rderivs(re, thc, m0_, n_, s_, nu)[0]                             # (Nb, NT)
            F = B @ E.T                                                                # (Nb, 2M+1)
            back = F @ np.exp(1j*np.outer(mm, th)); self.trunc[e] = np.abs(back - B).max()/np.abs(B).max()
            Hcols[e] = list(F)
        tmax = os.environ.get('TRUNC_MAX')                       # v101: fail fast, before the expensive Q build
        if tmax is not None and max(self.trunc.values()) > float(tmax):
            raise SystemExit(f"ABORT (early): frozen-column truncation {max(self.trunc.values()):.1e} > {tmax} at band M={M}; raise M")
        log(f"[galred] frozen-column truncation {max(self.trunc.values()):.2e} OK")
        band = [np.eye(2*M+1)[M+m] for m in range(-M_in, M_in+1)]
        self.Q = []; self.W = []          # W: per-dof complex angular basis (2M+1, n_j) for the per-harmonic PC
        cache = {}; self.isband = []                        # v101: Q/W depend only on the column set -> build once per distinct set
        for j in range(C.n):
            if any(e not in outer for e in sup[j]): key = 'band'         # touches the inner zone: Fourier band only
            else: key = tuple(sorted(sup[j] & set(outer)))               # (zone convention: r_d node dofs carry M_in)
            if key not in cache:
                fl = band if key == 'band' else [v for e in key for v in Hcols[e]]
                if key == 'band': Wk = np.array(fl).T                     # v101: exact selection (keeps Wm sparse)
                else:
                    U, sv, _ = _svd(np.array(fl).T, full_matrices=False); Wk = U[:, sv > tol*sv.max()]
                cache[key] = (orth_blocks(packcols(fl)), Wk)
                log(f"[galred] basis set {key if key == 'band' else key[:3]} built ({len(cache)} sets, dof {j}/{C.n})")
            self.Q.append(cache[key][0]); self.W.append(cache[key][1]); self.isband.append(key == 'band')
        self.log = log
        self.dims = [q.shape[1] for q in self.Q]; self.N = sum(self.dims) + 1
        off = np.concatenate([[0], np.cumsum(self.dims)])           # v101: batch dofs sharing one Q (one GEMM per set)
        self.groups = []
        for key, (Qk, _) in cache.items():
            J = np.array([j for j in range(C.n) if self.Q[j] is Qk]); d = Qk.shape[1]
            self.groups.append((Qk, J, off[J][None, :] + np.arange(d)[:, None]))
        log(f"[galred] K={K} M={M} n_radial={C.n} outer elems {outer} (trunc err {max(self.trunc.values()):.1e}); reduced N={self.N} vs full {gc.x_len(size)}")
    def full(self, y):
        X = np.zeros((self.nS, self.n))
        for Qk, J, I in self.groups: X[:, J] = Qk @ y[I]
        if getattr(self.C, 'zone', None) is not None:          # zone size: hand gal its zone-packed vector
            return gc.pack_x(gf.unpack(X, self.K, self.M, -1), y[-1], self.S)
        return np.concatenate([X.ravel(), [y[-1]]])
    def red(self, xf):
        if getattr(self.C, 'zone', None) is not None:
            X = gf.pack(self.C.zone.unpack(np.asarray(xf[:-1], float)), -1)
        else:
            X = np.asarray(xf[:-1]).reshape(self.nS, self.n)
        return self._proj(X, xf[-1])
    def _proj(self, X, last):
        out = np.zeros(self.N)
        for Qk, J, I in self.groups: out[I] = Qk.T @ X[:, J]
        out[-1] = last; return out
    def F(self, y): return self.red(gc.residual(self.full(y), self.S))
    def Jv(self, y, v): return self.red(gj.jac_action(self.full(y), self.full(v), self.S))

    # ---------------- reduced Oseen PC: per harmonic k, (W^H B_k W)^{-1} with B_k = gal_jac block (k-diagonal Oseen + closure)
    def _rss(self):
        try: return int([l for l in open('/proc/self/status') if l.startswith('VmRSS')][0].split()[1])/2**20
        except Exception: return -1.0
    def build_pc(self, y, use_cache=False):
        import scipy.sparse as sp, scipy.linalg as sl, gal_jac as J, gal_pc as GP
        C = self.C; K, M, n = self.K, self.M, self.n; nm = 2*M + 1
        c, Om = gc.unpack_x(self.full(y), self.S)
        Cz = C if getattr(C, 'zone', None) is not None else None
        if Cz is not None: C = C._zfull if hasattr(C, '_zfull') else C
        rows, cols, vals = [], [], []; off = 0
        for j, Wj in enumerate(self.W):
            mi, ci = np.nonzero(np.abs(Wj) > 0)
            rows.append(mi*n + j); cols.append(off + ci); vals.append(Wj[mi, ci]); off += Wj.shape[1]
        Wm = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nm*n, off))
        self.Wm = Wm; self.lu = []
        KSET = [int(t) for t in os.environ['RED_KSET'].split(',')] if os.environ.get('RED_KSET') else None   # 858 test: build only these k
        for k in range(K + 1):
            ld = os.environ.get('RED_LOAD_DIR')
            LKS = [int(t) for t in os.environ['RED_LOAD_KSET'].split(',')] if os.environ.get('RED_LOAD_KSET') else None
            if ld and LKS is not None and k not in LKS and k != 0:
                self.split.append(None); self.lu.append(None); continue
            if ld and os.path.exists(os.path.join(ld, 'k%02d.npz' % k)):
                if k == 0:
                    ci = np.concatenate([np.full(Wj.shape[1], bool(b_)) for Wj, b_ in zip(self.W, self.isband)])
                    self.ii, self.oo = np.nonzero(ci)[0], np.nonzero(~ci)[0]
                    self.split = []
                d_ = np.load(os.path.join(ld, 'k%02d.npz' % k)); A11 = sp.load_npz(os.path.join(ld, 'k%02d_A11.npz' % k))
                import scipy.sparse.linalg as spla
                if os.environ.get('RED_PC_F32') == '1': A11 = A11.astype(np.complex64)
                lu1 = spla.splu(A11, permc_spec='COLAMD'); del A11
                bd = _BandLU.__new__(_BandLU); bd.lu = np.load(str(d_['bandfile']), mmap_mode='r'); bd.p = d_['p']; bd.piv = d_['piv']
                bd.kl, bd.ku = int(d_['kl']), int(d_['ku']); bd._dt = np.dtype(str(d_['dt'])); from scipy.linalg import lapack as _lp
                bd._trs = _lp.cgbtrs if bd._dt == np.complex64 else _lp.zgbtrs; bd.gb = 0.0
                l2 = _BorderBandLU.__new__(_BorderBandLU); l2.band = bd; l2.S, l2.P = d_['S'], d_['P']; l2.Aps = d_['Aps']
                l2.Asp = sp.load_npz(os.path.join(ld, 'k%02d_Asp.npz' % k)); l2.nS = len(l2.S); l2.sc = (d_['sclu'], d_['scpiv']) if l2.nS else None
                l2.kl, l2.ku, l2.gb = bd.kl, bd.ku, 0.0
                if os.environ.get('RED_PRE_Z') == '1' and l2.nS:          # 862: Z = App^{-1} Aps once, then one band solve per apply
                    l2.Z = np.column_stack([bd.solve(l2.Aps[:, i]) for i in range(l2.nS)])
                self.split.append((lu1, l2, sp.load_npz(os.path.join(ld, 'k%02d_A21.npz' % k)), sp.load_npz(os.path.join(ld, 'k%02d_A12.npz' % k)), bool(d_['schur'])))
                self.lu.append(None); self.log(f"[galred] PC k={k}: loaded from {ld}, RSS {self._rss():.1f} GB"); continue
            if KSET is not None and k not in KSET and k != 0:
                self.split.append(None); self.lu.append(None); continue
            bmk = int(os.environ.get('RED_BM', '1')) if k <= int(os.environ.get('RED_BM1_KMAX', '999')) else 0   # v120: m-bandwidth knob (test)
            self.log(f"[galred] PC k={k}: start, RSS {self._rss():.1f} GB")
            cdir = os.environ.get('PC_CACHE_DIR'); cf = None; hit = False      # v112: per-k split blocks saved to disk
            if cdir and os.environ.get('RED_PC_SPLIT', '1') == '1':
                os.makedirs(cdir, exist_ok=True); tag = f"{self.S}|N{self.N}|bm{bmk}"
                cf = os.path.join(cdir, f'k{k:02d}.npz'); hit = use_cache and _pc_cache_ok(cf, tag)
            if hit: B = None; self.log(f"[galred] PC k={k}: loading cached blocks {cf}")
            elif Cz is not None and os.environ.get('RED_COMPACT', '1') == '1':   # v101: per-m active blocks, never dense (nm,n,n)
                Bc = J.block(Cz, c, Om, k, k, bmk, compact=True); Az = J._act_idx(Cz); rr, cc, vv = [], [], []
                for (m, dm), Bb in Bc.items():
                    if Bb.size == 0: continue
                    I_, J_ = np.nonzero(Bb); ra, ca = Az[m + M], Az[m + dm + M]
                    rr.append((m + M)*n + ra[I_]); cc.append((m + dm + M)*n + ca[J_]); vv.append(Bb[I_, J_])
                self.log(f"[galred] PC k={k}: compact blocks done ({len(Bc)} blocks), RSS {self._rss():.1f} GB"); del Bc
                B = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(nm*n, nm*n)); del rr, cc, vv
                self.log(f"[galred] PC k={k}: B nnz {B.nnz} ({B.nnz/(nm*n):.0f}/row), RSS {self._rss():.1f} GB")
            else:
                B = J.block(C, c, Om, k, k, bmk).tocsr()
            if C.use_bc_rows and not hit:
                kept, band = _kept_band(C, Om, k, bmk); ti = np.asarray(C.basis.trace_idx); r_, c_, v_ = [], [], []
                for key in set(kept) | set(band):
                    D = kept.get(key, 0) - band.get(key, 0)
                    if np.any(D):
                        tt, jj = np.nonzero(D); r_.append(key[0]*n + ti[tt]); c_.append(key[1]*n + jj); v_.append(D[tt, jj])
                if r_: B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))), shape=B.shape)
            import scipy.sparse.linalg as spla, scipy.linalg as sla
            import time as _t; t1 = _t.time()
            if os.environ.get('RED_PC_SPLIT', '1') == '1':      # v101: inner (Fourier band) sparse LU + outer (Hermite) dense LU, block Gauss-Seidel
                if k == 0:
                    ci = np.concatenate([np.full(Wj.shape[1], bool(b_)) for Wj, b_ in zip(self.W, self.isband)])
                    self.ii, self.oo = np.nonzero(ci)[0], np.nonzero(~ci)[0]
                    Wi = Wm[:, self.ii].tocsc(); self.ri = np.asarray(abs(Wi).argmax(0)).ravel()   # selection: column -> full row
                    self.Wo = Wm[:, self.oo].tocsc(); self.split = []
                ri, Wo = self.ri, self.Wo
                if os.environ.get('RED_B_F32') == '1': B = B.astype(np.complex64).astype(complex)   # test: f32-rounded Jacobian blocks
                if hit: A11, A21, A22, A12 = _pc_cache_load(cf)
                else:
                    B = B.tocsr(); Br = B[ri]                           # v115: no full B@Wo product (it peaked at ~75 GB and OOM'd at k=15)
                    A11 = Br[:, ri].tocsc(); A12 = (Br @ Wo).tocsr(); del Br
                    A21 = (Wo.conj().T @ B.tocsc()[:, ri]).tocsr(); WoH = Wo.conj().T.tocsr(); parts = []
                    cs = int(os.environ.get('RED_PROJ_CHUNK', '2000'))
                    for j0 in range(0, Wo.shape[1], cs):                  # A22 = Wo^H B Wo, column chunks -> bounded transient
                        parts.append((WoH @ (B @ Wo[:, j0:j0 + cs])).tocsc())
                    A22 = sp.hstack(parts).tocsc(); del parts, WoH, B
                    pdir = os.environ.get('RED_PROBE_DIR')          # 858: exact-mean outer blocks from coloured probing of J0
                    if pdir:
                        A22 = sp.load_npz(os.path.join(pdir, 'A22_%02d.npz' % k)).tocsc(); A12 = sp.load_npz(os.path.join(pdir, 'A12_%02d.npz' % k)).tocsr()
                        self.log(f"[galred] PC k={k}: A22/A12 replaced by probed exact-mean blocks")
                        f21 = os.path.join(pdir, 'A21_%02d.npz' % min(k, 2))
                        if os.path.exists(f21):                    # 859: exact-mean interface columns of A21 (affine in k)
                            P1 = sp.load_npz(os.path.join(pdir, 'A21_01.npz')); P2 = sp.load_npz(os.path.join(pdir, 'A21_02.npz'))
                            Pk = sp.load_npz(f21) if k <= 2 else (P1 + (k - 1)*(P2 - P1))
                            pc_ = np.unique(Pk.tocsc().nonzero()[1]); keep = np.ones(A21.shape[1]); keep[pc_] = 0
                            A21 = (A21.tocsc() @ sp.diags(keep) + Pk.tocsc()).tocsr()
                            self.log(f"[galred] PC k={k}: A21 interface columns ({len(pc_)}) replaced by probed blocks")
                    adir = os.environ.get('RED_A11_DIR')            # 875/878: exact-mean A11 / full A21 probed at k=1 (and 2): affine in k
                    KEX = int(os.environ.get('RED_KEX', '1'))
                    if adir and 0 <= k <= KEX and (KSET is None or k in KSET) and os.path.exists(os.path.join(adir, 'A11_01.npz')) and (k > 0 or os.path.exists(os.path.join(adir, 'A11_00.npz'))):
                        L_ = lambda nm_: sp.load_npz(os.path.join(adir, nm_))
                        if k <= 1 or os.path.exists(os.path.join(adir, 'A11_%02d.npz' % k)) or not os.path.exists(os.path.join(adir, 'A11_02.npz')):
                            A11 = L_('A11_%02d.npz' % k).tocsc(); A21 = L_('A21f_%02d.npz' % k).tocsr()
                        else:
                            a1, a2 = L_('A11_01.npz'), L_('A11_02.npz'); A11 = (a1 + (k - 1)*(a2 - a1)).tocsc(); del a1, a2
                            b1, b2 = L_('A21f_01.npz'), L_('A21f_02.npz'); A21 = (b1 + (k - 1)*(b2 - b1)).tocsr(); del b1, b2
                        self.log(f"[galred] PC k={k}: A11/A21 replaced by probed exact-mean blocks")
                    prw = os.environ.get('RED_PROWS')               # 877: exact pressure-harmonic rows (k=1) from real adjoints
                    if prw and 0 <= k <= KEX and (KSET is None or k in KSET):
                        import pickle, glob as _gl
                        A11 = A11.tolil(); A12 = A12.tolil(); A21 = A21.tolil(); A22 = A22.tolil(); nr = 0
                        for f_ in sorted(_gl.glob(prw % k if '%d' in prw else prw)):
                            res = pickle.load(open(f_, 'rb'))
                            tr_ = lambda a: np.where(np.abs(a) > 1e-12*np.abs(a).max(), a, 0)
                            if getattr(self, '_Psym_k', None) != k:
                                self._Psym_k = k             # per-dof symmetric projector in W coordinates (harmonic 1)
                                import gal_fourier as _gf; par = self.C.zone.parity if self.C.zone is not None else -1; nm_ = 2*self.M + 1
                                PS = []
                                def _T(Wj):
                                    Z_ = np.zeros((2*self.K + 1, nm_, Wj.shape[1]), complex); Z_[self.K + k] = Wj
                                    if k > 0: Z_[self.K - k] = np.conj(Wj[::-1])
                                    return _gf.P_S(_gf.make_real(Z_), par)[self.K + k]
                                for j_, Wj in enumerate(self.W):
                                    Z_ = _T(Wj) if k > 0 else (_T(Wj) - 1j*_T(1j*Wj))     # k=0: 2x complex-linear part of P_S o make_real = parity projector
                                    PS.append(np.linalg.lstsq(Wj, Z_, rcond=None)[0])
                                self._Psym = sp.block_diag(PS).tocsr()   # k=0: complex-linear row is fixed by its values on the real subspace
                                ci_ = np.concatenate([np.full(Wj.shape[1], bool(b_)) for Wj, b_ in zip(self.W, self.isband)])
                                self._ii_, self._oo_ = np.nonzero(ci_)[0], np.nonzero(~ci_)[0]
                            def fixrow(new_i, new_o, old_i, old_o):    # keep the old row's antisymmetric part: new + old - old o P_sym
                                full = np.zeros(self._Psym.shape[0], complex); full[self._ii_] = old_i; full[self._oo_] = old_o
                                fp = self._Psym.T @ full
                                return new_i + old_i - fp[self._ii_], new_o + old_o - fp[self._oo_]
                            if res['i'] and isinstance(next(iter(res['i'].values())), dict):     # 878: per-k rows; exact k if stored, else affine from k=1,2
                                d0_ = next(iter(res['i'].values()))
                                if k not in d0_ and not (1 in d0_ and 2 in d0_ and k >= 1): continue
                                def pick(d):                                  # 885: exact if stored, else linear in k within the parity class
                                    if k in d: return d[k]
                                    ks_ = sorted(j for j in d if j > 0 and j % 2 == k % 2)
                                    if len(ks_) >= 2:
                                        a_, b_ = ks_[-2], ks_[-1]; f_ = (k - b_)/(b_ - a_)
                                        return (d[b_][0] + f_*(d[b_][0] - d[a_][0]), d[b_][1] + f_*(d[b_][1] - d[a_][1]))
                                    return (d[1][0] + (k - 1)*(d[2][0] - d[1][0]), d[1][1] + (k - 1)*(d[2][1] - d[1][1]))
                                res = {'i': {t: pick(d) for t, d in res['i'].items()}, 'o': {t: pick(d) for t, d in res['o'].items()}}
                            for t, (ra, rb) in res['i'].items():
                                ra, rb = fixrow(ra, rb, A11[t, :].toarray().ravel(), A12[t, :].toarray().ravel()); A11[t, :] = tr_(ra)[None, :]; A12[t, :] = tr_(rb)[None, :]; nr += 1
                            for t, (ra, rb) in res['o'].items():
                                ra, rb = fixrow(ra, rb, A21[t, :].toarray().ravel(), A22[t, :].toarray().ravel()); A21[t, :] = tr_(ra)[None, :]; A22[t, :] = tr_(rb)[None, :]; nr += 1
                        A11 = A11.tocsc(); A12 = A12.tocsr(); A21 = A21.tocsr(); A22 = A22.tocsc()
                        self.log(f"[galred] PC k={k}: {nr} pressure-harmonic rows replaced by exact adjoint rows")
                    if cf: self.log(f"[galred] PC k={k}: " + (f"blocks saved to {cf}" if _pc_cache_save(cf, tag, A11, A21, A22, A12) else "disk low, blocks NOT cached"))
                nz_ = float(os.environ.get('RED_NOISE', '0'))           # 876: rounding-sensitivity test
                if nz_ > 0:
                    rg_ = np.random.default_rng(int(os.environ.get('RED_NOISE_SEED', '0')) + k)
                    for M_ in (A11, A12, A21, A22): M_.data = M_.data*(1 + nz_*(rg_.standard_normal(M_.data.shape) + 1j*rg_.standard_normal(M_.data.shape)))
                    self.log(f"[galred] PC k={k}: multiplicative noise {nz_:g} on all blocks")
                pdt = np.complex64 if os.environ.get('RED_PC_F32', '0') == '1' else np.complex128     # v101: PC in single precision
                self.log(f"[galred] PC k={k}: split dims inner {A11.shape[0]} (nnz {A11.nnz/A11.shape[0]:.0f}/row), outer {A22.shape[0]}, RSS {self._rss():.1f} GB")
                self.log(f"[galred] PC k={k}: outer block nnz {A22.nnz/A22.shape[0]:.0f}/row (sparse LU)")
                if os.environ.get('RED_KEEPBLK'): self.__dict__.setdefault('_blk', {})[k] = (A11.tocsr(), A12.tocsr(), A21.tocsr(), A22.tocsr())   # 878 diagnostics
                if os.environ.get('RED_BLKONLY'): self.split.append(None); self.lu.append(None); continue   # blocks only, no factorisation
                if os.environ.get('RED_A11_DENSE'):                 # 878: probed exact A11 is ~10% dense -> dense LU (0.7 GB c64) beats splu fill
                    import scipy.linalg as _sl
                    class _DLU:                                         # c64 dense LU + iterative refinement against the exact c128 sparse A11
                        def __init__(s_, As):
                            from types import SimpleNamespace as _NS
                            s_.A = As
                            s_.f = _sl.lu_factor(As.astype(np.complex64).toarray(), overwrite_a=True, check_finite=False)
                            md_ = os.environ.get('RED_DLU_MMAP')          # park the dense factor on disk (page cache is reclaimable)
                            if md_:
                                fn_ = os.path.join(md_, 'dlu_k%02d_%d.npy' % (k, os.getpid())); np.save(fn_, s_.f[0])
                                s_.f = (np.load(fn_, mmap_mode='r'), s_.f[1])
                            s_.L = s_.U = _NS(dtype=np.dtype(complex), nnz=As.shape[0]**2//4)
                        def solve(s_, r, trans='N'):
                            t_ = {'N': 0, 'T': 1, 'H': 2}[trans]; M_ = (lambda q: s_.A @ q) if t_ == 0 else ((lambda q: (s_.A.T @ q.conj()).conj()) if t_ == 2 else (lambda q: s_.A.T @ q))
                            g = lambda q: _sl.lu_solve(s_.f, q.astype(np.complex64), trans=t_, check_finite=False).astype(complex)
                            r = np.asarray(r, complex); x = g(r)
                            for _ in range(int(os.environ.get('RED_A11_REFINE', '2'))): x = x + g(r - M_(x))
                            return x
                    lu1 = _DLU(A11)
                else:
                    lu1 = spla.splu(A11.astype(pdt), permc_spec='COLAMD')
                if k == 0: self.odof = np.concatenate([np.full(Wj.shape[1], j) for j, (Wj, b_) in enumerate(zip(self.W, self.isband)) if not b_])
                schur = os.environ.get('RED_SCHUR') == '1'       # 859: exact interface Schur complement instead of SGS
                if schur:
                    A12c = A12.tocsc(); cols = np.unique(A12c.nonzero()[1])
                    parts_ = []
                    CH_ = int(os.environ.get("RED_SCHUR_CHUNK", "64"))
                    for c0_ in range(0, len(cols), CH_):          # chunked: bounded transient
                        cc_ = cols[c0_:c0_ + CH_]; Zc = lu1.solve(A12c[:, cc_].toarray().astype(lu1.L.dtype))
                        Cc = sp.coo_matrix(A21 @ Zc); parts_.append((Cc.row, cc_[Cc.col], Cc.data)); del Zc, Cc
                    corr = sp.csr_matrix((np.concatenate([p_[2] for p_ in parts_]), (np.concatenate([p_[0] for p_ in parts_]), np.concatenate([p_[1] for p_ in parts_]))), shape=A22.shape)
                    A22 = (A22 - corr).tocsc(); del corr, A12c, parts_; import gc as _gc; _gc.collect()
                lu2 = _BorderBandLU(A22, self.odof, self.dofcen); del A22   # v101: banded + bordered boundary (trace) rows
                self.log(f"[galred] PC k={k}: outer banded LU kl {lu2.kl} ku {lu2.ku}, border {lu2.nS}, {lu2.gb:.2f} GB")
                if os.environ.get('RED_PC_F32') == '1' or os.environ.get('RED_C64_COUPLING') == '1': A21 = A21.astype(np.complex64); A12 = A12.astype(np.complex64)   # 858/859
                self.log(f"[galred] PC k={k}: A21 nnz {A21.nnz} A12 nnz {A12.nnz} border {lu2.nS}")
                self.split.append((lu1, lu2, A21, A12, schur)); self.lu.append(None)
                sd = os.environ.get('RED_SAVE_DIR')                   # 859: build-and-dump (worker), load later (main)
                if sd:
                    bd = lu2.band; fnb = getattr(bd.lu, 'filename', None)
                    np.savez(os.path.join(sd, 'k%02d.npz' % k), bandfile=str(fnb), p=bd.p, piv=bd.piv, kl=bd.kl, ku=bd.ku, dt=str(bd._dt),
                             S=lu2.S, P=lu2.P, Aps=lu2.Aps, sclu=(lu2.sc[0] if lu2.nS else np.zeros(0)), scpiv=(lu2.sc[1] if lu2.nS else np.zeros(0)), schur=schur)
                    sp.save_npz(os.path.join(sd, 'k%02d_A11.npz' % k), A11.tocsc()); sp.save_npz(os.path.join(sd, 'k%02d_A21.npz' % k), A21.tocsr())
                    sp.save_npz(os.path.join(sd, 'k%02d_A12.npz' % k), A12.tocsr()); sp.save_npz(os.path.join(sd, 'k%02d_Asp.npz' % k), sp.csr_matrix(lu2.Asp))
                    self.split[-1] = None
                    self.log(f"[galred] PC k={k}: dumped to {sd}")
                bpe = 8 if pdt == np.complex64 else 16
                gb = ((lu1.L.nnz + lu1.U.nnz)*bpe + (A21.nnz + A12.nnz)*16)/2**30 + lu2.gb
                dimA = A11.shape[0] + len(self.oo); per = (lu1.L.nnz + lu1.U.nnz)/A11.shape[0]
            else:
                Ar = (Wm.conj().T @ (B @ Wm)).tocsc(); del B
                self.log(f"[galred] PC k={k}: Ar dim {Ar.shape[0]} nnz {Ar.nnz} ({Ar.nnz/Ar.shape[0]:.0f}/row), RSS {self._rss():.1f} GB")
                self.lu.append(spla.splu(Ar, permc_spec='COLAMD'))
                gb = (self.lu[-1].L.nnz + self.lu[-1].U.nnz)*16/2**30; dimA = Ar.shape[0]; per = (self.lu[-1].L.nnz + self.lu[-1].U.nnz)/dimA
            self.pc_gb = getattr(self, 'pc_gb', 0)*(k > 0) + gb
            proj = self.pc_gb + gb*(K - k)                       # v101: memory guard (fail cleanly, never OOM)
            self.log(f"[galred] PC k={k}: dim {dimA}, LU {gb:.2f} GB ({per:.0f}/row), total {self.pc_gb:.1f} GB, projected {proj:.0f} GB, "
                     f"RSS {self._rss():.1f} GB ({_t.time()-t1:.0f}s)")
            if os.environ.get('RED_SAVE_DIR') and self.lu[k] is None:
                lu1 = lu2 = A21 = A12 = None; import gc as _gc; _gc.collect()
            _trim_heap(); self.log(f"[galred] PC k={k}: RSS after heap trim {self._rss():.1f} GB")   # v114: return freed block memory to the OS
            if proj > float(os.environ.get('PC_MEM_GB', '200')):
                raise SystemExit(f"ABORT (PC memory): projected {proj:.0f} GB > PC_MEM_GB; set RED_BM1_KMAX lower")
    def pc_apply(self, v):
        import scipy.linalg as sl
        K, M, n = self.K, self.M, self.n; nm = 2*M + 1
        c, w = gc.unpack_x(self.full(v), self.S)
        out = np.zeros_like(c)
        def one(k):                                                  # v116: harmonics are independent -> threads
            z = self.Wm.conj().T @ c[K + k].reshape(nm*n)
            if self.lu[k] is None and self.split[k] is None: return
            if np.abs(c[K + k]).max() <= float(os.environ.get('RED_SKIP_TOL', '-1'))*np.abs(c).max(): return   # 861: diagnostics only (reduced space leaks ~1e-6 across k)
            if self.lu[k] is None:                                   # split PC: block lower Gauss-Seidel
                lu1, lu2, A21, A12, schur = self.split[k]            # symmetric block Gauss-Seidel / exact Schur (859)
                b1, b2 = z[self.ii], z[self.oo]
                f1 = lambda r: lu1.solve(r.astype(lu1.L.dtype)).astype(complex); f2 = lambda r: lu2.solve(r)
                x1 = f1(b1); x2 = f2(b2 - A21 @ x1)
                if schur or os.environ.get('RED_SGS', '1') == '1': x1 = f1(b1 - A12 @ x2)
                xs = np.empty_like(z); xs[self.ii] = x1; xs[self.oo] = x2
                u = self.Wm @ xs
            else:
                u = self.Wm @ self.lu[k].solve(z)
            out[K + k] = u.reshape(nm, n)
            if k > 0: out[K - k] = np.conj(u.reshape(nm, n))[::-1]
        nt = int(os.environ.get('RED_PC_THREADS', '1'))
        if nt > 1:
            from concurrent.futures import ThreadPoolExecutor
            if getattr(self, '_pool', None) is None: self._pool = ThreadPoolExecutor(nt)
            list(self._pool.map(one, range(K + 1)))
        else:
            for k in range(K + 1): one(k)
        out = gf.P_S(gf.make_real(out), -1)
        X = gf.pack(out, -1)
        return self._proj(X, w)
