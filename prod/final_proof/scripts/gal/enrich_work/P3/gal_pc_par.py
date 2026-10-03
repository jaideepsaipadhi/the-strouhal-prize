"""gal_pc_par.py -- v61 speed-ups for gal_pc.OseenPC (mode 'oseen').  Everything here is OFF by default and
reached only through env flags read in gal_pc.OseenPC.refresh:

  GAL_PC_PROCS=N   N > 1: the K+1 per-harmonic factorisations are built by N forked worker processes, and each
                   worker KEEPS its SuperLU objects (they do not pickle) and serves the block solves of every
                   later P.apply (a persistent pool; the parent only scatters R_k / gathers y_k).  Same code
                   (OseenPC._build_k / _solve_k) in the same process-local order => bitwise the same factors
                   and the same PC action as the sequential path.  N is lowered (announced, never silently) by a
                   memory guard: see proc_guard.
  GAL_PC_CACHE=dir cache every harmonic on disk under dir/<size>_<key>/k###.<mode>.npz, key = cache_key(...)
                   (size, Re, GAL_R, lift, Omega and DtN anchor, sha256 of the state x, bm/dtype/order, physics
                   GAL_* env, sha256 of the gal_* sources, scipy/numpy versions).
  GAL_PC_CACHE_MODE=matrix (default): store the assembled, equilibrated block B_k + dr, dc + Woodbury (Z, Vc, cf);
                   a hit skips assembly/closure/SVD/Woodbury and re-runs only splu(B_k) -> BITWISE the fresh PC.
                   =factors: store L, U, perm_r, perm_c instead; a hit re-'factors' the triangles (~O(nnz),
                   _TriLU) -> no gstrf at all, but the PC action differs from a fresh build by rounding
                   (measured 2.6e-14 rel at 8,8,24,3 but 1.6e-12 at 19,14,48,1 -- above a 1e-12 tolerance).
  GAL_PC_PROCS_THREADS  BLAS threads per worker (default 0 = inherit the parent's).  Inherit => the pooled PC is
                   BITWISE the sequential one; any other count changes dense-BLAS rounding in the SVD/Woodbury
                   (measured 1.7e-12 rel at 8,8,24,3 for 1 vs 2 threads -- the same effect as changing GAL_THREADS).
  GAL_PC_CACHE_KEEP     entries (states) kept per size, newest by mtime (default 3; ~5.7 GB each at 19,14,48,16)
  GAL_PC_PROCS_OVH_GB   per-worker private-memory allowance used by the guard (default 1.0)
  GAL_PC_PROCS_MEMCAP_GB  memory budget for the guard (default: cgroup memory.max, else MemTotal)

Both flags compose: with PROCS and CACHE, each worker loads (hit) or builds+saves (miss) its own harmonics.
"""
import os
import sys
import time
import json
import hashlib
import traceback
import numpy as np
import scipy
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = ("gal_jac.py", "gal_core.py", "gal_bc.py", "gal_basis.py", "gal_fourier.py", "gal_pc.py",
        "gal_bc_k1patch.py", "gal_dtn_k1.py", "gal_jac_standin.py")
# GAL_* variables that do NOT change the PC matrices (run control, paths, threads); every other GAL_* is keyed.
_ENV_IGNORE = {"GAL_PC_PROCS", "GAL_PC_CACHE", "GAL_PC_PROCS_OVH_GB", "GAL_PC_PROCS_MEMCAP_GB", "GAL_PC_MEMCAP_GB",
               "GAL_PC_CAP_GB", "GAL_THREADS", "GAL_SMOKE", "GAL_CHECKS", "GAL_DEFL_LOAD", "GAL_DEFL_SAVE",
               "GAL_DEFL_STALE_Y", "GAL_DNS_CMD_TIMEOUT", "GAL_DNS_MEMDEBUG", "GAL_DNS_BARRIER_TIMEOUT",
               "GAL_DD_CACHE", "GAL_HOPF_CACHE", "GAL_DTN_CACHE", "GAL_FAST_EVAL", "GAL_FAST_EVAL_GB", "GAL_PC",
               "GAL_PC_CACHE_MODE", "GAL_PC_CACHE_KEEP", "GAL_PC_PROCS_THREADS", "GAL_PC_THREADS",
               "GAL_PC_CORES", "GAL_PC_THR_GB"}


def _log(msg):
    print(f"[gal_pc_par] {msg}", flush=True)


# ============================================================================ cache
def cache_key(pc, C, x, Om):
    """sha256 over everything the per-k matrices depend on.  See 280_SPEEDUP_PC.md 'what invalidates'."""
    import gal_core as gc
    h = hashlib.sha256()
    try:
        import gal_bc as bc
        anc = bc.get_dtn_anchor()
        grid = bc.dtn_anchor(Om)
    except Exception:                                   # noqa: BLE001 (stand-in / no gal_bc)
        anc = grid = None
    omc = getattr(C, "Omega_current", None)
    r12 = lambda v: None if v is None else "%.12g" % float(v)  # noqa: E731
    meta = dict(size=pc.size, Re=getattr(gc, "RE", None), R=getattr(gc, "RDOM", None),
                lift=(gc._env_lift() if hasattr(gc, "_env_lift") else None),
                K=C.K, M=C.M, n=C.n, bm=pc.bm, dtype=pc.dtype, order=pc.order,
                Omega=r12(Om), Omega_current=r12(omc), dtn_anchor_frozen=r12(anc), dtn_anchor_grid=r12(grid),
                use_bc_rows=bool(getattr(C, "use_bc_rows", False)),
                env={k: v for k, v in sorted(os.environ.items()) if k.startswith("GAL_") and k not in _ENV_IGNORE},
                scipy=scipy.__version__, numpy=np.__version__)
    try:
        etok = getattr(C, "enrich_tok", None) or gc.parse_size(pc.size).get("enrich")
    except Exception:                                   # noqa: BLE001 (stand-in sizes)
        etok = None
    if etok:                                            # ENRICH_SPEC P3: key changes iff enrichment on
        meta["enrich"] = etok
    h.update(json.dumps(meta, sort_keys=True, default=str).encode())
    h.update(np.ascontiguousarray(np.asarray(x, float)).tobytes())
    for f in _SRC:
        p = os.path.join(HERE, f)
        if os.path.exists(p):
            with open(p, "rb") as fh:
                h.update(f.encode() + fh.read())
    return h.hexdigest()[:24], meta


class _TriLU:
    """Solve with cached factors:  Pr A Pc = L U  (scipy convention), A^-1 b = Pc U^-1 L^-1 Pr b.
    L and U are re-'factored' by SuperLU in NATURAL order without pivoting (diag_pivot_thresh=0): a
    triangular matrix is its own factor, so this is ~O(nnz) and reproduces L, U exactly (checked on load)."""

    class _Stub:
        def __init__(self, dtype, nnz):
            self.dtype, self.nnz = dtype, nnz

    def __init__(self, L, U, perm_r, perm_c):
        o = dict(SymmetricMode=False, Equil=False)
        self.n = L.shape[0]
        self.lL = spla.splu(L, permc_spec="NATURAL", diag_pivot_thresh=0.0, options=o)
        self.lU = spla.splu(U, permc_spec="NATURAL", diag_pivot_thresh=0.0, options=o)
        ident = np.arange(self.n)
        if not (np.array_equal(self.lL.perm_r, ident) and np.array_equal(self.lU.perm_r, ident)
                and self.lL.L.nnz == L.nnz and self.lU.U.nnz == U.nnz):
            raise RuntimeError("gal_pc_par: triangular re-factorisation of cached L/U pivoted or filled")
        self.perm_r, self.perm_c = np.asarray(perm_r), np.asarray(perm_c)
        self.pc_ident = bool(np.array_equal(self.perm_c, ident))
        self.L = self._Stub(L.dtype, L.nnz)
        self.U = self._Stub(U.dtype, U.nnz)

    def solve(self, b):
        y = np.empty_like(b)
        y[self.perm_r] = b
        z = self.lU.solve(self.lL.solve(y))
        return z if self.pc_ident else z[self.perm_c]


def _mode():
    m = os.environ.get("GAL_PC_CACHE_MODE", "matrix")
    if m not in ("matrix", "factors"):
        raise ValueError(f"GAL_PC_CACHE_MODE={m!r}: 'matrix' | 'factors'")
    return m


def _save_k(path, f, nnz_k, rk, mode):
    d = dict(nnz=nnz_k, rk=-1 if rk is None else rk, dr=f["dr"], dc=f["dc"], mode=mode)
    if mode == "matrix":                         # the equilibrated block itself: refactored bitwise on a hit
        B = f["B"]
        d.update(n=B.shape[0], B_data=B.data, B_ind=B.indices, B_ptr=B.indptr)
    else:
        lu = f["lu"]
        L, U = lu.L.tocsc(), lu.U.tocsc()
        d.update(n=L.shape[0], L_data=L.data, L_ind=L.indices, L_ptr=L.indptr, U_data=U.data, U_ind=U.indices,
                 U_ptr=U.indptr, perm_r=lu.perm_r, perm_c=lu.perm_c)
    if f["wood"] is not None:
        Z, Vc, (lf, piv) = f["wood"]
        d.update(Z=Z, V_data=Vc.data, V_ind=Vc.indices, V_ptr=Vc.indptr, V_shape=np.array(Vc.shape), cf_lu=lf, cf_piv=piv)
    tmp = path + f".tmp{os.getpid()}.npz"
    np.savez(tmp, **d)
    os.replace(tmp, path)


def _load_k(path, pc):
    with np.load(path, allow_pickle=False) as z:
        n = int(z["n"])
        if "B_data" in z.files:
            B = sp.csc_matrix((z["B_data"], z["B_ind"], z["B_ptr"]), shape=(n, n))
            lu = pc._factor(B)
            del B
        else:
            L = sp.csc_matrix((z["L_data"], z["L_ind"], z["L_ptr"]), shape=(n, n))
            U = sp.csc_matrix((z["U_data"], z["U_ind"], z["U_ptr"]), shape=(n, n))
            lu = _TriLU(L, U, z["perm_r"], z["perm_c"])
            del L, U
        f = dict(lu=lu, dr=z["dr"], dc=z["dc"], wood=None)
        if "Z" in z.files:
            Vc = sp.csr_matrix((z["V_data"], z["V_ind"], z["V_ptr"]), shape=tuple(z["V_shape"]))
            f["wood"] = (z["Z"], Vc, (z["cf_lu"], z["cf_piv"]))
        rk = int(z["rk"])
        return f, int(z["nnz"]), (None if rk < 0 else rk)


def _get_k(pc, C, c, Om, k, cdt, cdir):
    """(f, nnz_k, rk, how): cache hit -> load, else build (and save if caching)."""
    if cdir:
        mode = _mode()
        p = os.path.join(cdir, f"k{k:03d}.{mode}.npz")
        if os.path.exists(p):
            try:
                return _load_k(p, pc) + ("hit",)
            except Exception as e:                   # noqa: BLE001 -- corrupt entry: rebuild, announced
                _log(f"cache entry {p} unusable ({e!r}); rebuilding k={k}")
        f, nk, rk = pc._build_k(C, c, Om, k, cdt, want_B=(mode == "matrix"))
        _save_k(p, f, nk, rk, mode)
        f.pop("B", None)
        return f, nk, rk, "built+saved"
    f, nk, rk = pc._build_k(C, c, Om, k, cdt)
    return f, nk, rk, "built"


def _evict(cache, prefix, keep):
    """keep the newest GAL_PC_CACHE_KEEP (default 3) entries of this size (by mtime); delete older ones."""
    import shutil
    n = int(os.environ.get("GAL_PC_CACHE_KEEP", "3"))
    try:
        ds = [os.path.join(cache, d) for d in os.listdir(cache) if d.startswith(prefix)]
    except OSError:
        return
    ds = [d for d in ds if os.path.isdir(d) and os.path.exists(os.path.join(d, "meta.json")) and d != keep]
    ds.sort(key=os.path.getmtime, reverse=True)
    for d in ds[max(0, n - 1):]:
        _log(f"cache evict {d}")
        shutil.rmtree(d, ignore_errors=True)


# ============================================================================ memory guard
def _mem_limit_gb():
    v = os.environ.get("GAL_PC_PROCS_MEMCAP_GB")
    if v:
        return float(v)
    for p in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            s = open(p).read().strip()
            if s != "max" and int(s) < 1 << 60:
                return int(s) / 1e9
        except (OSError, ValueError):
            pass
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemTotal"):
                return int(line.split()[1]) * 1024 / 1e9
    return 64.0


def _rss_gb(pid="self"):
    try:
        with open(f"/proc/{pid}/status") as fh:
            for line in fh:
                if line.startswith("VmRSS"):
                    return int(line.split()[1]) * 1024 / 1e9
    except OSError:
        pass
    return 0.0


def _uss_gb():
    """private (unshared) memory of this process: what a forked worker really adds."""
    try:
        tot = 0
        with open("/proc/self/smaps_rollup") as fh:
            for line in fh:
                if line.startswith(("Private_Clean", "Private_Dirty")):
                    tot += int(line.split()[1])
        return tot * 1024 / 1e9
    except OSError:
        return _rss_gb()


def proc_guard(pc, procs, K):
    """Largest P <= procs (and <= K+1) with  parent RSS + lu + woodbury + work + P * (assembly + LU_k
    transient + GAL_PC_PROCS_OVH_GB) <= 0.85 * limit.  Returns (P, table-string).  P only changes speed."""
    import gal_pc
    d = gal_pc.pc_memory_gb(pc.size, pc.bm, dtype=pc.dtype, mode="oseen", detail=True)
    ovh = float(os.environ.get("GAL_PC_PROCS_OVH_GB", "1.0"))
    per = d["assembly"] + d["lu"] / (K + 1) + ovh           # a factorising worker's transient (SuperLU growth ~ 1 LU_k)
    base = _rss_gb() + d["lu"] + d["woodbury"] + d["work"]
    lim = 0.85 * _mem_limit_gb()
    P = min(int(procs), K + 1)
    while P > 1 and base + P * per > lim:
        P -= 1
    txt = (f"guard: parent RSS {_rss_gb():.2f} GB + model lu {d['lu']:.2f} + wood {d['woodbury']:.2f} + "
           f"P x {per:.2f} (asm {d['assembly']:.2f} + LU_k {d['lu'] / (K + 1):.2f} + ovh {ovh:.2f}) "
           f"<= 0.85 x {lim / 0.85:.1f} GB -> P = {P} (requested {procs})")
    return P, txt


# ============================================================================ worker pool
def _worker(conn, pc, C, c, Om, ks, cdt, cdir, nthr):
    try:
        if nthr:                                     # GAL_PC_PROCS_THREADS; default: inherit the parent's BLAS threads
            try:
                import threadpoolctl
                threadpoolctl.threadpool_limits(nthr)
            except Exception:                        # noqa: BLE001
                pass
        fac = {}
        for k in ks:
            t = time.time()
            f, nk, rk, how = _get_k(pc, C, c, Om, k, cdt, cdir)
            fac[k] = f
            conn.send(("built", k, nk, rk, how, time.time() - t, _uss_gb()))
        pc.fac = [None] * (C.K + 1)
        for k in ks:
            pc.fac[k] = fac[k]
        while True:
            msg = conn.recv()
            if msg is None:
                break
            conn.send({k: pc._solve_k(k, b) for k, b in msg})
    except BaseException:                            # noqa: BLE001
        try:
            conn.send(("error", traceback.format_exc()))
        except Exception:                            # noqa: BLE001
            pass
    finally:
        conn.close()
        os._exit(0)


class OseenPool:
    """Persistent fork pool holding the per-k factors (harmonics dealt round-robin, largest-first)."""

    def __init__(self, pc, C, c, Om, procs, cdt, cdir):
        import multiprocessing as mp
        ctx = mp.get_context("fork")
        K = C.K
        order = list(range(K + 1))                   # k = 0 carries the extra drag rank: first
        self.owner = {}
        groups = [[] for _ in range(procs)]
        for i, k in enumerate(order):
            groups[i % procs].append(k)
            self.owner[k] = i % procs
        nthr = int(os.environ.get("GAL_PC_PROCS_THREADS", "0") or 0)   # 0 = inherit (bitwise == sequential path)
        self.conns, self.procs = [], []
        sys.stdout.flush(); sys.stderr.flush()
        for g in groups:
            a, b = ctx.Pipe()
            p = ctx.Process(target=_worker, args=(b, pc, C, c, Om, g, cdt, cdir, nthr), daemon=True)
            p.start()
            b.close()
            self.conns.append(a); self.procs.append(p)
        self.groups = groups

    def gather_build(self, K):
        nnz, rank, info = 0, {}, {}
        left = K + 1
        from multiprocessing.connection import wait
        live = list(self.conns)
        while left:
            for cn in wait(live):
                try:
                    msg = cn.recv()
                except EOFError:
                    self.close()
                    raise RuntimeError("gal_pc_par: a PC worker died during the build (OOM kill?)")
                if msg[0] == "error":
                    self.close()
                    raise RuntimeError("gal_pc_par: worker failed:\n" + msg[1])
                _, k, nk, rk, how, dt, rss = msg
                nnz += nk
                if rk is not None:
                    rank[k] = rk
                info[k] = (how, dt, rss)
                left -= 1
        return nnz, [rank[k] for k in sorted(rank)], info

    def solve(self, bs):
        """bs {k: b_k} -> {k: y_k}; all requests are sent before any reply is read (workers run concurrently)."""
        per = [[] for _ in self.conns]
        for k, b in bs.items():
            per[self.owner[k]].append((k, b))
        for cn, lst in zip(self.conns, per):
            cn.send(lst)
        out = {}
        for cn in self.conns:
            r = cn.recv()
            if isinstance(r, tuple) and r and r[0] == "error":
                raise RuntimeError("gal_pc_par: worker failed:\n" + r[1])
            out.update(r)
        return out

    def close(self):
        for cn in self.conns:
            try:
                cn.send(None)
            except Exception:                        # noqa: BLE001
                pass
        for p in self.procs:
            p.join(timeout=10)
            if p.is_alive():
                p.terminate()
        for cn in self.conns:
            try:
                cn.close()
            except Exception:                        # noqa: BLE001
                pass
        self.conns, self.procs = [], []

    def __del__(self):
        try:
            self.close()
        except Exception:                            # noqa: BLE001
            pass


# ============================================================================ entry point (gal_pc.OseenPC.refresh)
def build_oseen(pc, C, c, Om, x, procs, cache, cdt):
    """Fill pc.fac (in-process) or pc.pool (workers).  Returns (nnz, woodbury ranks) as the sequential path."""
    import gal_pc
    K = C.K
    t0 = time.time()
    cdir = ""
    if cache:
        key, meta = cache_key(pc, C, x, Om)
        cdir = os.path.join(cache, f"{pc.size.replace(',', '_')}_{key}")
        os.makedirs(cdir, exist_ok=True)
        mp_ = os.path.join(cdir, "meta.json")
        if not os.path.exists(mp_):
            with open(mp_ + ".tmp", "w") as fh:
                json.dump(meta, fh, indent=1, default=str)
            os.replace(mp_ + ".tmp", mp_)
        _evict(cache, pc.size.replace(',', '_') + "_", keep=cdir)
        nhit = sum(os.path.exists(os.path.join(cdir, f"k{k:03d}.{_mode()}.npz")) for k in range(K + 1))
        _log(f"cache {cdir}: {nhit}/{K + 1} harmonics present")
    P = 1
    if procs > 1:
        P, txt = proc_guard(pc, procs, K)
        _log(txt)
        if P < procs:
            _log(f"NOTE: GAL_PC_PROCS={procs} lowered to {P} by the memory guard (speed only; PC unchanged)")
    if P > 1:
        # warm gal_jac._probe_R's memo (installed by gal_pc._ProbeMemo) once, in the parent, so the forked
        # workers inherit it instead of each recomputing it
        if getattr(gal_pc.J, "_probe_R", None) is not None:
            gal_pc.J._probe_R(C, Om)
        pool = OseenPool(pc, C, c, Om, P, cdt, cdir)
        try:
            nnz, rank, info = pool.gather_build(K)
        except BaseException:
            pool.close()
            raise
        pc.pool = pc_pool = pool
        pc.fac = None
        hows = {h for h, _, _ in info.values()}
        _log(f"pool P={P}: {K + 1} harmonics ({','.join(sorted(hows))}) in {time.time() - t0:.1f}s; "
             f"per-k max {max(d for _, d, _ in info.values()):.1f}s; worker private mem (USS) max "
             f"{max(r for _, _, r in info.values()):.2f} GB; groups {pc_pool.groups}")
        return nnz, rank
    nnz, rank = 0, []
    hows = []
    for k in range(K + 1):
        f, nk, rk, how = _get_k(pc, C, c, Om, k, cdt, cdir)
        nnz += nk
        pc.fac.append(f)
        hows.append(how)
        if rk is not None:
            rank.append(rk)
    _log(f"in-process: {K + 1} harmonics ({','.join(sorted(set(hows)))}) in {time.time() - t0:.1f}s")
    return nnz, rank


# ============================================================================ GAL_FAST_EVAL (matvec, item 3)
def install_fast_eval():
    """Memoise gal_basis eval(r, d) and Core.test_fields(r) -- pure functions of the quadrature chunk r --
    so jac_action stops re-evaluating the radial basis (polyval/polyder) and the test fields every call.
    Keyed on (id(owner), d, r.tobytes()) with a bounded dict.  Returns True if installed."""
    import gal_core as gc
    Core = gc.Core
    if getattr(Core, "_fast_eval", False):
        return True
    orig_tf = Core.test_fields
    memo_tf = {}
    cap = float(os.environ.get("GAL_FAST_EVAL_GB", "2.0")) * 1e9      # memo byte cap (cleared when exceeded)
    used = [0]

    def test_fields(self, r):
        key = (id(self), r.shape, hashlib.sha1(np.ascontiguousarray(r).tobytes()).digest())
        v = memo_tf.get(key)
        if v is None:
            v = orig_tf(self, r)
            nb = sum(a.nbytes for a in v)
            if used[0] + nb > cap:
                memo_tf.clear()
                used[0] = 0
            used[0] += nb
            for a in v:
                a.setflags(write=False)
            memo_tf[key] = v
        return v
    Core.test_fields = test_fields
    try:
        import gal_basis as gb
        cls = gb.RadialBasis
        orig_ev = cls.eval
        memo_ev = {}

        def eval_(self, r, d=0, *a, **kw):
            if a or kw or not isinstance(r, np.ndarray):
                return orig_ev(self, r, d, *a, **kw)
            key = (id(self), int(d), r.shape, hashlib.sha1(np.ascontiguousarray(r).tobytes()).digest())
            v = memo_ev.get(key)
            if v is None:
                if len(memo_ev) > 16384:
                    memo_ev.clear()
                v = orig_ev(self, r, d)
                v.setflags(write=False)
                memo_ev[key] = v
            return v
        cls.eval = eval_
    except Exception as e:                           # noqa: BLE001
        _log(f"fast eval: basis memo not installed ({e!r})")
    Core._fast_eval = True
    return True
