"""gal_newton.py -- robust Newton-Krylov driver (with Re continuation) for the Galerkin periodic-orbit solve.

Unknown x = [packed Galerkin coefficients..., Omega]  (Omega = last entry; St = Omega/pi,
per 00_THEOREM.md "Time and frequency").  See API.md section "gal_newton".

Contract used:
  gal_core.residual(x, size) -> r            gal_jac.jac_action(x, v, size) -> J v
  gal_pc.make_pc(x, size, memcap[_gb]=...) -> P  with P.apply(v) ~ J^{-1} v and P.refresh(x)
  gal_core.diagnostics(r, size) -> dict of named sub-norms (k=.., m=.., el=.., phase, total)
  gal_core.drag(x, size) -> float (optional hook)

Exit codes (CLI): 0 converged | 1 maxit | 2 stall | 3 memory guard | 4 preconditioner unavailable
                  | 5 continuation failed (step below --re-hmin) | 6 bad input / refuse to resume
                  | 7 terminated by signal (checkpoint intact) | 8 wall-time budget exhausted
"""
import os, sys
# ---- thread control: must happen BEFORE numpy/scipy load their BLAS (GAL_THREADS env or --threads N)
def _early_threads():
    n = os.environ.get("GAL_THREADS")
    if __name__ == "__main__" and "--threads" in sys.argv[:-1]:
        n = sys.argv[sys.argv.index("--threads") + 1]
    if n:
        for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                  "VECLIB_MAXIMUM_THREADS"):
            os.environ[v] = str(int(n))
_early_threads()

import argparse, json, signal, time, inspect
import numpy as np
import scipy.sparse.linalg as spla
import scipy.linalg as sla

EXIT = dict(converged=0, maxit=1, stall=2, memory=3, pc=4, continuation=5, input=6, signal=7, walltime=8)

# ----------------------------------------------------------------- memory guard
class MemoryCapExceeded(RuntimeError):
    pass

def _read(p):
    try:
        with open(p) as f:
            return f.read().strip()
    except OSError:
        return None

def cgroup_limit_bytes():
    """cgroup v2 memory.max (or v1 limit_in_bytes); None if unlimited/absent."""
    for p in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        s = _read(p)
        if s and s != "max":
            try:
                v = int(s)
                if v < 2**60:
                    return v
            except ValueError:
                pass
    return None

def phys_mem_bytes():
    """MemTotal from /proc/meminfo (the cap when no cgroup limit is set: a box without a cgroup limit
    must not be guarded by the 71 GB CLI default)."""
    for line in (_read("/proc/meminfo") or "").splitlines():
        if line.startswith("MemTotal:"):
            return int(line.split()[1]) * 1024
    return None

def rss_bytes():
    for line in (_read("/proc/self/status") or "").splitlines():
        if line.startswith("VmRSS:"):
            return int(line.split()[1]) * 1024
    return 0

def mem_current_bytes():
    """Working set of the cgroup (memory.current - inactive_file: reclaimable page cache must not
    trigger the guard), at least own RSS; fallback own RSS."""
    for cur, stat in (("/sys/fs/cgroup/memory.current", "/sys/fs/cgroup/memory.stat"),
                      ("/sys/fs/cgroup/memory/memory.usage_in_bytes", "/sys/fs/cgroup/memory/memory.stat")):
        s = _read(cur)
        if s:
            try:
                u = int(s)
            except ValueError:
                continue
            for line in (_read(stat) or "").splitlines():
                k, _, v = line.partition(" ")
                if k in ("inactive_file", "total_inactive_file"):
                    u -= int(v)
                    break
            return max(u, rss_bytes())
    return rss_bytes()

class MemGuard:
    """Abort cleanly when usage exceeds frac*cap, cap = min(cap_gb, cgroup memory.max).
    `reader` / `limit` are injectable for tests."""
    def __init__(self, cap_gb, frac=0.90, reader=mem_current_bytes, limit=cgroup_limit_bytes):
        caps = [c for c in ((None if cap_gb is None else cap_gb * 2**30), limit() if limit else None,
                            phys_mem_bytes() if limit is cgroup_limit_bytes else None)
                if c is not None]
        self.cap = min(caps) if caps else None
        self.frac, self.reader = frac, reader
    def check(self, where=""):
        u = self.reader()
        if self.cap is not None and u > self.frac * self.cap:
            raise MemoryCapExceeded(f"memory {u/2**30:.2f} GB > {self.frac:.0%} of cap "
                                    f"{self.cap/2**30:.1f} GB at {where}")
        return u
    def headroom(self):
        return None if self.cap is None else self.frac * self.cap - self.reader()

# ----------------------------------------------------------------- sizes / prolongation
def parse_size(spec):
    """Size -> dict via gal_core.parse_size (API.md SIZE SPEC: 'E,p,M,K[,Lx]', 'doc80[_small],M,K[,Lx]', dicts).
    Legacy stand-in sizes 'E,p,M,K,nf' keep nf (5th plain int, default 3) for coef_shape."""
    tok = None if isinstance(spec, dict) else str(spec).replace(" ", "").split(",")
    nf = int(spec.get("nf", 3)) if isinstance(spec, dict) else \
        (int(tok[4]) if len(tok) > 4 and tok[4].lstrip("-").isdigit() else 3)
    try:
        import gal_core as gc
        d = dict(gc.parse_size(spec))
    except ImportError:
        d = dict(spec) if isinstance(spec, dict) else dict(zip(("elems", "p", "M", "K"), map(int, tok[:4])))
    d["nf"] = nf
    return d

def same_size(a, b):
    """Canonical comparison (meta dicts carry extra keys): gal_core.size_str equality."""
    import gal_core as gc
    try:
        return gc.size_str(a) == gc.size_str(b)
    except (KeyError, ValueError, TypeError):
        return False          # unparsable (e.g. foreign / truncated meta) -> treated as a mismatch

def coef_shape(sz):
    # legacy stand-in layout (tests only): (field, element, radial mode 0..p, angular 0..M-1, harmonic -K..K)
    return (sz["nf"], sz["elems"], sz["p"] + 1, sz["M"], 2 * sz["K"] + 1)

def prolong(x, src, dst):
    """Legacy stand-in layout padding (tests only). Omega (last entry) carried."""
    if src["elems"] != dst["elems"] or src["nf"] != dst["nf"]:
        raise ValueError("prolong: elems/nf must match (padding is modal only)")
    c = np.asarray(x[:-1]).reshape(coef_shape(src))
    out = np.zeros(coef_shape(dst), dtype=c.dtype)
    pp, mm, kk = min(src["p"], dst["p"]) + 1, min(src["M"], dst["M"]), min(src["K"], dst["K"])
    out[:, :, :pp, :mm, dst["K"] - kk:dst["K"] + kk + 1] = \
        c[:, :, :pp, :mm, src["K"] - kk:src["K"] + kk + 1]
    return np.concatenate([out.ravel(), np.asarray(x[-1:], dtype=c.dtype)])

def _n_enr(b):
    """v90 (ENRICH_SPEC X token): number of k-dependent enrichment slots (0 for poly / v89 bases)."""
    return int(getattr(b, "n_enr", 0) or 0)

def _n_poly(b):
    return int(getattr(b, "n_poly", b.n)) if _n_enr(b) else b.n

def _poly_keymap(b1, b2):
    """(src, dst) index arrays of polynomial dofs common to b1, b2 (same nodes): vertex (node, q), bubble (e, n)."""
    n1, n2 = _n_poly(b1), _n_poly(b2)
    k1 = {("v",) + k: j for k, j in b1.vertex_idx.items() if j < n1}
    k1.update({("b",) + k: j for k, j in b1.bubble_idx.items() if j < n1})
    k2 = {("v",) + k: j for k, j in b2.vertex_idx.items() if j < n2}
    k2.update({("b",) + k: j for k, j in b2.bubble_idx.items() if j < n2})
    common = [k for k in k1 if k in k2]
    return np.array([k1[k] for k in common], int), np.array([k2[k] for k in common], int)

def _evalk(b, r, d, k):
    return b.eval(r, d, k) if _n_enr(b) else b.eval(r, d)

def radial_transfer(b1, b2, npts=None, k=None):
    """Matrix T (b2.n x b1.n): radial coefficients on basis b1 -> basis b2, for harmonic k (v90 enrichment:
    enriched functions are k-dependent, so T is; k=None/0 -> enrichment columns are zero functions).
    Same nodes (p changes, incl. per-element p, e.g. doc80_small -> doc80): exact hierarchical embedding
    (vertex dofs + Jacobi bubbles matched by key; pad is exact, restrict truncates).  v90: poly -> X-enriched
    on the same nodes/p is the exact embedding with enrichment coefficients 0 (k-independent).
    Otherwise (different partitions, e.g. GAL_GRADE layouts, or any enriched source): weighted least squares on
    b2's Gauss points (weight sqrt(r w)) matching psi, psi', psi'' (C^2/H^2 fit), evaluated with b.eval(., ., k);
    inactive (k=0) enrichment slots of b2 are excluded (their coefficients stay 0)."""
    x1, x2 = _n_enr(b1), _n_enr(b2)
    e1, e2 = getattr(b1, "enrich", None), getattr(b2, "enrich", None)
    if x1 == 0 and x2 == 0:                                                     # pre-v90 path, bit-identical
        keymap_ok = e1 is None or e1 == e2                                    # v89: dst span contains src span
        if keymap_ok and len(b1.nodes) == len(b2.nodes) and np.allclose(b1.nodes, b2.nodes) and \
                (e2 is None or all(b1.p[i] == b2.p[i] for i in range(len(b1.p)))):
            import gal_checks as gk
            s, d = gk.radial_map(b1, np.arange(b1.n), b2, np.arange(b2.n))
            T = np.zeros((b2.n, b1.n)); T[d, s] = 1.0
            return T
        rq, wq = b2.quad(npts or (max(b1.deg, b2.deg) + 4))
        w = np.sqrt(wq * rq)[:, None]
        A = np.vstack([w * b2.eval(rq, d) for d in range(3)])
        B = np.vstack([w * b1.eval(rq, d) for d in range(3)])
        return np.linalg.lstsq(A, B, rcond=None)[0]
    same = len(b1.nodes) == len(b2.nodes) and np.allclose(b1.nodes, b2.nodes)
    if x1 == 0 and same and all(b1.p[i] <= b2.p[i] for i in range(len(b1.p))):  # exact embedding, enr = 0
        s, d = _poly_keymap(b1, b2)
        if len(s) == b1.n:
            T = np.zeros((b2.n, b1.n)); T[d, s] = 1.0
            return T
    kk = 0 if k is None else int(k)
    rq, wq = b2.quad(npts or (max(b1.deg, b2.deg) + 4))
    w = np.sqrt(wq * rq)[:, None]
    A = np.vstack([w * _evalk(b2, rq, d, kk) for d in range(3)])
    B = np.vstack([w * _evalk(b1, rq, d, kk) for d in range(3)])
    act = np.ones(b2.n, bool)
    if x2 and kk == 0:
        act[b2.enr_slice] = False
    T = np.zeros((b2.n, b1.n), complex)
    T[act] = np.linalg.lstsq(A[:, act], B, rcond=None)[0]
    return T

LAST_TRANSFER = {}          # v90: per-k relative H^2(r dr) projection error of the last enriched prolong_gal

def transfer_error(b1, b2, c1, T, k, npts=None):
    """Relative weighted (psi, psi', psi'') LSQ error of the image T c1 vs c1, harmonic k; c1 (..., b1.n)."""
    rq, wq = b2.quad(npts or (max(b1.deg, b2.deg) + 4))
    w = np.sqrt(wq * rq)[:, None]
    c1 = np.asarray(c1).reshape(-1, b1.n).T
    num = den = 0.0
    for d in range(3):
        f1 = w * (_evalk(b1, rq, d, k) @ c1)
        f2 = w * (_evalk(b2, rq, d, k) @ (T @ c1))
        num += np.sum(np.abs(f1 - f2) ** 2); den += np.sum(np.abs(f1) ** 2)
    return float(np.sqrt(num / den)) if den > 0 else 0.0

def prolong_gal(x, src, dst, log=None):
    """Prolongation/restriction on the gal_core layout x = [gf.pack(c,-1).ravel(), Omega]:
    unpack at src -> gf.resize in (K, M) (zero-pad / truncate) -> radial_transfer -> P_S/make_real -> pack
    at dst.  Omega kept.  v90: with enrichment on either side the radial map is per harmonic (T_{-k} =
    conj T_k, so reality is preserved); k=0 enrichment slots are forced to 0; errors in LAST_TRANSFER.
    v93 (ZONE_SPEC sec.6): unpack_x returns the dense c (zeros on inactive entries) for a zone src, so
    zone->single(M_out) is the exact embedding; a zone dst is cut by zone_cut (removed norm in LAST_ZCUT)."""
    import gal_core as gc, gal_fourier as gf
    Cs, Cd = gc._core_for(gc.size_str(src)), gc._core_for(gc.size_str(dst))
    c, Om = gc.unpack_x(np.asarray(x, float), gc.size_str(src))
    c = gf.resize(c, Cd.K, Cd.M)
    b1, b2 = Cs.basis, Cd.basis
    if not (_n_enr(b1) or _n_enr(b2)):
        c = c @ radial_transfer(b1, b2).T
    else:
        K = Cd.K
        out = np.zeros(c.shape[:2] + (b2.n,), complex)
        LAST_TRANSFER.clear()
        for k in range(K + 1):
            T = radial_transfer(b1, b2, k=k)
            out[K + k] = c[K + k] @ T.T
            if k:
                out[K - k] = c[K - k] @ np.conj(T).T
            LAST_TRANSFER[k] = transfer_error(b1, b2, c[K + k], T, k) if np.any(c[K + k]) else 0.0
        c = out
    c = gf.P_S(gf.make_real(c), -1)
    if _n_enr(b2):
        c[Cd.K, :, b2.enr_slice] = 0.0                     # inactive k=0 slots
    zl = getattr(Cd, "zone", None)
    if zl is not None:                                     # ZONE_SPEC sec.6: cut to the active set of dst
        c = zone_cut(c, zl, log=log)
    return gc.pack_x(c, Om, gc.size_str(dst)).real         # v93 integration: zone-packed when dst is zoned

ZONE_GMRES_RESTART, ZONE_DEFL_K = 40, 2    # Fix A (A1; was 60/10) -- == gal_pc ZONE_KRYLOV_RESTART/ZONE_DEFL_K; v93 integration: zone-mode Krylov defaults (memory, see main())
LAST_ZCUT = {}              # ZONE_SPEC sec.6: abs/rel norm removed by the last zone cut

def zone_cut(c, zl, log=None, tol=1e-6):
    """Zero the inactive dofs (M_in<|m|: inner + r_d-node functions) of a dense c (2K+1, 2M_out+1, n).
    Records LAST_ZCUT = {abs, rel}; WARN (via log, default print) if rel > tol.  Independent of where c came
    from, so single->zone, zone->zone (other r_d / M_in, via the dense single(M_out) array) and radial
    changes all reduce to: dense transfer, then this cut."""
    act = np.asarray(zl.act, bool)
    if c.shape[1:] != act.shape:
        raise ValueError("zone_cut: c %s vs act %s" % (c.shape, act.shape))
    c = np.array(c, copy=True)
    tot = float(np.linalg.norm(c))
    cut = float(np.linalg.norm(c[:, ~act]))
    c[:, ~act] = 0.0
    LAST_ZCUT.clear(); LAST_ZCUT.update(abs=cut, rel=cut / tot if tot > 0 else 0.0)
    if LAST_ZCUT["rel"] > tol:
        (log or print)("WARNING: zone cut removed rel %.3e (abs %.3e) > %.0e of the seed (ZONE_SPEC sec.6)"
                       % (LAST_ZCUT["rel"], cut, tol))
    return c

def zone_tok(size):
    """(r_d, M_in) of a size spec / meta dict, or None (absent, 'Z0', None)."""
    import gal_core as gc
    if isinstance(size, dict) and "spec" not in size:   # v93 integration: meta dicts carry 'zone' directly
        z = size.get("zone")                            # (partial/legacy dicts must not be parsed: KeyError)
    else:
        z = gc.parse_size(size).get("zone") if size is not None else None
    if z in (None, "", "Z0", 0) or (isinstance(z, (tuple, list)) and len(z) == 0):
        return None
    if isinstance(z, str):
        return tuple(gc.zone_args(z))
    return (float(z[0]), int(z[1]))

def check_zone_meta(meta, size):
    """Refuse a checkpoint/x whose zone (meta['size']['zone']) differs from size's (ZONE_SPEC sec.6)."""
    ms = meta.get("size") if isinstance(meta, dict) else None
    have = zone_tok(ms) if isinstance(ms, (dict, str)) else None
    want = zone_tok(size)
    if have != want:
        raise ValueError("zone mismatch: x has %r, requested %r" % (have, want))

def check_enrich_meta(meta, size):
    """v90: refuse a packed x whose enrichment token (meta['size']['enrich'] / 'spec') differs from size's.
    Absent / 'X0' / None all mean off.  (Complements gal_core.check_meta, which compares canonical specs.)"""
    import gal_core as gc
    def tok(d):
        t = d.get("enrich") if isinstance(d, dict) else None
        return None if t in (None, "", "X0", "W0") else str(t)
    ms = meta.get("size") if isinstance(meta, dict) else None
    want = tok(gc.parse_size(size))
    have = tok(gc.parse_size(ms)) if isinstance(ms, dict) and ("spec" in ms or "enrich" in ms) else \
        (tok(ms) if isinstance(ms, dict) else None)
    if have != want:
        raise ValueError("enrichment token mismatch: x has %r, requested %r" % (have, want))

# ----------------------------------------------------------------- Reynolds number (continuation)
def set_re(Re):
    """Switch gal_core (and everything that reads core.nu: gal_jac, gal_bc closures, drag) to Re in-process.
    gal_core caches Cores keyed on 'size|Re=..', so a new Core is built on next use; stale Cores are dropped."""
    import gal_core as gc
    Re = float(Re)
    if hasattr(gc, "set_re"):                      # gal_core's own parameter API (preferred)
        gc.set_re(Re)
        return Re
    raise RuntimeError("gal_core.set_re missing: gal_core too old for this gal_newton (API.md SIZE SPEC)")

# ----------------------------------------------------------------- checkpoints
def save_checkpoint(path, x, meta, **arrays):
    tmp = "%s.%d.tmp.npz" % (path, os.getpid())
    np.savez(tmp, x=x, meta=json.dumps(meta, default=float), **arrays)
    with open(tmp, "rb+") as f:
        os.fsync(f.fileno())
    os.replace(tmp, path)          # atomic: never leaves a half-written checkpoint
    try:                           # make the rename durable
        fd = os.open(os.path.dirname(os.path.abspath(path)), os.O_RDONLY)
        try: os.fsync(fd)
        finally: os.close(fd)
    except OSError:
        pass

def load_checkpoint(path, arrays=False):
    with np.load(path, allow_pickle=False) as z:
        x = z["x"].copy()
        meta = json.loads(str(z["meta"])) if "meta" in z.files else {}
        if arrays:
            return x, meta, {k: z[k].copy() for k in z.files if k not in ("x", "meta")}
    return x, meta

def write_status(path, line):
    if path:
        try:
            with open(path + ".tmp", "w") as f:
                f.write(line + "\n")
            os.replace(path + ".tmp", path)
        except OSError:
            pass

# ----------------------------------------------------------------- problem wrapper
class Problem:
    """Bundle of residual/jac/pc/diagnostics/drag. Any callable set with these signatures works."""
    def __init__(self, residual, jac, make_pc=None, diagnostics=None, drag=None):
        self.residual, self.jac, self.make_pc = residual, jac, make_pc
        self.diagnostics, self.drag = diagnostics, drag

class _IdentityPC:
    name = "identity"
    def apply(self, v): return v
    def refresh(self, x): pass

class PCUnavailable(RuntimeError):
    pass

def krylov_bytes(n, restart=300, defl_k=60):
    """GMRES(restart) + CGS2 work + recycled deflation (Z, Y and harmonic-Ritz scratch): 8 n (restart+13+4k)."""
    return 8.0 * n * (restart + 13 + 4 * defl_k)

def make_pc_hook(size, memguard=None, n=None, gmres_restart=300, defl_k=60, **kw):
    """x -> P via gal_pc.make_pc(x, size, memcap[_gb]=...).  The identity preconditioner is OPT-IN ONLY
    (env GAL_PC=none -> returns None and the driver uses identity, announced).  If gal_pc/make_pc is
    missing or the build raises (e.g. MemoryError: no plan fits the cap), PCUnavailable is raised --
    never a silent identity fallback (REFEREE v22 blocker).
    PC budget = min(GAL_PC_CAP_GB [40], guard headroom - GMRES workspace 8 n (restart+12)) with a guard."""
    if os.environ.get("GAL_PC", "") == "none":
        return None
    try:
        import gal_pc
        mk = gal_pc.make_pc
    except (ImportError, AttributeError) as e:
        raise PCUnavailable(f"gal_pc.make_pc unavailable ({e}); set GAL_PC=none to run with the identity "
                            "preconditioner on purpose")
    try:
        params = inspect.signature(mk).parameters
    except (TypeError, ValueError):
        params = {}
    def build(x):
        cap = float(os.environ.get("GAL_PC_CAP_GB", "40")) * 1e9
        if memguard is not None and memguard.headroom() is not None:
            cap = min(cap, memguard.headroom() - krylov_bytes(n or len(x), gmres_restart, defl_k))
            if cap <= 0:
                raise MemoryCapExceeded(f"no memory left for the preconditioner: headroom "
                                        f"{memguard.headroom()/2**30:.1f} GB - Krylov "
                                        f"{krylov_bytes(n or len(x), gmres_restart, defl_k)/2**30:.1f} GB <= 0")
        kk = dict(kw)
        if "memcap_gb" in params:
            kk.setdefault("memcap_gb", cap / 1e9)
        elif "memcap" in params:
            kk.setdefault("memcap", cap)
        try:
            P = mk(x, size, **kk)
        except Exception as e:
            raise PCUnavailable(f"gal_pc.make_pc failed ({type(e).__name__}: {e}) at budget {cap/1e9:.3g} GB")
        if not hasattr(P, "refresh"):
            P.refresh = lambda x: None
        return P
    return build

def load_galerkin_problem(size, memguard=None, gmres_restart=300, defl_k=60):
    """Real gal_core / gal_jac / gal_pc problem at the CURRENT gal_core.RE (see set_re)."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        import gal_core, gal_jac
    except ImportError as e:
        raise SystemExit(f"[gal_newton] gal_core/gal_jac not importable ({e})")
    size = gal_core.size_str(size)
    pc = make_pc_hook(size, memguard=memguard, gmres_restart=gmres_restart, defl_k=defl_k)
    res = lambda x: gal_core.residual(x, size)
    mms = os.environ.get("GAL_MMS")
    if mms:   # manufactured solution by residual shift: R~(x) = R(x) - R(x*), x* exact root (77 sec.3.3)
        xs = np.load(mms)["x"]
        print(f"[gal_newton] MMS mode: exact root x* from {mms} (|x*| = {np.linalg.norm(xs):.3e})")
        r0 = {}
        def res(x):
            if "r" not in r0:
                r0["r"] = gal_core.residual(xs, size)
            return gal_core.residual(x, size) - r0["r"]
    jac = lambda x, v: gal_jac.jac_action(x, v, size)
    import gal_newton_ext as _ext                    # v61 opt-in extensions (env flags, default OFF)
    if _ext.omega_col_on():
        jac = _ext.wrap_jac_omega_col(res, jac)
    return Problem(res, jac, pc,
                   getattr(gal_core, "diagnostics", None) and (lambda r: gal_core.diagnostics(r, size)),
                   getattr(gal_core, "drag", None) and (lambda x: gal_core.drag(x, size)))

def kbands(diag):
    """|R| by k-band from gal_core.diagnostics: k0 k1 k2 k3-5 k6-10 k11-20 k21-K (quadrature sums) + phase."""
    if not diag:
        return ""
    ks = sorted((int(k[2:]), v) for k, v in diag.items() if k.startswith("k=") and k[2:].isdigit())
    if not ks:
        return " ".join(f"{k}={v:.1e}" for k, v in list(diag.items())[:4])
    out = []
    for a, b in [(0, 0), (1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, 10**9)]:
        v = [x for k, x in ks if a <= k <= b]
        if v:
            out.append(f"k{a}{'' if a == b else '-%d' % min(b, ks[-1][0])}={np.sqrt(np.sum(np.square(v))):.1e}")
    if "phase" in diag:
        out.append(f"ph={diag['phase']:.0e}")
    return " ".join(out)

# ----------------------------------------------------------------- GMRES with recycled deflation (v25)
class Deflation:
    """Right deflation preconditioner D = I + Z (T^{-1} - I) Z^T  (Erhel-Burrage-Pohl), Z orthonormal
    (n x k), Y ~ A Z, T = Z^T Y.  Built from harmonic Ritz vectors of the Arnoldi relations of previous
    GMRES cycles / Newton steps (Y may be stale: D is only a preconditioner).  Maps the k outlying
    eigenvalues of A = J P (time-mean PC: ~100 of them, the harmonic-coupling defect) to ~1."""
    def __init__(self, kmax=60):
        self.kmax, self.Z, self.Y, self.Ti = int(kmax), None, None, None

    @property
    def k(self):
        return 0 if self.Z is None else self.Z.shape[1]

    def reset(self):
        self.Z = self.Y = self.Ti = None

    def apply(self, y):
        if self.Z is None:
            return y
        z = self.Z.T @ y
        return y + self.Z @ (self.Ti @ z - z)

    def apply_block(self, Vt):          # Vt: (m, n) rows -> D applied to each row
        if self.Z is None:
            return Vt
        Zt = Vt @ self.Z                # (m, k)
        return Vt + (Zt @ self.Ti.T - Zt) @ self.Z.T

    @staticmethod
    def _harmonic(H):
        """harmonic Ritz pairs of an Arnoldi (m+1) x m Hessenberg H: (H_m^T H_m + h^2 e e^T) g = th H_m^T g."""
        m = H.shape[1]
        Hm = H[:m, :m]
        return sla.eig(H.T @ H, Hm.T)

    @staticmethod
    def _score(th):
        th = np.where(np.isfinite(th), th, 1e300)
        return np.abs(th - 1) + np.abs(1.0 / np.where(th == 0, 1e-300, th) - 1)

    @staticmethod
    def _realify(G, th, keep):
        idx = np.argsort(-Deflation._score(th))
        cols = []
        for i in idx:
            g = G[:, i]
            if len(cols) >= keep:
                break
            if abs(th[i].imag) > 1e-12 * abs(th[i]):
                cols += [g.real, g.imag]
            else:
                cols.append(g.real)
        if not cols:
            return None
        Q, R = np.linalg.qr(np.array(cols).T)
        ok = np.abs(np.diag(R)) > 1e-10 * np.abs(R[0, 0])
        return Q[:, ok]

    def update(self, V, H, m):
        """V: (m+1, n) Arnoldi rows of the DEFLATED operator A D, H: (m+1, m).  New candidate pairs
        U = D V_m g, A U = V_{m+1}^T H g; merged with the stored (Z, Y); best kmax kept."""
        if self.kmax <= 0 or m < 2:
            return
        H = H[:m + 1, :m]
        try:
            th, G = self._harmonic(H)
        except (np.linalg.LinAlgError, ValueError):
            return
        Gr = self._realify(G, th, self.kmax)
        if Gr is None:
            return
        U = self.apply_block((Gr.T @ V[:m]))           # (kk, n)
        AU = (H @ Gr).T @ V[:m + 1]                    # (kk, n)
        if self.Z is not None:
            U = np.vstack([self.Z.T, U]); AU = np.vstack([self.Y.T, AU])
        Q, R, piv = sla.qr(U.T, mode="economic", pivoting=True)
        d = np.abs(np.diag(R))
        r = int(np.sum(d > 1e-8 * d[0]))
        Q, R = Q[:, :r], R[:r, :r]
        Yq = sla.solve_triangular(R.T, AU[piv[:r]], lower=True).T      # A Q = AU[piv] R^{-1}
        try:
            th, G = sla.eig(Yq.T @ Yq, Yq.T @ Q)
        except (np.linalg.LinAlgError, ValueError):
            return
        Gr = self._realify(G, th, self.kmax)
        if Gr is None:
            return
        Z, Y = Q @ Gr, Yq @ Gr
        T = Z.T @ Y
        if not np.all(np.isfinite(T)) or np.linalg.cond(T) > 1e12:
            return
        self.Z, self.Y, self.Ti = Z, Y, np.linalg.inv(T)


def gmres_defl(Aop, b, rtol, restart=300, maxiter=1200, defl=None, callback=None):
    """Right-deflated restarted GMRES for A s = b (x0 = 0): each cycle solves (A D) y = r_c by Arnoldi with
    CGS2 (re)orthogonalisation + Givens, s += D y; after each cycle the deflation D is updated from that
    cycle's Arnoldi relation (GMRES-DR-like; D persists across calls = recycling across Newton steps).
    Returns (s, its, est_rel)."""
    n = b.size
    nb = np.linalg.norm(b)
    s = np.zeros(n)
    if nb == 0:
        return s, 0, 0.0
    D = defl or Deflation(0)
    its, r, rel = 0, b.copy(), 1.0
    while its < maxiter:
        m = min(restart, maxiter - its)
        V = np.empty((m + 1, n)); H = np.zeros((m + 1, m))
        cs, sn = np.zeros(m), np.zeros(m)
        beta = np.linalg.norm(r); V[0] = r / beta
        g = np.zeros(m + 1); g[0] = beta
        j_done = 0
        for j in range(m):
            w = Aop(D.apply(V[j]))
            h = V[:j + 1] @ w; w -= h @ V[:j + 1]
            h2 = V[:j + 1] @ w; w -= h2 @ V[:j + 1]; h += h2
            hn = np.linalg.norm(w)
            H[:j + 1, j] = h; H[j + 1, j] = hn
            if hn > 0:
                V[j + 1] = w / hn
            col = H[:j + 2, j].copy()
            for i in range(j):
                t = cs[i] * col[i] + sn[i] * col[i + 1]
                col[i + 1] = -sn[i] * col[i] + cs[i] * col[i + 1]; col[i] = t
            den = np.hypot(col[j], col[j + 1])
            cs[j], sn[j] = (1.0, 0.0) if den == 0 else (col[j] / den, col[j + 1] / den)
            g[j + 1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]
            its += 1; j_done = j + 1
            rel = abs(g[j + 1]) / nb
            if callback:
                callback(rel)
            if rel <= rtol or hn <= 1e-14 * beta:
                break
        # least squares via the Givens-rotated triangle
        Rt = np.zeros((j_done, j_done))
        for jj in range(j_done):
            col = H[:jj + 2, jj].copy()
            for i in range(jj):
                t = cs[i] * col[i] + sn[i] * col[i + 1]
                col[i + 1] = -sn[i] * col[i] + cs[i] * col[i + 1]; col[i] = t
            col[jj] = cs[jj] * col[jj] + sn[jj] * col[jj + 1]
            Rt[:jj + 1, jj] = col[:jj + 1]
        dg = np.abs(np.diag(Rt))
        if j_done and dg.min() > 1e-14 * dg.max():
            y = sla.solve_triangular(Rt, g[:j_done])
        else:                                           # (near-)singular operator: least squares
            y = np.linalg.lstsq(Rt, g[:j_done], rcond=1e-14)[0]
        s += D.apply(y @ V[:j_done])
        D.update(V, H, j_done)
        del V
        if rel <= rtol or its >= maxiter:
            break
        r = b - Aop(s)                                  # true residual at restart
        rel = np.linalg.norm(r) / nb
        if rel <= rtol:
            break
    return s, its, rel


# ----------------------------------------------------------------- the driver
class NewtonStall(RuntimeError):
    pass

class WallTime(RuntimeError):
    pass

def newton_krylov(prob, x0, *, tol=1e-10, maxit=50, gmres_restart=300, gmres_maxiter=1200, defl_k=60,
                  eta0=float(os.environ.get("GAL_ETA0", "0.1")), eta_max=float(os.environ.get("GAL_ETA_MAX", "0.5")), eta_min=1e-10, ew_gamma=0.9, ew_alpha=2.0,
                  pc_budget_it=None, pc_max_age=8, ls_max=12, max_step_rel=None, stall_steps=4, stall_ratio=0.95,
                  checkpoint=None, meta=None, ck_arrays=None, memguard=None, log=print, start_it=0,
                  deadline=None, tag="", status_file=None, verbose_diag=False):
    """Inexact Newton, right-preconditioned GMRES, Eisenstat-Walker (choice 2, safeguarded), Armijo
    backtracking (optionally started from the trust cap max_step_rel).  PC refresh policy: (i) GMRES fails / > pc_budget_it its / misses eta -> refresh + one
    retry; (ii) after pc_max_age accepted steps; (iii) after a damped step (lam < 1/4); (iv) failed line
    search -> refresh, eta/10, one retry.  Atomic checkpoint after every ACCEPTED step; one status line per
    iteration.  Returns (x, info).  Raises MemoryCapExceeded / NewtonStall / WallTime (checkpoint intact)."""
    mg = memguard or MemGuard(None, limit=None)
    x = np.array(x0, dtype=float if np.isrealobj(x0) else complex)
    n = x.size
    pc = prob.make_pc(x) if prob.make_pc else _IdentityPC()
    defl = Deflation(defl_k)
    import gal_newton_ext as _ext                    # v61: GAL_DEFL_SAVE / GAL_DEFL_LOAD (default OFF)
    _dsave, _dload = os.environ.get("GAL_DEFL_SAVE"), os.environ.get("GAL_DEFL_LOAD")
    if _dload:
        _ext.defl_load(_dload, defl, n, dict(meta or {}), lambda y: prob.jac(x, pc.apply(y)), log=log)
    if pc_budget_it is None:
        pc_budget_it = gmres_maxiter
    pc_age, t_start = 0, time.time()
    r = prob.residual(x); nr = np.linalg.norm(r)
    hist, eta, nr_prev = [nr], eta0, None
    meta = dict(meta or {})
    def ck(path, it):
        if path:
            save_checkpoint(path, x, dict(meta, it=it, res=nr, hist=hist, eta=eta, time=time.time()),
                            **(ck_arrays or {}))
    def report(it, lam=None, gm=None, pcs="", dt=0.0):
        d = prob.diagnostics(r) if prob.diagnostics else None
        s = f"[{tag}it {it:3d}] |R|={nr:.3e} {kbands(d)} Om={x[-1].real:.10f} St={x[-1].real/np.pi:.8f}"
        if prob.drag:
            try: s += f" Cd={prob.drag(x):.6f}"
            except Exception: pass
        if lam is not None:
            s += f" lam={lam:g} gmres={gm} eta={eta:.1e} defl={defl.k}"
        s += (f" pc={pcs or getattr(pc, 'name', type(pc).__name__)}:{pc_age} dt={dt:.1f}s "
              f"rss={rss_bytes()/2**30:.2f}G mem={mem_current_bytes()/2**30:.2f}G")
        log(s); write_status(status_file, s)
        if verbose_diag and d:
            for k, v in d.items():
                log(f"          {k}: {v:.3e}")
    report(start_it)
    it = start_it
    for it in range(start_it + 1, start_it + maxit + 1):
        if nr <= tol:
            it -= 1
            break
        if deadline and time.time() > deadline:
            raise WallTime(f"wall-time budget exhausted before it {it} (|R|={nr:.3e})")
        t_it, pcs = time.time(), ""
        mg.check(f"newton it {it} start")
        if nr_prev is not None:   # Eisenstat-Walker choice 2 with safeguard
            e_new = ew_gamma * (nr / nr_prev) ** ew_alpha
            if ew_gamma * eta ** ew_alpha > 0.1:
                e_new = max(e_new, ew_gamma * eta ** ew_alpha)
            eta = min(eta_max, e_new)
        eta = min(max(eta, 0.5 * tol / nr, eta_min, float(os.environ.get("GAL_ETA_FLOOR", "0"))), eta_max)   # v97 floor
        if pc_age >= pc_max_age:
            mg.check('before PC refresh'); pc.refresh(x); pc_age = 0; pcs = "refresh(age)"; defl.reset()
        for ls_try in (0, 1):
            # right-preconditioned, right-deflated GMRES (v25): solve (J P) s = -r, d = P s; the deflation
            # space D (harmonic Ritz vectors of J P) is recycled across GMRES cycles and Newton steps.
            J = lambda v, x=x: prob.jac(x, v)
            AP = lambda y: J(pc.apply(y))
            for attempt in (0, 1):
                cnt, tg = [0], time.time()
                def cb(rel_est):
                    cnt[0] += 1
                    if cnt[0] % 20 == 0: mg.check(f"GMRES it {it}/{cnt[0]}")
                    if cnt[0] % 50 == 0:
                        log(f"          gmres {cnt[0]:4d} rel~{rel_est:.2e} (eta {eta:.1e}) defl={defl.k} "
                            f"{time.time() - tg:.0f}s")
                y, _, _ = gmres_defl(AP, -r, eta, restart=gmres_restart, maxiter=gmres_maxiter,
                                     defl=defl, callback=cb)
                d = pc.apply(y)
                lres = np.linalg.norm(J(d) + r) / nr
                mg.check(f"after GMRES it {it}")
                if (cnt[0] <= pc_budget_it and lres <= 1.01 * eta) or attempt == 1 or \
                   (pc_age == 0 and lres < 0.5):      # fresh PC: a rebuild cannot help; take the descent
                    break
                log(f"          GMRES over budget (its={cnt[0]}, rel={lres:.2e}, eta={eta:.2e}, "
                    f"pc_age={pc_age}) -> preconditioner refresh")
                mg.check('before PC refresh'); pc.refresh(x); pc_age = 0; pcs = "refresh(gmres)"; defl.reset()
            if _dsave:
                try: _ext.defl_save(_dsave, defl, n, dict(meta, it=it), x)
                except OSError as e: log(f"          GAL_DEFL_SAVE failed: {e}")
            if lres > 0.99:
                if checkpoint: ck(checkpoint + ".stall.npz", it)
                raise NewtonStall(f"it {it}: GMRES made no progress (rel lin res {lres:.2e}, "
                                  f"{cnt[0]} its) even after PC refresh")
            # backtracking on ||R|| (Armijo, t=1e-4 relative to the predicted linear decrease)
            lam, accepted = 1.0, False
            if max_step_rel:            # trust cap: |lam d| <= max_step_rel * max(|x|, 1) (x incl. Omega)
                lam = min(1.0, max_step_rel * max(np.linalg.norm(x), 1.0) / max(np.linalg.norm(d), 1e-300))
            for ls in range(ls_max):
                xt = x + lam * d
                rt = prob.residual(xt); nrt = np.linalg.norm(rt)
                if np.isfinite(nrt) and nrt <= (1 - 1e-4 * lam * (1 - lres)) * nr:
                    accepted = True; break
                lam *= 0.5
            if accepted or ls_try == 1:
                break
            log(f"          line search failed (|d|={np.linalg.norm(d):.2e}, lin rel {lres:.1e}) -> "
                "PC refresh + eta/10, retry")
            mg.check('before PC refresh'); pc.refresh(x); pc_age = 0; pcs = "refresh(ls)"; defl.reset(); eta = max(eta / 10, eta_min)
        if not accepted:
            if checkpoint: ck(checkpoint + ".stall.npz", it)
            raise NewtonStall(f"it {it}: line search failed after {ls_max} halvings (twice, PC refreshed) "
                              f"(|R|={nr:.3e}, lin rel res {lres:.2e}, |d|={np.linalg.norm(d):.2e}); "
                              "not a descent direction -> Jacobian/residual mismatch or far from a root")
        nr_prev, x, r, nr = nr, xt, rt, nrt
        hist.append(nr); pc_age += 1
        if lam < 0.25:
            mg.check('before PC refresh'); pc.refresh(x); pc_age = 0; pcs = pcs or "refresh(damped)"; defl.reset()
        ck(checkpoint, it)
        report(it, lam, cnt[0], pcs, time.time() - t_it)
        if len(hist) > stall_steps and nr > tol and \
           hist[-1] > stall_ratio ** stall_steps * hist[-1 - stall_steps]:
            if checkpoint: ck(checkpoint + ".stall.npz", it)
            raise NewtonStall(f"it {it}: |R| reduced by < {1-stall_ratio**stall_steps:.0%} over "
                              f"{stall_steps} steps (history {['%.2e' % h for h in hist[-stall_steps-1:]]})")
    return x, dict(converged=bool(nr <= tol), res=nr, hist=hist, its=len(hist) - 1, it=it,
                   time=time.time() - t_start)

# ----------------------------------------------------------------- continuation in Re
class ContinuationFailed(RuntimeError):
    pass

def continuation(solve, x0, re0, re1, h0, *, hmin=0.25, grow=1.5, state=None, on_state=None, log=print):
    """Natural-parameter continuation re0 -> re1: secant predictor, automatic step halving on failure,
    step regrowth (x grow, capped at h0) after successes.
    solve(x_init, Re, first_it) -> (x, info); failure = NewtonStall or info['converged'] False.
    NOT caught: MemoryCapExceeded, PCUnavailable, WallTime (fatal / resumable).
    state (resume) = dict(re_conv, re_prev, re_try, h, it, hist, xs={'x_try','x_conv','x_prev'}).
    on_state(state, converged_at) is called after every continuation decision.  Returns (x, Re, hist)."""
    sgn = 1.0 if re1 >= re0 else -1.0
    st = state or dict(re_conv=None, re_prev=None, re_try=float(re0), h=abs(float(h0)), it=0,
                       xs=dict(x_try=np.asarray(x0, float)), hist=[])
    while True:
        xs, re_try = st["xs"], st["re_try"]
        log(f"[cont] Re={re_try:g} (last converged {st['re_conv']}, step {st['h']:g})")
        ok, info, x = False, None, None
        try:
            x, info = solve(xs["x_try"], re_try, st.get("it", 0))
            ok = info["converged"]
            if not ok:
                log(f"[cont] Newton not converged at Re={re_try:g} (|R|={info['res']:.2e})")
        except NewtonStall as e:
            log(f"[cont] Newton stalled at Re={re_try:g}: {e}")
        if ok:
            st["hist"].append([re_try, info["its"], info["res"]])
            if st["re_conv"] is not None:
                xs["x_prev"], st["re_prev"] = xs["x_conv"], st["re_conv"]
            xs["x_conv"], st["re_conv"] = x, re_try
            if abs(re_try - re1) < 1e-12:
                st["done"] = True
                if on_state: on_state(st, converged_at=re_try)
                return x, re_try, st["hist"]
            if len(st["hist"]) > 1:
                st["h"] = min(abs(float(h0)), st["h"] * grow)
        else:
            if st["re_conv"] is None:
                raise ContinuationFailed(f"no converged solution at the start Re={re_try:g} "
                                         "(continuation cannot begin; better seed needed)")
            st["h"] /= 2.0
            if st["h"] < hmin:
                raise ContinuationFailed(f"step {st['h']:g} < hmin {hmin:g} after failure at Re={re_try:g} "
                                         f"(last converged Re={st['re_conv']:g})")
        rc = st["re_conv"]
        nxt = rc + sgn * st["h"]
        nxt = min(nxt, re1) if sgn > 0 else max(nxt, re1)
        if st["re_prev"] is not None and rc != st["re_prev"]:      # secant predictor
            xs["x_try"] = xs["x_conv"] + (nxt - rc) / (rc - st["re_prev"]) * (xs["x_conv"] - xs["x_prev"])
        else:
            xs["x_try"] = xs["x_conv"].copy()
        st["re_try"], st["it"] = nxt, 0
        if on_state: on_state(st, converged_at=re_try if ok else None)

# ----------------------------------------------------------------- DtN Omega anchor (REVIEW2 M4)
def _freeze_anchor(val):
    try:
        import gal_bc
        gal_bc.set_dtn_anchor(val)
    except (ImportError, AttributeError):
        if val is not None:
            raise

# ----------------------------------------------------------------- CLI
RE_NOW = float(os.environ.get("GAL_RE", "65"))

class _Terminated(BaseException):
    pass

def _on_signal(sig, frame):
    raise _Terminated(signal.Signals(sig).name)

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--seed", required=True, help="npz with x (and optional meta.size, meta.Re)")
    ap.add_argument("--size", required=True, help="E,p,M,K target size")
    ap.add_argument("--out", required=True, help="checkpoint/output npz (resumed if it exists)")
    ap.add_argument("--maxit", type=int, default=30, help="Newton iterations per Re")
    ap.add_argument("--memcap", type=float, default=71.0, help="cap in GB (min with cgroup memory.max)")
    ap.add_argument("--memfrac", type=float, default=0.90)
    ap.add_argument("--tol", type=float, default=1e-10)
    ap.add_argument("--re-start", type=float, default=None,
                    help="continuation start Re (default: seed meta.Re if present, else GAL_RE = no continuation)")
    ap.add_argument("--re-step", type=float, default=5.0, help="initial/max continuation step in Re")
    ap.add_argument("--re-hmin", type=float, default=0.25, help="min Re step before giving up (exit 5)")
    ap.add_argument("--cont-tol", type=float, default=None, help="Newton tol at intermediate Re (default 1e3*tol)")
    ap.add_argument("--threads", type=int, default=None, help="BLAS/OpenMP threads (also env GAL_THREADS)")
    ap.add_argument("--max-hours", type=float, default=None, help="wall-time budget; exit 8 when exhausted")
    ap.add_argument("--pc-max-age", type=int, default=8)
    ap.add_argument("--max-step-rel", type=float, default=None, help="trust cap |step| <= f*max(|x|,1)")
    ap.add_argument("--ls-max", type=int, default=12, help="max backtracking halvings")
    ap.add_argument("--gmres-restart", type=int, default=None,
                    help="default 300; zone sizes 40 (Fix A) -- production zone memory 53 GB needs the Krylov space cut")
    ap.add_argument("--gmres-maxiter", type=int, default=1200)
    ap.add_argument("--defl-k", type=int, default=None, help="recycled deflation space size (0 = off); default 60, zone 2 (Fix A)")
    ap.add_argument("--dtn-anchor", default="auto",
                    help="exact-DtN Omega anchor for the FINAL-Re solve: 'auto' (freeze at the grid anchor of the "
                         "seed's Omega; on resume the checkpoint's), 'grid' (unfrozen: jumps at cell edges), or a float")
    ap.add_argument("--verbose-diag", action="store_true", help="also print every diagnostics entry")
    a = ap.parse_args(argv)
    say = lambda s: print(f"[gal_newton] {s}", flush=True)
    log = lambda s: print(s, flush=True)
    for sg in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        try: signal.signal(sg, _on_signal)
        except (ValueError, OSError): pass
    if a.threads:
        try:
            import threadpoolctl; threadpoolctl.threadpool_limits(a.threads)
        except ImportError:   # env vars were already set before numpy import (_early_threads): sufficient
            print(f"[gal_newton] threadpoolctl missing; BLAS threads from env OMP/OPENBLAS/MKL_NUM_THREADS="
                  f"{os.environ.get('OPENBLAS_NUM_THREADS')}", flush=True)
    deadline = time.time() + 3600 * a.max_hours if a.max_hours else None
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import gal_core
    dst = parse_size(a.size); sz = gal_core.size_str(dst)
    re1 = RE_NOW
    mg = MemGuard(a.memcap, a.memfrac)
    cg = cgroup_limit_bytes()
    say(f"memory cap {mg.cap/2**30:.1f} GB (guard at {a.memfrac:.0%}; cgroup "
        f"{'%.1f GB' % (cg/2**30) if cg else 'unlimited'}), threads {os.environ.get('OMP_NUM_THREADS', 'default')}, "
        f"GAL_PC={os.environ.get('GAL_PC', '(gal_pc.make_pc)')}")
    resumed, state, xref = os.path.exists(a.out), None, None
    try:
        if resumed:
            x, meta, arrays = load_checkpoint(a.out, arrays=True)
            if meta.get("R") is not None and abs(float(meta["R"]) - gal_core.RDOM) > 1e-9:   # v63
                say(f"checkpoint {a.out} has R {meta['R']} != GAL_R {gal_core.RDOM:g}; refuse to resume"); return EXIT["input"]
            if (meta.get("gal_grade") or None) != (os.environ.get("GAL_GRADE", "") or None):   # v86
                say(f"checkpoint {a.out} has GAL_GRADE {meta.get('gal_grade')!r} != env {os.environ.get('GAL_GRADE')!r}; refuse to resume"); return EXIT["input"]
            if (meta.get("gal_enrich") or None) != (gal_core._env_enrich() or None):   # v89
                say(f"checkpoint {a.out} has GAL_ENRICH {meta.get('gal_enrich')!r} != env {gal_core._env_enrich()!r}; refuse to resume"); return EXIT["input"]
            try:
                check_zone_meta(meta, dst)                                        # v93 ZONE_SPEC sec.6
            except ValueError as e:
                say(f"checkpoint {a.out}: {e}; refuse to resume"); return EXIT["input"]
            if not meta.get("size") or not same_size(meta["size"], dst):
                say(f"checkpoint {a.out} has size {meta.get('size')} != {dst}; refuse to resume"); return EXIT["input"]
            tgt = float(meta.get("Re_target", meta.get("Re", re1)))
            if abs(tgt - re1) > 1e-12:
                say(f"checkpoint {a.out} has target Re {tgt} != GAL_RE {re1}; refuse to resume"); return EXIT["input"]
            if meta.get("converged_final"):
                say(f"{a.out} already converged at Re={re1:g} (|R|={meta.get('res'):.3e}); nothing to do")
                return EXIT["converged"]
            re0 = float(meta.get("Re_start", re1))
            state, xref = meta.get("cont"), arrays.get("xref")
            if xref is None:
                say("WARNING: checkpoint has no xref; phase reference reset to the resumed iterate (valid root, other phase)")
            if state:
                state["xs"] = {k[3:]: v for k, v in arrays.items() if k.startswith("xs_")}
                state["xs"]["x_try"] = x              # latest accepted iterate at re_try
                state["it"] = int(meta.get("it", 0))
            say(f"resuming from {a.out} at Re={meta.get('Re')} it {meta.get('it', 0)}, |R|={meta.get('res', float('nan')):.3e}")
        else:
            z = np.load(a.seed)
            x, meta = load_checkpoint(a.seed) if "meta" in z.files else (z["x"], {})
            if meta.get("R") is not None and abs(float(meta["R"]) - gal_core.RDOM) > 1e-9:   # v63
                raise ValueError(f"seed {a.seed} was solved on [1,{float(meta['R']):g}] but GAL_R = {gal_core.RDOM:g}; "
                                 f"prolong_gal cannot change the outer radius -- convert first: python3 seed_domain.py "
                                 f"{a.seed} {float(meta['R']):g} OUT.npz {gal_core.RDOM:g} {sz}")
            if meta.get("R") is None:
                say(f"WARNING: seed meta has no R; assuming it was solved at GAL_R = {gal_core.RDOM:g} (v63)")
            src = meta.get("size")
            if src and not same_size(src, dst):
                gal_core.check_meta(meta, src)          # B1: the seed's own spec / n_radial must be consistent
                check_enrich_meta(meta, src)            # v90
                say(f"prolonging seed {gal_core.size_str(src)} -> {sz}")
                x = prolong_gal(x, src, dst, log=say)
                if zone_tok(dst) is not None:
                    say(f"zone cut: removed |dc| = {LAST_ZCUT.get('abs', 0):.3e} (rel {LAST_ZCUT.get('rel', 0):.3e})")
            elif src:
                gal_core.check_meta(meta, dst)          # B1: refuse n_radial != Core.n
                check_enrich_meta(meta, dst)            # v90: X token must match
                check_zone_meta(meta, dst)              # v93: Z token must match
            if len(x) != gal_core.x_len(dst):
                raise ValueError(f"seed length {len(x)} != x_len({sz}) = {gal_core.x_len(dst)}")
            re0 = a.re_start if a.re_start is not None else float(meta.get("Re", re1))
    except (OSError, ValueError, KeyError) as e:
        say(f"bad input: {type(e).__name__}: {e}"); return EXIT["input"]
    cont = abs(re0 - re1) > 1e-12
    anchor = dict(val=None)
    if a.dtn_anchor != "grid":
        try:
            import gal_bc
            if a.dtn_anchor != "auto":
                anchor["val"] = float(a.dtn_anchor)
            elif resumed and meta.get("dtn_anchor") is not None:
                anchor["val"] = float(meta["dtn_anchor"])
            elif not cont:
                gal_bc.set_dtn_anchor(None); anchor["val"] = float(gal_bc.dtn_anchor(float(x[-1])))
            else:
                anchor["lazy"] = True      # continuation: freeze at the first final-Re iterate's Omega
            if resumed and meta.get("dtn_anchor") is not None and abs(float(meta["dtn_anchor"]) - anchor["val"]) > 0:
                say(f"checkpoint dtn_anchor {meta['dtn_anchor']} != requested {anchor['val']}; refuse to resume")
                return EXIT["input"]
        except (ImportError, AttributeError) as e:
            say(f"WARNING: cannot freeze the DtN Omega anchor ({e}); residual uses the Omega grid"); anchor["val"] = None
    say(f"DtN Omega anchor for the final solve: {anchor['val'] if anchor['val'] is not None else 'grid (unfrozen)'}")
    # v93 integration (ZONE_SPEC sec.4): zone sizes default to a small Krylov space.  krylov_bytes = 8 n (restart+13+4k):
    # production x_len 2 464 905 -> 300/60: 10.9 GB, 150/30: 5.6 GB (total 58 GB > 55), 60/10: 2.07 GB (total 54.5 GB).
    # Fix A: r_d=61.67 x_len 2 507 337 -> 40/2: 1.22 GB; with the implicit Woodbury the total is 52.9 GB (gal_pc memory).
    _zon = zone_tok(sz) is not None
    if a.gmres_restart is None:
        a.gmres_restart = ZONE_GMRES_RESTART if _zon else 300
    if a.defl_k is None:
        a.defl_k = ZONE_DEFL_K if _zon else 60
    # pre-flight: Krylov workspace alone must fit (B2); the PC gets what is left (make_pc_hook)
    kb = krylov_bytes(len(x), a.gmres_restart, a.defl_k)
    if mg.headroom() is not None and kb > mg.headroom():
        say(f"ABORT (memory pre-flight): Krylov workspace {kb/2**30:.1f} GB (n={len(x)}, restart "
            f"{a.gmres_restart}, defl {a.defl_k}) > headroom {mg.headroom()/2**30:.1f} GB"); return EXIT["memory"]
    say(f"Krylov workspace {kb/2**30:.2f} GB (n={len(x)}, restart {a.gmres_restart}, defl {a.defl_k})")
    meta0 = dict(size=gal_core.size_meta(sz), size_spec=sz, n_radial=int(gal_core._core_for(sz).n), R=float(gal_core.RDOM),
                 seed=a.seed, Re_start=re0, Re_target=re1, gal_grade=os.environ.get("GAL_GRADE", "") or None)   # v86
    if zone_tok(sz) is not None:
        meta0["zone"] = list(zone_tok(sz)); meta0["gal_zone"] = gal_core.zone_env(sz)          # v93
        if LAST_ZCUT and not resumed: meta0["zcut"] = dict(LAST_ZCUT)
    if gal_core._env_enrich():
        meta0["gal_enrich"] = gal_core._env_enrich()                                       # v89
    import gal_bc as _gb                                    # v67b (313 / 309 sec.1.4): record the BC convention
    meta0.update(bc_m0=_gb.m0_edge(), dtn_k0=_gb.k0_dtn_mode(), dtn_knz=_gb.knz_dtn_mode())
    meta0['env'] = {k: v for k, v in sorted(os.environ.items()) if k.startswith(('GAL_', 'LIFT_'))}   # 507: full provenance
    if os.environ.get('GAL_WAKELIFT'):
        import hashlib as _hl
        with open(os.environ['GAL_WAKELIFT'], 'rb') as _f: meta0['wakelift_sha256'] = _hl.sha256(_f.read()).hexdigest()
    if meta0['dtn_knz'] == 'arb': meta0.update(dtn_knz_omega=_gb.knz_omega(), dtn_knz_omega_hex=float(_gb.knz_omega()).hex())   # v69 (326)
    status_file = a.out + ".status"
    stem = a.out[:-4] if a.out.endswith(".npz") else a.out
    say(f"size={sz} n={len(x)} Re {re0:g} -> {re1:g}" + (f" (continuation, step {a.re_step:g})" if cont else ""))
    cur = dict(xref=xref, reset_ref=False, state=state, eta0=meta.get("eta") if resumed else None)

    def solve(x_init, Re, first_it):
        set_re(Re)
        final = abs(Re - re1) < 1e-12
        if cur["xref"] is None or cur["reset_ref"]:
            cur["xref"] = np.asarray(x_init, float)
        cur["reset_ref"] = False
        gal_core.set_phase_ref(sz, gal_core.unpack_x(cur["xref"], sz)[0])   # Re<d_tau c_ref, c - c_ref> = 0
        if final and anchor["val"] is None and anchor.get("lazy"):
            _freeze_anchor(None)
            import gal_bc; anchor["val"] = float(gal_bc.dtn_anchor(float(x_init[-1])))
            say(f"DtN Omega anchor frozen for the final Re: {anchor['val']}")
        if anchor["val"] is not None and final:
            _freeze_anchor(anchor["val"])
        else:
            _freeze_anchor(None)
        prob = load_galerkin_problem(sz, memguard=mg, gmres_restart=a.gmres_restart, defl_k=a.defl_k)
        if prob.make_pc is None:
            say("PRECONDITIONER: identity (GAL_PC=none, opt-in)")
        arr = {"xref": cur["xref"]}
        m = dict(meta0, Re=Re, final=final, dtn_anchor=anchor["val"] if final else None)
        if cur["state"]:
            arr.update({"xs_" + k: v for k, v in cur["state"]["xs"].items() if k != "x_try"})
            m["cont"] = {k: v for k, v in cur["state"].items() if k != "xs"}
        return newton_krylov(prob, x_init, tol=a.tol if final else (a.cont_tol or 1e3 * a.tol), maxit=a.maxit,
                             checkpoint=a.out, meta=m, ck_arrays=arr, memguard=mg, start_it=first_it,
                             eta0=float(cur["eta0"]) if first_it and cur.get("eta0") else 0.1,
                             deadline=deadline, log=log, tag=f"Re={Re:g} ", status_file=status_file,
                             pc_max_age=a.pc_max_age, max_step_rel=a.max_step_rel, ls_max=a.ls_max,
                             gmres_restart=a.gmres_restart,
                             gmres_maxiter=a.gmres_maxiter, defl_k=a.defl_k, verbose_diag=a.verbose_diag)

    def on_state(st, converged_at=None):
        cur["state"], cur["reset_ref"] = st, True
        if converged_at is not None:
            save_checkpoint(f"{stem}.Re{converged_at:g}.npz", st["xs"]["x_conv"],
                            dict(meta0, Re=converged_at, converged=True))
            say(f"converged at Re={converged_at:g} -> {stem}.Re{converged_at:g}.npz")
        if not st.get("done"):
            arr = {"xref": st["xs"]["x_conv"]}
            arr.update({"xs_" + k: v for k, v in st["xs"].items() if k != "x_try"})
            save_checkpoint(a.out, st["xs"]["x_try"], dict(meta0, Re=st["re_try"], it=0, res=float("nan"),
                            cont={k: v for k, v in st.items() if k != "xs"}), **arr)

    try:
        if cont:
            xf, _, hist = continuation(solve, x, re0, re1, a.re_step, hmin=a.re_hmin, state=state,
                                       on_state=on_state, log=log)
            say(f"continuation done: (Re, its) = {[(h[0], h[1]) for h in hist]}")
            info = dict(converged=True, res=hist[-1][2], hist=[])
        else:
            xf, info = solve(x, re1, int(meta.get("it", 0)) if resumed else 0)
        if info["converged"]:
            _, mlast = load_checkpoint(a.out) if os.path.exists(a.out) else (None, dict(meta0, Re=re1))
            save_checkpoint(a.out, xf, dict(mlast, Re=re1, converged_final=True, res=float(info["res"])),
                            xref=cur["xref"])
    except MemoryCapExceeded as e:
        say(f"ABORT (memory): {e}; last accepted iterate is in {a.out}"); return EXIT["memory"]
    except PCUnavailable as e:
        say(f"ABORT (preconditioner): {e}"); return EXIT["pc"]
    except NewtonStall as e:
        say(f"STALL: {e}"); return EXIT["stall"]
    except ContinuationFailed as e:
        say(f"CONTINUATION FAILED: {e}; converged states in {stem}.Re*.npz"); return EXIT["continuation"]
    except WallTime as e:
        say(f"WALLTIME: {e}; rerun the same command to resume"); return EXIT["walltime"]
    except _Terminated as e:
        say(f"TERMINATED by {e}; last accepted iterate is in {a.out}; rerun the same command to resume")
        return EXIT["signal"]
    say(f"done: converged={info['converged']} |R|={info['res']:.3e} Re={re1:g}")
    return EXIT["converged"] if info["converged"] else EXIT["maxit"]

if __name__ == "__main__":
    sys.exit(main())
