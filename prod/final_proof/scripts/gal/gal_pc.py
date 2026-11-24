"""gal_pc.py -- preconditioner for the Galerkin periodic-orbit Newton system  (v23, owner: pc).

CONTRACT.  Every matrix entry comes from gal_jac (gal_jac.block / gal_jac._trace_rows_c / gal_jac.border):
the SAME code path as the Jacobian action (block == jac_array to ~1e-16, tests/test_pc.py).  The only
modification is DROPPING Galerkin entries with |m - m'| > bm (angular band); it is recorded in P.report.
Nothing is ever degraded silently: if the chosen configuration does not fit the memory cap, make_pc
raises GalPCMemoryError (a MemoryError) BEFORE assembling anything; gal_newton turns that into
PCUnavailable (no identity fallback).

DEFAULT = mode 'coupled'  (PackedBandedPC).  P^{-1} is the REAL Fix(S)-packed Jacobian that gal_newton
sees -- all harmonics k = -K..K coupled INCLUDING the conjugate couplings c_k <-> conj c_{-k}, the Fix(S)
fold m <-> -m -- with the Galerkin couplings |m-m'| > bm dropped:
    A_pk = Pr Re(J_C U) + Pi Im(J_C U),     J_C = [gal_jac.block(k, kp, bm)]_{k=0..K, kp=-K..K}
(U = gf.unpack, Pr/Pi = gf.pack as sparse maps).  The outer-boundary closure rows (Oseen DtN, DENSE in m)
are kept EXACTLY (trace='full'): their off-band part is a low-rank row update handled by a Woodbury
capacitance (rank = number of closure rows, ~2 per packed (k,m) slot).  A_pk is equilibrated (row, col)
and factorized by a banded real LU (m-major order, NATURAL => fill confined to the band, predictable).
Omega column u = dR/dOmega and phase row phi (gal_jac.border): exact 1x1 Schur complement.
bm >= 2M (bm='full') makes P = J^{-1} exactly (1 GMRES iteration; verified).

WHY NOT the time-mean (k-block-diagonal) PC any more (measured, 6,8,8,2 at the Re=65 N40 spec seed,
right-preconditioned GMRES to 1e-8): time-mean exact per k (full m band) 174 its; + k-coupling |k|<=1
94 its (stalls at 1.5e-4); all k coupled 1 it.  The k = 1 fluctuation is ~70% of the free-stream
coefficient, so harmonic coupling is O(1).  Legacy time-mean PC: make_pc(..., mode='timemean').
WHY NOT per-m (block-diagonal in m) solvers: the free stream couples m <-> m+-1 at O(U r/(nu m)) >> 1
in the far field: bm = 0 stalls (rel.res 0.86 after 400 its); block Gauss-Seidel / SGS sweeps in m
DIVERGE (amplification 1e5); a p-two-level (exact m-coupled coarse radial space + per-m bubbles) stalls
at 0.96.  The m-coupled far-field (Oseen) operator must be factorized.

MEMORY (pc_memory_gb): banded LU of a real L x L matrix, L = gf.fixS_dim(K,M)*nj, slab width
w = (2K+1)*nj reals per angular index; NATURAL-order fill nnz ~ L*w*(A0 + A1*min(bm,M)) (LU_FILL, an
upper bound of every measured case, ratio 0.79-0.99) capped by L*(3bw+1) and L^2.  Modelled GB
(f64, trace=full):  stage 1 16,10,48,8: bm=1 13, bm=4 35, bm=8 64, full 220;  stage 2 16,14,160,16:
bm=1 400;  PRODUCTION 28,64,603,25 (nj=1737, L=5.3e7, w=8.9e4): bm=1 2.3e5 GB.  The legacy time-mean PC
(k-block-diagonal) is 7.2e3 GB at production (bm=1) and does not converge at orbit amplitude anyway.
No factorization-based PC fits production under 35 GB (4 orders of magnitude); see API.md gal_pc.
Run  python3 gal_pc.py memory E,p,M,K [bm]  for the table (first line = GB; exit 4 if > cap).

v24 MODE 'oseen' (OseenPC, the polishing PC; see API.md gal_pc): per k the time-mean linearisation with
|m-m'| <= bm (default 1) and the closure rows exact (Woodbury, rank 86+1 per k at M = 603).  On a synthetic
Karman state (tests/test_pc.py::wake_state) bm=1 needs 31-42 GMRES its (sizes to 8,8,24,3 / 6,8,48,2);
bm = 0 (per-(k,m) radial blocks = candidate (a)), coarse-space and radially/m-restricted couplings, and block
ILU all stall or blow up: the free-stream m <-> m+-1 advection is needed at every r, radial dof and m.
Fits stage 2 (16,14,160,16: 22 GB) but NOT production: doc80,603,25 (nj = 1452) bm=1 5.3e3 GB, bm=0 332 GB.
Sizes 'doc80,M,K' use gal_basis.RadialBasis.from_layout('doc80').
"""
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla

try:
    import gal_jac as J
    STANDIN = False
except ImportError:          # STAND-IN (tests only)
    import gal_jac_standin as J
    STANDIN = True

if os.environ.get("GAL_FAST_EVAL", "") == "1" and not STANDIN:    # v61, default OFF: memoised basis/test fields
    import gal_pc_par as _gpp
    _gpp.install_fast_eval()


import re
import threading
_ASM_LOCK = threading.RLock()


class GalPCMemoryError(MemoryError):
    """Raised by make_pc BEFORE any assembly when the modelled PC memory exceeds the cap."""


DEFAULT_MEMCAP_GB = 35.0    # PC budget; gal_newton passes memcap_gb (min(GAL_PC_CAP_GB, guard headroom))
DEFAULT_BM = "full"         # angular band |m-m'| <= bm of the kept Galerkin couplings; 'full' = 2M = exact J^{-1}.
                            # Measured on seed states: bm < ~M does not converge (6,8,16,2: bm=8 95 its, 16: 2).
DEFAULT_TRACE = "full"      # closure rows kept exactly (Woodbury); 'band' = truncate them like the rest
DEFAULT_DTYPE = "f64"       # LU storage: 'f64' | 'f32' (half memory; PC-only accuracy loss)
DEFAULT_MODE = "coupled"    # 'coupled' (PackedBandedPC) | 'timemean' (legacy PackedPC)

# LU fill calibration (NATURAL order, m-major, real packed, equilibrated), nnz(L+U)/(L*w) = A0 + A1*bm,
# measured on real gal_jac operators (see tests/test_pc.py::test_fill_model; max over sizes, +10%).
LU_FILL = (1.4, 2.1)
BYTES = {"f64": 11, "f32": 7}   # resident bytes per LU nnz (SuperLU, measured VmRSS 10.1 / 6.2, +10%)


# ======================================================================= sizes / memory model
def _parse(size):
    """Size -> (spec, p, M, K) via gal_core.parse_size / size_str (API.md SIZE SPEC): 'E,p,M,K[,Lx]',
    'doc80[_small],M,K[,Lx]' (bare doc80 = L1).  spec = canonical gal_core.size_str; p = (max) degree."""
    import gal_core as gc
    d = gc.parse_size(size)
    return gc.size_str(size), int(d["p"]), int(d["M"]), int(d["K"])


def _basis(spec):
    import gal_core as gc
    return gc.make_basis(spec)


def _nj(spec, p=None):
    """Radial dimension of the size's basis (gal_core.make_basis(spec).n: doc80 L1 1452, L0 1449, doc80_small 145/142).
    v90 (P6): with an `X` (GAL_ENRICH) token this is n_poly + n_enr = Core.n -- the per-k Oseen blocks are
    (2M+1) n square with k-dependent entries in the enrichment columns (k = 0: identity rows/cols, gal_jac)."""
    return _basis(spec).n


def _resolve_bm(bm, M, allow0=False):
    if bm is None:
        bm = os.environ.get("GAL_PC_BM", DEFAULT_BM)
    if isinstance(bm, str):
        bm = 2 * M if bm.strip().lower() in ("full", "none", "all") else int(bm)
    bm = int(bm)
    if bm < 0 or (bm < 1 and not allow0):
        raise ValueError("gal_pc: bm < 1 drops the free-stream m+-1 coupling (PC stalls); refusing")
    return min(bm, 2 * M)


def pc_memory_gb(size, bm=None, trace=None, dtype=None, mode=None, detail=False):
    """Modelled peak memory (GB, 1e9 B) of make_pc(x, size, ...) incl. assembly transients.
    detail=True returns a dict of parts.  Used by make_pc (refusal) and by run_gal.sh (python3 gal_pc.py memory).
    v93 (ZONE P6): a size with a Z token (or GAL_ZONE) -> _oseen_zone_memory (mode 'oseen' only)."""
    _zb, _zt = _zone_split(size)
    if _zt is not None:
        return _oseen_zone_memory(_zb, _zt, bm, dtype, mode, detail)
    E, p, M, K = _parse(size)
    nj = _nj(E, p)
    mode = mode or os.environ.get("GAL_PC_MODE", DEFAULT_MODE)
    trace = trace or os.environ.get("GAL_PC_TRACE", DEFAULT_TRACE)
    dtype = dtype or os.environ.get("GAL_PC_DTYPE", DEFAULT_DTYPE)
    if mode == "oseen" and bm is None and "GAL_PC_BM" not in os.environ:
        bm = OSEEN_DEFAULT_BM
    bm = _resolve_bm(bm, M, allow0=(mode == "oseen"))
    nm = 2 * M + 1
    import gal_fourier as gf
    L0 = gf.fixS_dim(K, M, -1)
    L = L0 * nj
    if mode == "timemean":
        n = nm * nj
        lu = (K + 1) * min(lu_nnz_model(nm, nj, bm), n * n) * 24
        d = dict(lu=lu, work=4 * (K + 1) * n * 16, assembly=(2 * bm + 1) * nm * nj * nj * 16 * 2)
    elif mode == "oseen":
        d = _oseen_memory(size, E, p, M, K, nj, bm, dtype)
    else:
        w = (2 * K + 1) * nj
        be = min(bm, M)                                         # folded (|m|) band: saturates at M
        bw = min(L - 1, (be + 1) * w - 1)
        nnz = min(L * w * (LU_FILL[0] + LU_FILL[1] * be), L * (3 * bw + 1), L * L)
        lu = nnz * BYTES[dtype]
        radial = min(nj, 2 * (p + 3) + 8)                       # nonzeros of a radial block row
        a_nnz = 0.6 * L * (2 * be + 1) * (2 * K + 1) * radial  # assembled A_pk (measured ratio <= 0.49)
        s = 2 * L0 if (trace == "full" and bm < 2 * M) else 0  # Woodbury rank (closure rows)
        wood = 8.0 * L * s + 8.0 * s * s * 2
        asm = (2 * bm + 1) * nm * nj * nj * 16 * 2 + 2 * (K + 1) * nm * nj * L0 * 0  # gal_jac.block dense tmp
        d = dict(lu=lu, A=a_nnz * 12 * 2, woodbury=wood, assembly=asm, work=6 * 8.0 * L)
    d = {k: v / 1e9 for k, v in d.items()}
    tot = sum(d.values())
    if detail:   # v90 (P6): nj = make_basis(spec).n = Core.n, INCLUDING the enrichment slots n_enr (ENRICH_SPEC §2)
        n_enr = int(getattr(_basis(E), "n_enr", 0) or 0)
        return dict(d, total=tot, L=L, nj=nj, n_enr=n_enr, bm=bm, mode=mode, dtype=dtype, trace=trace)
    return tot


# ======================================================================= ZONE (v93, P6; ZONE_SPEC §4)
ZONE_SLAB = 16              # m rows per assembly slab (ZONE_SPEC §4: <= 16 m at a time)
ZONE_REFINE = int(os.environ.get("GAL_PC_REFINE", "0"))   # f32 LU: refinement steps per solve (residual in f64 vs
                            # the complex64-stored B_eq).  Default 0: B_eq costs ~1.7 GB at production and the
                            # §4 budget (54 GB) has no room for it; GAL_PC_REFINE=1 turns it on (modelled).
ZONE_KRYLOV_RESTART = 40     # Fix A (A1): == gal_newton.ZONE_GMRES_RESTART
ZONE_DEFL_K = 2              # Fix A (A1): == gal_newton.ZONE_DEFL_K
ZONE_PARENT_GB = 2.0
# Fix A (A1): zone Woodbury is IMPLICIT by default -- Z = B^{-1} P U (N_k x r, 1.88 GB at production) is NOT stored;
# apply does y = w - B^{-1}(P U s), s = (I + V Z)^{-1} V w (one extra LU solve per k).  GAL_PC_ZWOOD=stored: old path.
ZONE_WOOD = os.environ.get("GAL_PC_ZWOOD", "implicit")
# final test (2026-10-02): an all-f32 zone PC is USELESS at k = 0 with the closure rows (tiny R=300 exact DtN: k = 0 solve
# rel err 1.2 vs f64, GMRES diverges; k >= 1: 5e-4).  Cause: the equilibrated k = 0 block without its low-rank closure part
# has a near-null m = 0 mode (B^-1 growth 1.6e10) and the Woodbury capacitance is cond ~6e11 -- beyond complex64.  Default
# under f32: k = 0 is factorised in complex128 (mixed precision), k >= 1 in complex64.  GAL_PC_K0_F64=0 restores all-f32.
ZONE_K0_F64 = os.environ.get("GAL_PC_K0_F64", "1") != "0"


def zone_krylov_bytes(n, restart, defl_k):
    """the ONE Krylov model (== gal_newton.krylov_bytes): 8 n (restart + 13 + 4 defl_k)."""
    return 8.0 * n * (restart + 13 + 4 * defl_k)


def _zone_split(size):
    """size -> (size without its Z token, (r_d, M_in) | None).  Uses gal_core's canonical string when it knows
    the zone (P2: env GAL_ZONE default for string specs); falls back to the raw string (pre-P2 gal_core)."""
    if not isinstance(size, str):
        return size, None
    s = size
    try:
        import gal_core as gc
        if hasattr(gc, "_env_zone") or ",Z" in s:
            s = gc.size_str(size)
    except Exception:                                   # noqa: BLE001 (pre-P2 gal_core: Z unknown)
        s = size
    toks = s.split(",")
    zt = [t for t in toks if re.fullmatch(r"Z[^,]*", t)]
    if not zt or zt[-1] in ("Z", "Z0"):
        return (",".join(t for t in toks if t not in zt) if zt else size), None
    r_d, M_in = zt[-1][1:].split(":")
    return ",".join(t for t in toks if t not in zt), (float(r_d), int(M_in))


def _zone_mod():
    try:
        import gal_zone
    except ImportError:                                 # staging: P1's copy
        sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "P1"))
        sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "zone_work", "P1"))
        import gal_zone
    return gal_zone


def zone_layout(size):
    """ZoneLayout of a Z size (None if off)."""
    base, zt = _zone_split(size)
    if zt is None:
        return None
    E, p, M, K = _parse(base)
    return _zone_mod().ZoneLayout(_basis(E), K, zt[0], zt[1], M)


ZONE_ANNZ = 30              # nnz per row of one (m, m') radial block of the assembled B_k (calibrated, tests P6)


def _oseen_zone_memory(base, zt, bm, dtype, mode, detail, restart=None, defl_k=None):
    """ZONE_SPEC §4 model (bytes -> GB).  Per k: compact N_k = sum_m n_m; LU fill nnz = sum_m n_m^2 (1.5 + 2 bm);
    f32 -> complex64 values (8 B) + int32 index; Woodbury Z (N_k x 87) in the LU dtype; slab assembly transient
    (ZONE_SLAB m rows x 3 diagonals x n^2 dense); work 8 N_k complex per k; f32 refinement keeps B_eq
    (complex64 csc, ZONE_ANNZ (2bm+1) nnz/row).  detail adds x_len, Krylov(restart+20 vectors of x_len f64)
    and the parent RSS allowance -> 'production' = total + krylov + parent."""
    mode = mode or os.environ.get("GAL_PC_MODE", DEFAULT_MODE)
    if mode != "oseen":
        raise ValueError(f"zone: gal_pc mode {mode!r} unsupported with a Z token (use mode='oseen', ZONE_SPEC §4)")
    dtype = dtype or os.environ.get("GAL_PC_DTYPE", DEFAULT_DTYPE)
    if bm is None and "GAL_PC_BM" not in os.environ:
        bm = OSEEN_DEFAULT_BM
    E, p, M, K = _parse(base)
    bm = _resolve_bm(bm, M, allow0=True)
    b = _basis(E)
    zl = _zone_mod().ZoneLayout(b, K, zt[0], zt[1], M)
    n, nm = b.n, 2 * M + 1
    nms = np.array([zl.n_m(m) for m in range(-M, M + 1)], float)
    Nk = float(nms.sum())
    cb = 8 if dtype == "f32" else 16
    fill = OSEEN_FILL[0] + OSEEN_FILL[1] * bm if bm else OSEEN_RADIAL_W * (p + 3) / n
    lu = (K + 1) * float(np.sum(nms ** 2)) * fill * (cb + 4) * 1.1
    if dtype == "f32" and ZONE_K0_F64:          # final test: k = 0 factor in complex128 (16 + 4 B per entry)
        lu = (K * (cb + 4) + (16 + 4)) * float(np.sum(nms ** 2)) * fill * 1.1
    if os.environ.get("GAL_PC_BLOCKTRI") == "1" and bm == 1:    # v97: dense block-tridiagonal LU, no fill, no index
        lu = (K * cb + 16 * (1 if (dtype == "f32" and ZONE_K0_F64) else 0) + (cb if not (dtype == "f32" and ZONE_K0_F64) else 0)) \
            * 3.0 * float(np.sum(nms ** 2))
    r = OSEEN_RANK(M)
    zw = (Nk * r * cb) if ZONE_WOOD == "stored" else nm * 3 * r * 16     # Z, or the (trace-row) P U
    wood = (K + 1) * (zw + r * r * 16 + nm * 3 * r * 16)
    asm = min(ZONE_SLAB, nm) * (2 * bm + 1) * n * n * 16 * 1.5
    work = 8 * (K + 1) * Nk * 16
    d = dict(lu=lu, woodbury=wood, assembly=asm, work=work)
    if dtype == "f32" and ZONE_REFINE:
        d["refine_B"] = (K + 1) * Nk * ZONE_ANNZ * (2 * bm + 1) * 12
    d = {k: v / 1e9 for k, v in d.items()}
    tot = sum(d.values())
    if not detail:
        return tot
    restart = restart or int(os.environ.get("GAL_GMRES_RESTART", ZONE_KRYLOV_RESTART))
    defl_k = ZONE_DEFL_K if defl_k is None else defl_k
    kry = zone_krylov_bytes(zl.x_len, restart, defl_k) / 1e9
    return dict(d, total=tot, L=zl.x_len - 1, nj=n, n_enr=0, bm=bm, mode="oseen", dtype=dtype, trace="full",
                N_k=int(Nk), n_out=zl.n_out, M_in=zl.M_in, M_out=M, r_d=zl.r_d, x_len=zl.x_len,
                krylov=kry, restart=restart, defl_k=defl_k, wood_mode=ZONE_WOOD, parent=ZONE_PARENT_GB, production=tot + kry + ZONE_PARENT_GB)


def memory_table(size, bms=(1, 2, 4, 8, 16, "full"), **kw):
    E, p, M, K = _parse(_zone_split(size)[0])
    rows = []
    osn = (kw.get("mode") or os.environ.get("GAL_PC_MODE", DEFAULT_MODE)) == "oseen"
    if osn and bms == (1, 2, 4, 8, 16, "full"):
        bms = (0, 1, 2)
    for b in bms:
        try:
            rows.append((_resolve_bm(b, M, allow0=osn), pc_memory_gb(size, bm=b, **kw)))
        except ValueError:
            pass
    return rows


# ======================================================================= packed maps
def _pack_maps(K, M):
    """U0 ((2K+1)(2M+1) x L0, complex): gf.unpack per trailing index;  pack = Pr0 Re + Pi0 Im (L0 x N0 real)."""
    import gal_fourier as gf
    L0 = gf.fixS_dim(K, M, -1)
    N0 = (2 * K + 1) * (2 * M + 1)
    rows, cols, vals = [], [], []
    for i in range(L0):
        e = np.zeros((L0, 1))
        e[i] = 1.0
        col = gf.unpack(e, K, M, -1).reshape(-1)
        nz = np.nonzero(col)[0]
        rows.append(nz); cols.append(np.full(len(nz), i)); vals.append(col[nz])
    U0 = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N0, L0))
    idx = (np.arange(N0) + 1.0).reshape(2 * K + 1, 2 * M + 1, 1)
    re = np.rint(gf.pack(idx + 0j, -1)[:, 0]).astype(int)          # q+1 where pack takes Re c_q
    im = np.rint(gf.pack(1j * idx, -1)[:, 0]).astype(int)          # q+1 where pack takes Im c_q
    def sel(t):
        r = np.nonzero(t)[0]
        return sp.csr_matrix((np.ones(len(r)), (r, t[r] - 1)), shape=(L0, N0))
    return U0, sel(re), sel(im)


def _slot_order(U0, K, M):
    """|m|, |k| of every packed slot i (for the m-major band ordering)."""
    nm = 2 * M + 1
    U = U0.tocsc()
    am, ak = np.zeros(U.shape[1], int), np.zeros(U.shape[1], int)
    for i in range(U.shape[1]):
        q = U.indices[U.indptr[i]]
        ak[i], am[i] = abs(q // nm - K), abs(q % nm - M)
    return am, ak


class _ProbeMemo:
    """Memoize gal_jac._probe_R (depends on (core, Omega) only; called by every gal_jac.block)."""
    def __enter__(self):
        self.orig = getattr(J, "_probe_R", None)
        if self.orig is not None:
            memo = {}
            def f(core, Om, _o=self.orig):
                key = (id(core), float(Om))
                if key not in memo:
                    memo[key] = _o(core, Om)
                return memo[key]
            J._probe_R = f
        return self

    def __exit__(self, *a):
        if self.orig is not None:
            J._probe_R = self.orig


# ======================================================================= the default PC
class PackedBandedPC:
    """See module doc.  P.apply(v) ~ J(x)^{-1} v on gal_newton's packed vectors [pack(c,-1).ravel(), Omega];
    P.refresh(x) rebuilds at a new iterate (same options).  P.report: options, sizes, nnz, timings."""

    def __init__(self, x, size, bm=None, trace=None, dtype=None, verbose=True):
        import gal_core as gc
        self.size = gc.size_str(size)
        E, p, M, K = _parse(self.size)
        self.bm = _resolve_bm(bm, M)
        self.trace = trace or os.environ.get("GAL_PC_TRACE", DEFAULT_TRACE)
        self.dtype = dtype or os.environ.get("GAL_PC_DTYPE", DEFAULT_DTYPE)
        self.verbose = verbose
        self.refresh(x)

    # -------------------------------------------------------------- assembly
    def _assemble(self, C, c, Om):
        K, M, n = C.K, C.M, C.n
        nm = 2 * M + 1
        bm = self.bm
        U0, Pr0, Pi0 = self._maps
        In = sp.identity(n, format="csr")
        Uf = sp.kron(U0, In, format="csr")
        L = U0.shape[1] * n
        A = sp.csr_matrix((L, L))
        Aoff = sp.csr_matrix((L, L))
        sl = nm * n
        full_tr = self.trace == "full" and bm < 2 * M and C.use_bc_rows
        ti = np.asarray(C.basis.trace_idx)
        with _ProbeMemo():
            for k in range(K + 1):
                Yk = None
                for kp in range(-K, K + 1):
                    B = J.block(C, c, Om, k, kp, bm)
                    Y = B @ Uf[(kp + K) * sl:(kp + K + 1) * sl]
                    Yk = Y if Yk is None else Yk + Y
                colsl = slice((k + K) * nm, (k + K + 1) * nm)
                Pr = sp.kron(Pr0[:, colsl], In, format="csr")
                Pi = sp.kron(Pi0[:, colsl], In, format="csr")
                A = A + Pr @ sp.csr_matrix(Yk.real) + Pi @ sp.csr_matrix(Yk.imag)
                if full_tr:     # closure rows: the |mo - mi| > bm part (block() keeps only the band)
                    Tc = J._trace_rows_c(C, Om, k, k, 2 * M)
                    r_, c_, v_ = [], [], []
                    for (mo, mi), T in Tc.items():
                        if abs(mo - mi) <= bm:
                            continue
                        tt, jj = np.nonzero(T)
                        r_.append(mo * n + ti[tt]); c_.append(mi * n + jj); v_.append(T[tt, jj])
                    if r_:
                        W = sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))),
                                          shape=(sl, sl))
                        Yw = W @ Uf[(k + K) * sl:(k + K + 1) * sl]
                        Aoff = Aoff + Pr @ sp.csr_matrix(Yw.real) + Pi @ sp.csr_matrix(Yw.imag)
        A.eliminate_zeros(); Aoff.eliminate_zeros()
        return A.tocsr(), Aoff.tocsr()

    # -------------------------------------------------------------- build
    def refresh(self, x):
        import gal_core as gc
        import gal_fourier as gf
        t0 = time.time()
        x = np.asarray(x, float)
        if self.size not in gc.PHASE_REF:              # no phase row yet: pin to this iterate
            gc.set_phase_ref(self.size, gc.unpack_x(x, self.size)[0])
        C = gc._core_for(self.size)
        c, Om = gc.unpack_x(x, self.size)
        K, M, n = C.K, C.M, C.n
        if getattr(self, "_maps", None) is None:
            self._maps = _pack_maps(K, M)
            am, ak = _slot_order(self._maps[0], K, M)
            L0 = len(am)
            key = np.lexsort((np.arange(L0), ak, am))           # slot order: |m|, then |k|
            self.perm = (key[:, None] * n + np.arange(n)[None, :]).ravel()
        A, Aoff = self._assemble(C, c, Om)
        t1 = time.time()
        L = A.shape[0]
        p = self.perm
        Ap = A[p][:, p].tocsr()
        # equilibration (exact: A^{-1} = Dc (Dr A Dc)^{-1} Dr)
        dr = 1.0 / np.maximum(abs(Ap).max(axis=1).toarray().ravel(), 1e-300)
        Ap = sp.diags(dr) @ Ap
        dc = 1.0 / np.maximum(abs(Ap).max(axis=0).toarray().ravel(), 1e-300)
        Ap = (Ap @ sp.diags(dc)).tocsc()
        self.dr, self.dc = dr, dc
        if self.dtype == "f32":
            Ap = Ap.astype(np.float32)
        self.lu = spla.splu(Ap, permc_spec="NATURAL", diag_pivot_thresh=1.0,
                            options=dict(SymmetricMode=False))
        nnz = self.lu.nnz if hasattr(self.lu, "nnz") else (self.lu.L.nnz + self.lu.U.nnz)
        del Ap
        # Woodbury for the off-band closure rows: A = A_b + E_R W
        self.wood = None
        if Aoff.nnz:
            Ao = Aoff[p][:, p].tocsr()
            R = np.nonzero(np.diff(Ao.indptr))[0]
            W = Ao[R]                                             # s x L
            Z = np.empty((L, len(R)))
            for s0 in range(0, len(R), 256):
                cols = R[s0:s0 + 256]
                E = np.zeros((L, len(cols)))
                E[cols, np.arange(len(cols))] = 1.0
                Z[:, s0:s0 + len(cols)] = self._solve_b(E)
            Cap = np.eye(len(R)) + W @ Z
            self.wood = (R, W, Z, sla.lu_factor(Cap))
        u, phi = J.border(x, self.size)
        self.phi = phi
        self.z = self._field(u)
        self.schur = float(phi @ self.z)
        if not abs(self.schur) > 1e-14 * np.linalg.norm(phi) * np.linalg.norm(self.z):
            raise ArithmeticError("gal_pc: bordered Schur complement phi.A^-1 u ~ 0 (phase ref unset / Omega "
                                  "column zero at a steady state?)")
        E_, p_, M_, K_ = _parse(self.size)
        self.report = dict(mode="coupled", size=self.size, bm=self.bm, trace=self.trace, dtype=self.dtype,
                           L=L, A_nnz=int(A.nnz), lu_nnz=int(nnz), woodbury_rank=0 if self.wood is None else
                           len(self.wood[0]), fill_per_Lw=nnz / (L * (2 * K + 1) * n),
                           model_gb=pc_memory_gb(self.size, self.bm, self.trace, self.dtype, "coupled"),
                           t_assemble=t1 - t0, t_total=time.time() - t0, standin=STANDIN)
        if self.verbose:
            r = self.report
            print(f"[gal_pc] coupled PC {self.size}: bm={self.bm} trace={self.trace} {self.dtype} L={L} "
                  f"LU nnz={nnz:.3g} (model {r['model_gb']:.3g} GB) woodbury={r['woodbury_rank']} "
                  f"build {r['t_total']:.0f}s", flush=True)
        return self

    # -------------------------------------------------------------- solves
    def _solve_b(self, b):
        """A_b^{-1} b in the permuted order (b (L,) or (L, r))."""
        sh = b.shape
        B = b.reshape(sh[0], -1) * self.dr[:, None]
        if self.dtype == "f32":
            Y = self.lu.solve(B.astype(np.float32)).astype(float)
        else:
            Y = self.lu.solve(np.ascontiguousarray(B))
        return (Y * self.dc[:, None]).reshape(sh)

    def _field(self, f):
        p = self.perm
        b = np.asarray(f, float)[p]
        y = self._solve_b(b)
        if self.wood is not None:
            R, W, Z, cf = self.wood
            y = y - Z @ sla.lu_solve(cf, W @ y)
        out = np.empty_like(y)
        out[p] = y
        return out

    def apply(self, v):
        v = np.asarray(v, float)
        y = self._field(v[:-1])
        w = (self.phi @ y - v[-1]) / self.schur
        return np.concatenate([y - self.z * w, [w]])

    solve = apply


# ======================================================================= mode 'oseen' (v24)
OSEEN_DEFAULT_BM = 1
OSEEN_ORDER = "NATURAL"     # per-k LU ordering (m-major); NATURAL => fill confined to the m band (predictable)


def _oseen_memory(size, E, p, M, K, nj, bm, dtype):
    """Bytes of OseenPC (dict of parts).  Per k: complex LU of N_k = (2M+1) nj unknowns, m-major NATURAL order:
    bm = 0 -> independent radial blocks, nnz <= nm * nj * min(nj, 2 w_r + 1) (w_r = radial half-bandwidth);
    bm >= 1 -> band of half-width (bm+1) nj - 1 fills densely: nnz = N_k nj (OSEEN_FILL[0] + OSEEN_FILL[1] bm)
    (calibrated, tests/test_pc.py::test_oseen_fill).  + Woodbury Z (N_k x r, r = closure rank) per k,
    + the gal_jac.block dense assembly transient (2bm+1) nm nj^2 complex."""
    nm = 2 * M + 1
    Nk = nm * nj
    cb = 8 if dtype == "f32" else 16
    if bm == 0:
        nnz = Nk * min(nj, OSEEN_RADIAL_W * (p + 3))
    else:
        nnz = min(Nk * nj * (OSEEN_FILL[0] + OSEEN_FILL[1] * bm), float(Nk) * Nk)
    lu = (K + 1) * nnz * (cb + 4) * 1.1                   # values + row indices, +10 %
    r = OSEEN_RANK(M)
    wood = (K + 1) * (Nk * r * 16 + r * r * 16 + nm * 3 * r * 16)
    asm = (2 * bm + 1) * nm * nj * nj * 16 * 1.5          # gal_jac.block dense (nm, n, n) per band diagonal
    return dict(lu=lu, woodbury=wood, assembly=asm, work=8 * (K + 1) * Nk * 16)


OSEEN_FILL = (1.5, 2.0)     # nnz/(N_k nj) = 1.5 + 2.0 bm; measured 3.37-3.70 (bm=1), 5.29-5.50 (bm=2)
OSEEN_RADIAL_W = 3          # bm = 0 (COLAMD per k): nnz/N_k = min(nj, 3 (p+3)); measured 0.89-0.98 nj (small E)


def OSEEN_RANK(M):
    """Woodbury rank per k: exact DtN (M >= 350) -> 86 (+1 drag); symbol mode (small M) -> off-band SVD rank <= 2M+1."""
    return 87 if M >= 350 else 2 * M + 2


def _closure_parts(C, Om, k, bm):
    """Split the r = R closure rows' c-part of harmonic k into (kept, band, low-rank).
      row A : kept = its m-diagonal part (row A is diagonal in m); the k = 0 drag bordering (U_D V_D^T,
              dense in m) -> low-rank (rank 1).
      row B : dtn 'exact': kept = the om_r part R*om_r (diagonal in m); low-rank = the -R X om part
              (X = L Ur^T, rank 86 at M = 603).  dtn 'symbol': kept = its |m-m'| <= bm band; low-rank = SVD
              of the off-band remainder (rtol 1e-13; <= 2M+1).
    Returns kept {(mo, mi): (nt, n)}, band = gal_jac._trace_rows_c(C, Om, k, k, bm) (what block(k,k,bm)
    already contains), and (rows, U, Vc): low-rank term on packed-complex rows `rows` (mo*n + ti[q]),
    U (len(rows), r), Vc csr (r, nm*n)."""
    import gal_core as gc
    bc = gc._bc
    M, n = C.M, C.n
    nm = 2 * M + 1
    ti = np.asarray(C.basis.trace_idx)
    if not J._is_galbc(C):
        raise NotImplementedError("gal_pc mode 'oseen' needs gal_bc closure rows")
    band = J._trace_rows_c(C, Om, k, k, bm)
    Omh = getattr(C, "Omega_current", None) if not J._rows_use_omega() else Om
    Omh = float(Om if Omh is None else Omh)
    b = C.basis
    cl = bc.closure_for(M, b.nodes[-1], 2.0 / C.nu)
    Ad, Bd = cl.dense_blocks(k, Omh)
    E = np.stack([b.eval(np.array([b.nodes[-1]]), d)[0] for d in range(4)], 0)      # (4, n)
    mm = np.arange(nm)
    inb = np.abs(mm[:, None] - mm[None, :]) <= bm
    if (cl.dtn == "exact" or (k == 0 and getattr(cl, "k0", "off") == "arb")) and \
            os.environ.get("GAL_PC_OSEEN_SPLIT", "local") == "local":      # 313: dense exact k = 0 row -> local split
        Bk = []
        for d in range(4):
            T = np.zeros((4, nm), complex); T[d] = 1.0
            _, b_ = bc.omega_from_psi(T, cl.R, M)
            Bk.append(cl.rows_from_omega(k, Omh, np.zeros((nm, nm), complex), np.diag(b_)).T.copy())
    else:
        Bk = [np.where(inb, B, 0) for B in Bd]
    Ak = [np.diag(np.diag(A)) for A in Ad]
    GAk = np.einsum("dab,dj->abj", np.array(Ak), E); GAk[M] = 0
    GBk = np.einsum("dab,dj->abj", np.array(Bk), E)
    kept = {}
    for mo in range(nm):
        for mi in range(max(0, mo - bm), min(nm, mo + bm + 1)):
            blk = np.zeros((len(ti), n), complex)
            blk[0], blk[1] = GAk[mo, mi], GBk[mo, mi]
            if np.any(blk):
                kept[(mo, mi)] = blk
    rows, Us, Vs = [], [], []
    Rd = np.hstack([Bd[d] - Bk[d] for d in range(4)])                                 # (nm, 4 nm)
    if np.any(Rd):
        u, s, vh = np.linalg.svd(Rd, full_matrices=False)
        r = int(np.sum(s > 1e-13 * s[0]))
        Us.append(u[:, :r] * s[:r])
        Vs.append(np.einsum("sdm,dj->smj", vh[:r].reshape(r, 4, nm), E).reshape(r, nm * n))
        rows.append(mm * n + ti[1])
    if k == 0:                                     # drag bordering (row A, dense in m, rank 1)
        Ud, Vd0 = bc.bordered_k0(C)
        u = Ud[:, ti[0]].copy(); u[M] = 0
        Us.append(u[:, None]); Vs.append(Vd0.reshape(1, nm * n)); rows.append(mm * n + ti[0])
    if not Us:
        return kept, band, None
    allrows = np.concatenate(rows)
    U = np.zeros((len(allrows), sum(x.shape[1] for x in Us)), complex)
    o_r = o_c = 0
    for x in Us:
        U[o_r:o_r + x.shape[0], o_c:o_c + x.shape[1]] = x
        o_r += x.shape[0]; o_c += x.shape[1]
    Vc = sp.csr_matrix(np.vstack(Vs))
    Vc.eliminate_zeros()
    return kept, band, (allrows, U, Vc)


class OseenPC:
    """mode 'oseen' (v24).  Per harmonic k = 0..K the complex linearisation about the TIME-MEAN flow
    (c_0 + base; Oseen-type ikOmega(-Delta) + U_mean.grad + nu Delta^2 in the Stokes pairing), Galerkin
    couplings |m - m'| <= bm (bm = 1 keeps the free-stream m <-> m+-1 advection -- indispensable, see
    module doc), r = R closure rows EXACT (m-local part in the factor + low-rank Woodbury, _closure_parts),
    equilibrated complex LU per k (m-major NATURAL order), k < 0 by conjugation, P_S + pack, exact 1x1 Schur
    for the Omega column / phase row.  Harmonic couplings k <-> k' dropped.  bm = 0 = candidate (a)."""

    def __init__(self, x, size, bm=OSEEN_DEFAULT_BM, dtype="f64", verbose=True, order=None):
        import gal_core as gc
        self.size = gc.size_str(size)
        self.bm, self.dtype, self.verbose = int(bm), dtype, verbose
        self.order = order or ("COLAMD" if self.bm == 0 else OSEEN_ORDER)
        self.refresh(x)

    def refresh(self, x):
        import gal_core as gc
        import gal_fourier as gf
        self.gc, self.gf = gc, gf
        t0 = time.time()
        x = np.asarray(x, float)
        if self.size not in gc.PHASE_REF:
            gc.set_phase_ref(self.size, gc.unpack_x(x, self.size)[0])
        C = self.C = gc._core_for(self.size)
        c, Om = gc.unpack_x(x, self.size)
        K, M, n = C.K, C.M, C.n
        nm = 2 * M + 1
        ti = np.asarray(C.basis.trace_idx)
        cdt = np.complex64 if self.dtype == "f32" else np.complex128
        self.zl = getattr(C, "zone", None)          # v93 (ZONE P6): compact active (m, j) per k; None = unchanged
        if self.zl is not None:
            self._zone_maps(C)
        self.close()                         # v61: shut down a previous worker pool (GAL_PC_PROCS) first
        self.fac, nnz, rank = [], 0, []
        _pv = os.environ.get("GAL_PC_PROCS", "").strip().lower()   # v61 flags, default OFF: 280_SPEEDUP_PC.md
        _tv = os.environ.get("GAL_PC_THREADS", os.environ.get("GAL_PC_PROCS_THREADS", "")).strip()
        procs = 2 if _pv == "auto" else int(_pv or 1)              # v90 (P6): auto -> gal_pc_par guard (<= cores)
        cache = os.environ.get("GAL_PC_CACHE", "")
        _par = procs > 1 or bool(cache) or (_tv not in ("", "0", "1"))
        # Fix A: gal_pc_par (workers / cache files) only knows the stored Woodbury Z -> stored on that path
        self._zwood = "stored" if _par else ZONE_WOOD
        if self.zl is not None and _par and ZONE_WOOD != "stored":
            print("gal_pc zone: GAL_PC_PROCS/CACHE/THREADS path stores the Woodbury Z "
                  "(GAL_PC_ZWOOD=stored memory model); the 55 GB budget assumes the sequential implicit path", file=sys.stderr)
        with _ProbeMemo():
            if _par:
                if _pv == "auto":
                    import gal_pc_par
                    procs = gal_pc_par.procs_request("auto")
                import gal_pc_par
                nnz, rank = gal_pc_par.build_oseen(self, C, c, Om, x, procs, cache, cdt)
            else:
                for k in range(K + 1):
                    f, nk, rk = self._build_k(C, c, Om, k, cdt)
                    nnz += nk
                    self.fac.append(f)
                    if rk is not None:
                        rank.append(rk)
        u, phi = J.border(x, self.size)
        if self.zl is not None:
            u, phi = self._zone_vec(u), self._zone_vec(phi)
        self.phi = phi
        self.z = self._field(u)
        self.schur = float(phi @ self.z)
        if not abs(self.schur) > 1e-14 * np.linalg.norm(phi) * np.linalg.norm(self.z):
            raise ArithmeticError("gal_pc(oseen): bordered Schur complement ~ 0")
        Nk = nm * n if self.zl is None else len(self._zidx)
        self.report = dict(mode="oseen", size=self.size, bm=self.bm, dtype=self.dtype, order=self.order, N_k=Nk,
                           lu_nnz=int(nnz), fill_per_unknown=nnz / ((K + 1) * Nk), woodbury_rank=rank,
                           model_gb=pc_memory_gb(self.size, self.bm, dtype=self.dtype, mode="oseen"),
                           t_total=time.time() - t0, standin=STANDIN)
        if self.verbose:
            print(f"[gal_pc] oseen PC {self.size}: bm={self.bm} {self.dtype} LU nnz={nnz:.3g} "
                  f"({self.report['fill_per_unknown']:.0f}/unknown) woodbury ranks {rank[:2]}.. "
                  f"build {self.report['t_total']:.0f}s", flush=True)
        return self

    def _build_k(self, C, c, Om, k, cdt, want_B=False):
        """Harmonic k: assemble, equilibrate, factor, Woodbury -> (f, nnz_k, woodbury rank or None).
        v61: body moved verbatim out of refresh (same operations, same order) so the sequential, the pooled
        (GAL_PC_PROCS) and the cached (GAL_PC_CACHE) paths share one code path."""
        if getattr(self, "zl", None) is not None:
            return self._build_k_zone(C, c, Om, k, np.complex128 if (k == 0 and ZONE_K0_F64) else cdt, want_B)
        with _ASM_LOCK:     # v90 (P6): assembly mutates core state (Omega_current, memos) -> serialised;
                            # splu/Woodbury below run concurrently under GAL_PC_THREADS (GIL released)
            n, nm = C.n, 2 * C.M + 1
            ti = np.asarray(C.basis.trace_idx)
            B = J.block(C, c, Om, k, k, self.bm).tocsr()
            lr = None
            if C.use_bc_rows:
                kept, band, lr = _closure_parts(C, Om, k, self.bm)
                r_, c_, v_ = [], [], []
                for key in set(kept) | set(band):
                    D = kept.get(key, 0) - band.get(key, 0)
                    if np.any(D):
                        tt, jj = np.nonzero(D)
                        r_.append(key[0] * n + ti[tt]); c_.append(key[1] * n + jj); v_.append(D[tt, jj])
                if r_:
                    B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))),
                                          shape=B.shape)
            dr = 1.0 / np.maximum(abs(B).max(axis=1).toarray().ravel(), 1e-300)
            B = sp.diags(dr) @ B
            dc = 1.0 / np.maximum(abs(B).max(axis=0).toarray().ravel(), 1e-300)
            B = (B @ sp.diags(dc)).tocsc().astype(cdt)
        lu = self._factor(B)
        if want_B:
            keep = B
        del B
        nnz_k = lu.L.nnz + lu.U.nnz
        f = dict(lu=lu, dr=dr, dc=dc, wood=None)
        if want_B:
            f["B"] = keep
        rk = None
        if lr is not None:
            rows, U, Vc = lr
            rk = U.shape[1]
            PU = np.zeros((nm * n, U.shape[1]), complex); PU[rows] = U
            Z = self._sb(f, PU)
            f["wood"] = (Z, Vc, sla.lu_factor(np.eye(U.shape[1]) + Vc @ Z))
        return f, nnz_k, rk

    def _factor(self, B):
        if os.environ.get("GAL_PC_BLOCKTRI") == "1" and self.bm == 1 and self.order == "NATURAL":   # v97
            import gal_btlu
            C = self.C; n, M = C.n, C.M
            if getattr(self, "zl", None) is not None:
                offs = [int(self._zpos[(m + M) * n + self.zl.idx(m)[0]]) for m in range(-M, M + 1)] + [B.shape[0]]
            else:
                offs = [m * n for m in range(2 * M + 2)]
            return gal_btlu.BlockTriLU(B, offs, dtype=B.dtype)
        return spla.splu(B, permc_spec=self.order, diag_pivot_thresh=1.0 if self.order == "NATURAL" else 0.1,
                         options=dict(SymmetricMode=False))

    def close(self):
        """v61: stop the GAL_PC_PROCS worker pool (no-op otherwise)."""
        pool = getattr(self, "pool", None)
        self.pool = None
        if pool is not None:
            pool.close()

    def _sb(self, f, b):
        lu = f["lu"]
        sh = b.shape
        B = (b.reshape(sh[0], -1) * f["dr"][:, None]).astype(lu.L.dtype)
        # Fix A2 (v92): NO column chunking -- SuperLU's multi-RHS gstrs blocks the RHS through BLAS, so a chunked solve
        # is not bitwise the full-block one (measured 2.9e-15 rel at 8,8,24,3, T=2).  Threads act across harmonics only.
        Y = lu.solve(np.ascontiguousarray(B)).astype(complex)
        return (Y * f["dc"][:, None]).reshape(sh)

    def _solve_k(self, k, b):
        if getattr(self, "zl", None) is not None:
            return self._solve_k_zone(k, b)
        f = self.fac[k]
        y = self._sb(f, b)
        if f["wood"] is not None:
            Z, Vc, cf = f["wood"]
            y = y - Z @ sla.lu_solve(cf, Vc @ y)
        return y

    def _field(self, fv):
        gf, C = self.gf, self.C
        K, M, n = C.K, C.M, C.n
        zl = getattr(self, "zl", None)
        if zl is not None:
            R = zl.unpack(np.asarray(fv, float))
        else:
            R = gf.unpack(np.asarray(fv, float).reshape(-1, n), K, M, -1)
        out = np.zeros_like(R)
        if getattr(self, "pool", None) is not None:            # v61 GAL_PC_PROCS: solves run in the workers
            ys = self.pool.solve({k: R[K + k].ravel() for k in range(K + 1)})
            for k in range(K + 1):
                out[K + k] = ys[k].reshape(2 * M + 1, n)
        else:
            for k in range(K + 1):
                out[K + k] = self._solve_k(k, R[K + k].ravel()).reshape(2 * M + 1, n)
        out[:K] = np.conj(out[K + 1:][::-1, ::-1])
        out = gf.P_S(gf.make_real(out), -1)
        if zl is not None:
            return zl.pack(out).real.ravel()
        return gf.pack(out, -1).real.ravel()

    def apply(self, v):
        v = np.asarray(v, float)
        y = self._field(v[:-1])
        w = (self.phi @ y - v[-1]) / self.schur
        return np.concatenate([y - self.z * w, [w]])

    solve = apply

    # ------------------------------------------------------------------ v93 ZONE (P6, ZONE_SPEC §4)
    def _zone_maps(self, C):
        """compact per-k index: active (m, j), m-major NATURAL order, j ascending (ZoneLayout.act)."""
        act = np.asarray(self.zl.act, bool)
        nm, n = 2 * C.M + 1, C.n
        if act.shape != (nm, n):
            raise ValueError(f"zone: act {act.shape} != ({nm}, {n})")
        self._zidx = np.flatnonzero(act.ravel())
        self._zpos = np.full(nm * n, -1, np.int64)
        self._zpos[self._zidx] = np.arange(len(self._zidx))
        ti = np.asarray(C.basis.trace_idx)
        if not act[:, ti].all():
            raise AssertionError("zone: trace dofs at R must be active for every |m| <= M_out (ZONE_SPEC §5)")

    def _zone_vec(self, u):
        """a bordering vector from gal_jac.border -> the zone-packed layout (accepts the zone length as is, or a
        single-zone-M_out packed vector, whose inactive entries are dropped)."""
        zl, C = self.zl, self.C
        u = np.asarray(u, float)
        if len(u) == zl.L:
            return u
        Rf = self.gf.unpack(u.reshape(-1, C.n), C.K, C.M, -1)
        return zl.pack(Rf).real

    def _assemble_zone(self, C, c, Om, k):
        """B_k restricted to the active set, streamed per m-slab (<= ZONE_SLAB m rows): never the dense
        (nm, n, n) block.  Uses gal_jac.block(..., compact=True) (P5: {(m, dm): (n_m, n_{m+dm})}, m signed);
        falls back to the dense-row restriction of block(k, k, bm) when gal_jac has no compact mode."""
        n, M = C.n, C.M
        nm = 2 * M + 1
        idx, pos = self._zidx, self._zpos
        Nk = len(idx)
        try:
            blocks = J.block(C, c, Om, k, k, self.bm, compact=True)
        except TypeError:
            blocks = None
        slabs = []
        if blocks is not None:
            bym = {}
            for (m, dm), A in blocks.items():
                bym.setdefault(int(m), []).append((int(dm), A))
            for m0 in range(-M, M + 1, ZONE_SLAB):
                ms = range(m0, min(M, m0 + ZONE_SLAB - 1) + 1)
                r0 = pos[(m0 + M) * n + self.zl.idx(m0)[0]]
                r_, c_, v_ = [], [], []
                for m in ms:
                    ri = pos[(m + M) * n + self.zl.idx(m)]
                    for dm, A in bym.pop(m, ()):
                        A = sp.coo_matrix(A)
                        ci = pos[(m + dm + M) * n + self.zl.idx(m + dm)]
                        r_.append(ri[A.row] - r0); c_.append(ci[A.col]); v_.append(A.data)
                hi = pos[(ms[-1] + M) * n + self.zl.idx(ms[-1])[-1]] + 1
                if r_:
                    slabs.append(sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))),
                                               shape=(hi - r0, Nk), dtype=complex))
                else:
                    slabs.append(sp.csr_matrix((hi - r0, Nk), dtype=complex))
            del blocks, bym
        else:
            Bf = J.block(C, c, Om, k, k, self.bm).tocsr()
            for m0 in range(0, nm, ZONE_SLAB):
                rows = idx[(idx >= m0 * n) & (idx < min(nm, m0 + ZONE_SLAB) * n)]
                slabs.append(Bf[rows][:, idx])
            del Bf
        B = sp.vstack(slabs, format="csr")
        assert B.shape == (Nk, Nk)
        return B

    def _build_k_zone_dense(self, C, c, Om, k, cdt):
        """v97 (GAL_PC_BLOCKTRI=1, bm=1): compact dense blocks -> closure corrections -> block equilibration ->
        BlockTriLU, with no CSR matrix and input blocks freed as consumed (peak ~ LU storage + one m-slab)."""
        import gal_btlu
        n, M = C.n, C.M
        ti = np.asarray(C.basis.trace_idx)
        zl = self.zl
        loc = {}                                         # m -> {global j: local position}
        def lidx(m):
            if m not in loc:
                ix = zl.idx(m); loc[m] = (ix, {int(j): t for t, j in enumerate(ix)})
            return loc[m]
        with _ASM_LOCK:
            blocks = J.block(C, c, Om, k, k, self.bm, compact=True)
            B = {}
            for (m, dm), A in blocks.items():
                B[(int(m), int(dm))] = np.array(A, complex)
            del blocks
            lr = None
            if C.use_bc_rows:
                kept, band, lr = _closure_parts(C, Om, k, self.bm)
                for key in set(kept) | set(band):
                    D = kept.get(key, 0) - band.get(key, 0)
                    if not np.any(D):
                        continue
                    mo, mi = key[0] - M, key[1] - M
                    if abs(mi - mo) > 1:
                        raise AssertionError("closure kept-band term outside |dm| <= 1")
                    rix, rmap = lidx(mo); cix, cmap = lidx(mi)
                    blk = B.setdefault((mo, mi - mo), np.zeros((len(rix), len(cix)), complex))
                    tt, jj = np.nonzero(D)
                    for a, b_ in zip(tt, jj):
                        if int(jj[0] * 0 + b_) in cmap:
                            blk[rmap[int(ti[a])], cmap[int(b_)]] += D[a, b_]
            ms = list(range(-M, M + 1))
            rmax = {m: np.zeros(len(lidx(m)[0])) for m in ms}
            for (m, dm), A in B.items():
                rmax[m] = np.maximum(rmax[m], np.abs(A).max(axis=1))
            dr = {m: 1.0 / np.maximum(rmax[m], 1e-300) for m in ms}
            cmax = {m: np.zeros(len(lidx(m)[0])) for m in ms}
            for (m, dm), A in B.items():
                cmax[m + dm] = np.maximum(cmax[m + dm], (np.abs(A) * dr[m][:, None]).max(axis=0))
            dc = {m: 1.0 / np.maximum(cmax[m], 1e-300) for m in ms}
            for (m, dm), A in B.items():
                A *= dr[m][:, None]; A *= dc[m + dm][None, :]
        lu = gal_btlu.BlockTriLU.from_blocks(B, ms, [len(lidx(m)[0]) for m in ms], dtype=cdt)
        del B
        drv = np.concatenate([dr[m] for m in ms]); dcv = np.concatenate([dc[m] for m in ms])
        f = dict(lu=lu, dr=drv, dc=dcv, wood=None)
        nnz_k = lu.L.nnz + lu.U.nnz
        rk = None
        pos, idx = self._zpos, self._zidx
        Nk = len(idx)
        if lr is not None:
            rows, U, Vc = lr
            rk = U.shape[1]
            rr = pos[rows]
            assert (rr >= 0).all()
            PU = np.zeros((Nk, U.shape[1]), complex); PU[rr] = U
            Vz = sp.csr_matrix(Vc)[:, idx].tocsr()
            Z = self._sb(f, PU)
            cf = sla.lu_factor(np.eye(rk) + Vz @ Z)
            del Z
            f["iwood"] = (rr, np.ascontiguousarray(U), Vz, cf)
        return f, nnz_k, rk

    def _build_k_zone(self, C, c, Om, k, cdt, want_B=False):
        if os.environ.get("GAL_PC_BLOCKTRI") == "1" and os.environ.get("GAL_PC_DENSEBUILD", "1") == "1" \
                and self.bm == 1 and self.order == "NATURAL" and not want_B:
            return self._build_k_zone_dense(C, c, Om, k, cdt)
        """zone analogue of _build_k on the compact active set (ZONE_SPEC §4): slab assembly, closure rows
        (kept/band corrections and the low-rank Woodbury) restricted to active columns, equilibration, LU in
        cdt; f32: Woodbury Z stored complex64 and B_eq kept (complex64) for one f64 refinement step per solve."""
        with _ASM_LOCK:
            n = C.n
            ti = np.asarray(C.basis.trace_idx)
            pos, idx = self._zpos, self._zidx
            Nk = len(idx)
            B = self._assemble_zone(C, c, Om, k)
            lr = None
            if C.use_bc_rows:
                kept, band, lr = _closure_parts(C, Om, k, self.bm)
                r_, c_, v_ = [], [], []
                for key in set(kept) | set(band):
                    D = kept.get(key, 0) - band.get(key, 0)
                    if np.any(D):
                        tt, jj = np.nonzero(D)
                        rr, cc = pos[key[0] * n + ti[tt]], pos[key[1] * n + jj]
                        assert (rr >= 0).all()
                        ok = cc >= 0                     # inactive columns multiply zero inputs: dropped
                        r_.append(rr[ok]); c_.append(cc[ok]); v_.append(D[tt, jj][ok])
                if r_:
                    B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))),
                                          shape=B.shape)
            dr = 1.0 / np.maximum(abs(B).max(axis=1).toarray().ravel(), 1e-300)
            B = sp.diags(dr) @ B
            dc = 1.0 / np.maximum(abs(B).max(axis=0).toarray().ravel(), 1e-300)
            B = (B @ sp.diags(dc)).tocsc().astype(cdt)
        lu = self._factor(B)
        refine = cdt == np.complex64 and ZONE_REFINE > 0
        f = dict(lu=lu, dr=dr, dc=dc, wood=None)
        if refine:
            f["Beq"] = B
        if want_B:
            f["B"] = B
        del B
        nnz_k = lu.L.nnz + lu.U.nnz
        rk = None
        if lr is not None:
            rows, U, Vc = lr
            rk = U.shape[1]
            rr = pos[rows]
            assert (rr >= 0).all()
            PU = np.zeros((Nk, U.shape[1]), complex); PU[rr] = U
            Vz = sp.csr_matrix(Vc)[:, idx].tocsr()
            Z = self._sb_refined(f, PU) if refine else self._sb(f, PU)
            cf = sla.lu_factor(np.eye(rk) + Vz @ Z)
            if getattr(self, "_zwood", ZONE_WOOD) == "stored":
                f["wood"] = (Z.astype(cdt) if cdt == np.complex64 else Z, Vz, cf)
            else:                        # implicit: keep only the trace-row P U (rows rr), never Z
                del Z
                f["wood"] = None
                f["iwood"] = (rr, np.ascontiguousarray(U), Vz, cf)
        return f, nnz_k, rk

    def _sb_refined(self, f, b):
        lu, Beq = f["lu"], f["Beq"]
        sh = b.shape
        g = b.reshape(sh[0], -1) * f["dr"][:, None]
        w = lu.solve(np.ascontiguousarray(g.astype(lu.L.dtype))).astype(complex)
        for _ in range(ZONE_REFINE):
            r = g - Beq @ w
            w = w + lu.solve(np.ascontiguousarray(r.astype(lu.L.dtype))).astype(complex)
        return (w * f["dc"][:, None]).reshape(sh)

    def _solve_k_zone(self, k, b):
        """b: the full (2M_out+1) n harmonic-k vector (inactive entries ignored) -> full y (zeros inactive)."""
        f = self.fac[k]
        bc = np.asarray(b)[self._zidx]
        y = self._sb_refined(f, bc) if f.get("Beq") is not None else self._sb(f, bc)
        if f["wood"] is not None:
            Z, Vc, cf = f["wood"]
            y = y - Z @ sla.lu_solve(cf, Vc @ y)
        elif f.get("iwood") is not None:            # Fix A: implicit Woodbury, y = w - B^{-1} (P U s)
            rr, U, Vc, cf = f["iwood"]
            g = np.zeros(len(bc), complex); g[rr] = U @ sla.lu_solve(cf, Vc @ y)
            y = y - (self._sb_refined(f, g) if f.get("Beq") is not None else self._sb(f, g))
        out = np.zeros(len(self._zpos), complex)
        out[self._zidx] = y
        return out


# ======================================================================= make_pc (gal_newton hook)
def make_pc(x, size, memcap_gb=None, memcap=None, bm=None, trace=None, dtype=None, mode=None, **kw):
    """gal_newton hook.  Returns P with .apply(v) ~ J(x)^{-1} v and .refresh(x).
    memcap_gb (else memcap in bytes, else env GAL_PC_MEMCAP_GB / GAL_PC_CAP_GB, else 35): the PC budget.
    Options (else env GAL_PC_BM / GAL_PC_TRACE / GAL_PC_DTYPE / GAL_PC_MODE, else module defaults):
      bm     angular band |m-m'| <= bm of the kept Galerkin couplings (int >= 1 or 'full' = exact J^{-1})
      trace  'full' (closure rows exact, Woodbury) | 'band'
      dtype  'f64' | 'f32'
      mode   'coupled' (default) | 'timemean' (legacy per-k time-mean PC; kc=, see PackedPC)
             | 'oseen' (v24 OseenPC: per-k time-mean, |m-m'| <= bm (default 1, 0 allowed), exact closure)
    Raises GalPCMemoryError BEFORE any assembly if pc_memory_gb(...) > cap; the message lists the modelled
    GB for other bands.  NO automatic lowering of bm and NO identity fallback."""
    import gal_core as gc
    size = gc.size_str(size)
    if memcap_gb is None:
        if memcap is not None:
            memcap_gb = memcap / 1e9
        else:
            memcap_gb = float(os.environ.get("GAL_PC_MEMCAP_GB", os.environ.get("GAL_PC_CAP_GB",
                                                                                  DEFAULT_MEMCAP_GB)))
    if mode is None and "GAL_PC_MODE" not in os.environ and _zone_split(size)[1] is not None:
        mode = "oseen"                         # v93 integration: the zone PC exists only in Oseen mode (ZONE_SPEC sec.4)
    mode = mode or os.environ.get("GAL_PC_MODE", DEFAULT_MODE)
    E, p, M, K = _parse(size)
    if mode == "oseen" and bm is None and "GAL_PC_BM" not in os.environ:
        bm = OSEEN_DEFAULT_BM
    bmr = _resolve_bm(bm, M, allow0=(mode == "oseen"))
    need = pc_memory_gb(size, bmr, trace, dtype, mode)
    if need > memcap_gb and not (os.environ.get("GAL_PC_MMAP") and os.environ.get("GAL_PC_TRUST_MMAP") == "1"):   # 506: factors file-backed
        tab = ", ".join(f"bm={b}: {g:.3g}" for b, g in memory_table(size, trace=trace, dtype=dtype, mode=mode))
        raise GalPCMemoryError(
            f"gal_pc: preconditioner '{mode}' at size {size} (bm={bmr}, trace={trace or DEFAULT_TRACE}, "
            f"dtype={dtype or DEFAULT_DTYPE}) needs ~{need:.3g} GB > cap {memcap_gb:.3g} GB.  Modelled GB "
            f"[{tab}].  No smaller configuration is substituted automatically: choose bm/dtype/size "
            f"explicitly (GAL_PC_BM, GAL_PC_DTYPE) or raise the cap.")
    if mode == "timemean":
        kc = kw.pop("kc", int(os.environ.get("GAL_PC_KC", "0")))
        return PackedPC(x, size, bm=bmr, cap_bytes=memcap_gb * 1e9, kc=kc)
    if mode == "oseen":
        return OseenPC(x, size, bm=bmr, dtype=dtype or os.environ.get("GAL_PC_DTYPE", DEFAULT_DTYPE),
                       verbose=kw.get("verbose", True))
    if mode != "coupled":
        raise ValueError(f"gal_pc: unknown mode {mode!r}")
    return PackedBandedPC(x, size, bm=bmr, trace=trace, dtype=dtype, verbose=kw.get("verbose", True))


# ======================================================================= LEGACY (v22) time-mean PC
# Kept for comparison (mode='timemean') and the State-layout tests.  Blocks come from gal_jac.
BYTES_PER_NNZ = 16 + 4 + 4


def lu_nnz_bound(n, nj, bm):
    bw = min(n - 1, nj * (bm + 1) - 1)
    return n * (3 * bw + 1)


def lu_nnz_model(nm, nj, bm):
    """Calibrated LU nnz of one complex time-mean block (NATURAL, m-major): n*nj*(0.85 | 1.2+1.8 bm)."""
    return nm * nj * nj * (0.85 if bm == 0 else 1.2 + 1.8 * bm)


def band_truncate(A, nj, bm):
    if bm is None:
        return A.tocsc()
    A = A.tocoo()
    keep = np.abs(A.row // nj - A.col // nj) <= bm
    return sp.csc_matrix((A.data[keep], (A.row[keep], A.col[keep])), shape=A.shape)


class GalPC:
    """Time-mean block PC on the gal_jac State layout (complex, k >= 0; tests)."""

    def __init__(self, state, bm=1, cap_bytes=40e9, bordered=True, kskip=-1):
        self.bm, self.cap, self.bordered, self.kskip = bm, cap_bytes, bordered, kskip
        self.refresh(state)

    def refresh(self, state):
        self.st = st = state
        nk, nm, nj = st.nk, st.nm, st.nj
        n = nm * nj
        self.n, self.nk = n, nk
        need = nk * lu_nnz_bound(n, nj, self.bm if self.bm is not None else nm) * BYTES_PER_NNZ
        if need > self.cap:
            raise GalPCMemoryError(f"GalPC: bound {need/1e9:.3g} GB > cap {self.cap/1e9:.3g} GB")
        self.lus = {}
        nnz = 0
        for k in range(self.kskip + 1, nk):
            A = band_truncate(J.time_mean_block(st, k), nj, self.bm)
            lu = spla.splu(A, permc_spec="NATURAL", diag_pivot_thresh=1.0)
            self.lus[k] = lu
            nnz += lu.L.nnz + lu.U.nnz
        self.report = dict(bm=self.bm, lu_nnz=nnz, lu_bytes=nnz * BYTES_PER_NNZ, standin=STANDIN)
        if self.bordered:
            b, p = J.border(st)
            self.z = self._solveA(b)
            self.p = p
            self.schur = p @ self.z
            if abs(self.schur) < 1e-14 * np.linalg.norm(p) * np.linalg.norm(self.z):
                raise ArithmeticError("bordered Schur complement singular")
        return self

    def _solveA(self, r):
        r = r.reshape(self.nk, self.n)
        y = np.zeros_like(r, dtype=complex)
        for k, lu in self.lus.items():
            y[k] = lu.solve(r[k].astype(complex))
        return y.ravel()

    def solve(self, v):
        if not self.bordered:
            return self._solveA(v)
        y = self._solveA(v[:-1])
        w = (self.p @ y - v[-1]) / self.schur
        return np.concatenate([y - self.z * w, [w]])

    def as_linear_operator(self):
        N = self.nk * self.n + (1 if self.bordered else 0)
        return spla.LinearOperator((N, N), matvec=self.solve, dtype=complex)


class PackedPC:
    """LEGACY time-mean PC on the packed layout (mode='timemean'): per k = 0..K the complex time-mean block
    (gal_jac.block(k,k) about c_0 + base, m-band bm INCLUDING the closure rows), k<0 by conjugation, P_S,
    pack; |k| <= kc solved coupled (k = -kc..kc, exact blocks); bordered 1x1 Schur."""

    def __init__(self, x, size, bm=1, cap_bytes=40e9, kc=0):
        self.size, self.kc, self.bm, self.cap = size, kc, bm, cap_bytes
        self.refresh(x)

    def refresh(self, x):
        import gal_core as gc
        import gal_fourier as gf
        self.gc, self.gf = gc, gf
        if gc.size_str(self.size) not in gc.PHASE_REF:
            gc.set_phase_ref(self.size, gc.unpack_x(np.asarray(x, float), self.size)[0])
        st = J.State.from_x(np.asarray(x, float), self.size)
        self.C = C = st.core
        kc = min(self.kc, C.K)
        nm, nj = st.nm, st.nj
        with _ProbeMemo():
            self.pc = GalPC(st, bm=self.bm, cap_bytes=self.cap, bordered=False, kskip=kc if kc > 0 else -1)
            self.report = dict(self.pc.report, kc=kc, mode="timemean")
            if kc > 0:
                ks = range(-kc, kc + 1)
                Cb = sp.bmat([[band_truncate(J.block(C, st.c_full, st.Omega, k, kp, self.bm), nj, self.bm)
                               for kp in ks] for k in ks], format="csc")
                kk, mm, jj = np.meshgrid(np.arange(2 * kc + 1), np.arange(nm), np.arange(nj), indexing="ij")
                self.cperm = np.argsort((mm * (2 * kc + 1) + kk) * nj + jj, axis=None, kind="stable")
                self.clu = spla.splu(Cb[self.cperm][:, self.cperm].tocsc(), permc_spec="NATURAL",
                                     diag_pivot_thresh=1.0)
        self.kcu = kc
        u, phi = J.border(np.asarray(x, float), self.size)
        self.phi = phi
        self.z = self._field(u)
        self.schur = float(phi @ self.z)
        if not abs(self.schur) > 1e-14 * np.linalg.norm(phi) * np.linalg.norm(self.z):
            raise ArithmeticError("PackedPC: bordered Schur complement ~ 0")
        return self

    def _field(self, f):
        gf, C = self.gf, self.C
        K, M, n = C.K, C.M, C.n
        R = gf.unpack(np.asarray(f, float).reshape(-1, n), K, M, -1)
        y = self.pc._solveA(R[K:].ravel()).reshape(K + 1, 2 * M + 1, n)
        out = np.zeros_like(R)
        out[K:] = y
        out[:K] = np.conj(y[1:][::-1, ::-1])
        kc = self.kcu
        if kc > 0:
            rc = R[K - kc:K + kc + 1].ravel().astype(complex)
            yc = np.empty_like(rc)
            yc[self.cperm] = self.clu.solve(rc[self.cperm])
            out[K - kc:K + kc + 1] = yc.reshape(2 * kc + 1, 2 * M + 1, n)
        out = gf.P_S(gf.make_real(out), -1)
        return gf.pack(out, -1).real.ravel()

    def apply(self, v):
        f, g = v[:-1], v[-1]
        y = self._field(f)
        w = (self.phi @ y - g) / self.schur
        return np.concatenate([y - self.z * w, [w]])

    solve = apply


# ======================================================================= CLI
def _main(argv):
    """python3 gal_pc.py memory E,p,M,K [bm|full] [--cap GB] [--dtype f32] [--mode timemean]
    prints 'GB' on the first line (for run_gal.sh), then the table; exit 0 if <= cap, 4 otherwise."""
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["memory"])
    ap.add_argument("size")
    ap.add_argument("bm", nargs="?", default=None)
    ap.add_argument("--cap", type=float, default=None)
    ap.add_argument("--dtype", default=None)
    ap.add_argument("--trace", default=None)
    ap.add_argument("--mode", default=None)
    ap.add_argument("--restart", type=int, default=None, help="zone: GMRES restart for the Krylov term (default 40)")
    ap.add_argument("--defl", type=int, default=None, help="zone: deflation k for the Krylov term (default 2)")
    a = ap.parse_args(argv)
    cap = a.cap if a.cap is not None else float(os.environ.get("GAL_PC_MEMCAP_GB", os.environ.get(
        "GAL_PC_CAP_GB", DEFAULT_MEMCAP_GB)))
    d = pc_memory_gb(a.size, a.bm, a.trace, a.dtype, a.mode, detail=True)
    print("%.3f" % d["total"])
    print("  parts: " + ", ".join(f"{k}={v:.3g}" for k, v in d.items() if isinstance(v, float) and k != "total"),
          f"L={d['L']} nj={d['nj']} bm={d['bm']} mode={d['mode']} dtype={d['dtype']} trace={d['trace']}")
    print("  table: " + ", ".join(f"bm={b}: {g:.3g} GB" for b, g in memory_table(
        a.size, trace=a.trace, dtype=a.dtype, mode=a.mode)))
    if "production" in d:      # v93 ZONE (P6): PC + Krylov(restart+20) + parent RSS vs the cap
        if a.restart or a.defl is not None:
            d = _oseen_zone_memory(*_zone_split(a.size), d["bm"], d["dtype"], "oseen", True, restart=a.restart,
                                   defl_k=a.defl)
        print(f"  zone: r_d={d['r_d']} M_in={d['M_in']} M_out={d['M_out']} n_out={d['n_out']} N_k={d['N_k']} "
              f"x_len={d['x_len']}")
        print(f"  production: pc {d['total']:.2f} + krylov(restart {d['restart']}, defl {d['defl_k']}) {d['krylov']:.2f} + parent "
              f"{d['parent']:.1f} = {d['production']:.2f} GB (cap {cap:.3g}, wood {d['wood_mode']})")
        return 0 if d["production"] <= cap else 4
    return 0 if d["total"] <= cap else 4


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.exit(_main(sys.argv[1:]))
