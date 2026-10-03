"""gal_pcmf -- multilevel / Schwarz INNER solver for the per-k Oseen blocks of gal_pc mode 'oseen' (round v27 (b)).

gal_pc 'oseen' (bm = 1) factorises, per harmonic k, the time-mean Oseen operator
    B_k = [ gal_jac.block(k, k, bm=1)  +  exact r = R closure rows (m-local part) ]  +  low-rank DtN (Woodbury)
by a banded LU in m-major order: 5.3 TB at doc80,603,25.  This module replaces the LU by an ITERATIVE per-k solve
whose preconditioner never forms the m-coupled 2-D factor:

  * ElemRingSchwarz ('ring'): one block per radial ELEMENT e = { all radial dofs supported on e } x { all m },
    i.e. an annulus [r_e, r_e+1] x full circle.  Inside the block the m <-> m+-1 free-stream advection is kept
    EXACTLY (block-tridiagonal in m with (p_e+1)^2 radial blocks -> band LU of half-width ~ 2(p_e+1)); between
    elements: symmetric multiplicative Schwarz (sweep r outward, then inward), overlapping through the shared
    C^2 vertex dofs.  This is the "block-tridiagonal-in-m line solve" of the task, with the radial element as
    the line.  Memory: sum_e nm (p_e+1)(3(p_e+1)) complex = O(N_k p), and O(nm p_max^2) if factors are rebuilt
    per sweep (not stored) -- see mf_memory_gb.
  * optional m-coarse correction ('ring+mc'): exact solve of B_k restricted to |m| <= Mc (Galerkin coarse
    space in m, all radii), multiplicative before/after the sweep (two-level geometric MG in m).
  * inner Krylov: right-preconditioned GMRES on the FULL B_k (incl. the low-rank DtN part, applied as operator),
    to `inner_tol`; outer = OseenPC structure (k < 0 by conjugation, P_S, pack, 1x1 Omega/phase Schur).
    Because the inner solve is inexact the outer Krylov must be FLEXIBLE: `fgmres` here (or inner_tol small).

At demo sizes B_k is ASSEMBLED (gal_jac.block) as a stand-in for the matrix-free action (sum-factorised
quadrature: memory = mean-field modes |d| <= 1 at quadrature points + basis tables, O(n_q + N_k)); the
iteration counts are algebraic and do not depend on how B_k v is evaluated.  Do NOT import this into gal_pc.

CLI:  python3 gal_pcmf.py memory SIZE        (model table)
      python3 gal_pcmf.py demo SIZE X.npz [--ks 0,1,2] [--variant ring|ring+mc|bjm] [--mc 8] [--sweeps 1]
"""
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import gal_pc  # noqa: E402  (read-only use of _closure_parts, _ProbeMemo, J)

J = gal_pc.J


# ============================================================ per-k operator (same B_k as gal_pc.OseenPC)
class OseenK:
    """B_k of gal_pc.OseenPC for one harmonic k >= 0: sparse part S (block(k,k,bm) with the closure rows
    replaced by the m-local 'kept' part) + low-rank closure remainder P U Vc.  matvec(v) = B_k v exactly as
    OseenPC's per-k factor+Woodbury inverts it (checked in tests/test_pcmf.py against an splu of S + Woodbury)."""

    def __init__(self, C, c, Om, k, bm=1):
        n, M = C.n, C.M
        nm = 2 * M + 1
        self.n, self.M, self.nm, self.k, self.bm = n, M, nm, k, bm
        ti = np.asarray(C.basis.trace_idx)
        B = J.block(C, c, Om, k, k, bm).tocsr()
        self.lr = None
        if C.use_bc_rows:
            kept, band, lr = gal_pc._closure_parts(C, Om, k, bm)
            r_, c_, v_ = [], [], []
            for key in set(kept) | set(band):
                D = kept.get(key, 0) - band.get(key, 0)
                if np.any(D):
                    tt, jj = np.nonzero(D)
                    r_.append(key[0] * n + ti[tt]); c_.append(key[1] * n + jj); v_.append(D[tt, jj])
            if r_:
                B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))), shape=B.shape)
            if lr is not None:
                rows, U, Vc = lr
                PU = np.zeros((nm * n, U.shape[1]), complex); PU[rows] = U
                self.lr = (sp.csr_matrix(PU), sp.csr_matrix(Vc))
        # row equilibration (same as OseenPC; harmless for the iteration, helps the block LUs)
        self.dr = 1.0 / np.maximum(abs(B).max(axis=1).toarray().ravel(), 1e-300)
        self.S = (sp.diags(self.dr) @ B).tocsr()
        if self.lr is not None:
            self.lr = (sp.diags(self.dr) @ self.lr[0], self.lr[1])
        self.N = nm * n

    def matvec(self, v):
        y = self.S @ v
        if self.lr is not None:
            y = y + self.lr[0] @ (self.lr[1] @ v)
        return y

    def rhs(self, b):
        """scale an unscaled right-hand side to the equilibrated rows."""
        return self.dr * b


def element_dofs(basis):
    """dofs supported on each radial element (vertex dofs shared by the two neighbours -> overlap).
    v90 (P6): enrichment slots j = basis.enrich_idx[(e, n)] (supported on element e only) join element e."""
    out = [set(j for j, _ in basis._pieces[e]) for e in range(len(basis.elems))]
    for (e, _n), j in (getattr(basis, "enrich_idx", None) or {}).items():
        out[e].add(int(j))
    return [np.array(sorted(s)) for s in out]


# ============================================================ inner preconditioners
class ElemRingSchwarz:
    """Symmetric multiplicative Schwarz over radial elements; block = element dofs x ALL m (m-major order ->
    block-tridiagonal in m, band LU).  group>1 merges consecutive elements into one block.
    mc: optional exact m-coarse space |m| <= mc (all radial dofs), applied multiplicatively (pre and post)."""

    def __init__(self, op, basis, sweeps=1, group=1, mc=None, store=True, dtype=complex, overlap=0):
        self.op, self.sweeps = op, sweeps
        n, nm, M = op.n, op.nm, op.M
        ed = element_dofs(basis)
        if overlap:          # block i = elements i-overlap .. i+overlap (every element starts a block)
            blocks = [np.unique(np.concatenate(ed[max(0, i - overlap):i + overlap + 1])) for i in range(len(ed))]
        else:
            blocks = [np.unique(np.concatenate(ed[i:i + group])) for i in range(0, len(ed), group)]
        self.blocks, self.lus = [], []
        self.nnz = 0
        S = op.S.tocsc()
        self.Scsr = op.S
        for d in blocks:
            idx = (np.arange(nm)[:, None] * n + d[None, :]).ravel()           # m-major within block
            A = S[idx][:, idx].tocsc().astype(dtype)
            lu = spla.splu(A, permc_spec="NATURAL", diag_pivot_thresh=1.0, options=dict(SymmetricMode=False))
            self.nnz += lu.L.nnz + lu.U.nnz
            self.blocks.append(idx); self.lus.append(lu)
        self.mc = None
        if mc is not None and mc < M:
            mm = np.arange(M - mc, M + mc + 1)
            idx = (mm[:, None] * n + np.arange(n)[None, :]).ravel()
            A = S[idx][:, idx].tocsc()
            self.mc = (idx, spla.splu(A, permc_spec="NATURAL", diag_pivot_thresh=1.0))
            self.nnz_mc = self.mc[1].L.nnz + self.mc[1].U.nnz

    def _coarse(self, x, r):
        idx, lu = self.mc
        dx = np.zeros_like(x); dx[idx] = lu.solve(r[idx])
        return x + dx, r - self.op.matvec(dx)

    def apply(self, b):
        x = np.zeros_like(b, dtype=complex)
        r = b.astype(complex).copy()
        if self.mc is not None:
            x, r = self._coarse(x, r)
        order = list(range(len(self.blocks)))
        for _ in range(self.sweeps):
            for e in order + order[::-1]:
                idx = self.blocks[e]
                d = self.lus[e].solve(r[idx])
                x[idx] += d
                r -= self.Scsr[:, idx] @ d
        if self.mc is not None:
            x, r = self._coarse(x, r)
        return x


class BlockJacobiM:
    """candidate (a) of gal_pc for comparison: per-m radial blocks (m-coupling dropped)."""

    def __init__(self, op):
        n, nm = op.n, op.nm
        S = op.S.tocsc()
        self.n, self.lus = n, [spla.splu(S[m * n:(m + 1) * n][:, m * n:(m + 1) * n].tocsc()) for m in range(nm)]

    def apply(self, b):
        n = self.n
        return np.concatenate([lu.solve(b[i * n:(i + 1) * n].astype(complex)) for i, lu in enumerate(self.lus)])


class Multiplicative:
    """x = 0; for P in stages: x += P(r); r = b - S x  (ADI-type alternation, e.g. ring sweep <-> per-m radial
    lines).  Uses the sparse part S only (the low-rank DtN part is left to the Krylov method)."""

    def __init__(self, op, stages):
        self.op, self.stages = op, stages
        self.nnz = sum(getattr(P, "nnz", 0) for P in stages)

    def apply(self, b):
        x = np.zeros_like(b, dtype=complex)
        r = b.astype(complex).copy()
        for i, P in enumerate(self.stages):
            d = P.apply(r)
            x += d
            if i < len(self.stages) - 1:
                r -= self.op.S @ d
        return x


# ============================================================ Krylov
def fgmres(A, b, P=None, tol=1e-8, maxit=300, x0=None):
    """right-preconditioned FLEXIBLE GMRES (P may change per iteration). A, P callables. Returns (x, its, hist)."""
    N = b.shape[0]
    P = P or (lambda v: v)
    x = np.zeros(N, complex) if x0 is None else x0.astype(complex)
    r = b - A(x) if x0 is not None else b.astype(complex)
    beta = np.linalg.norm(r); b0 = np.linalg.norm(b)
    hist = [beta / b0]
    if beta <= tol * b0:
        return x, 0, hist
    V = np.zeros((maxit + 1, N), complex); Z = np.zeros((maxit, N), complex)
    H = np.zeros((maxit + 1, maxit), complex)
    V[0] = r / beta
    g = np.zeros(maxit + 1, complex); g[0] = beta
    cs, sn = np.zeros(maxit, complex), np.zeros(maxit, complex)
    j = 0
    for j in range(maxit):
        Z[j] = P(V[j]); w = A(Z[j])
        for _ in range(2):                                   # CGS2
            h = V[:j + 1].conj() @ w
            w = w - h @ V[:j + 1]
            H[:j + 1, j] += h
        H[j + 1, j] = np.linalg.norm(w)
        if H[j + 1, j] > 0:
            V[j + 1] = w / H[j + 1, j]
        for i in range(j):
            t = np.conj(cs[i]) * H[i, j] + np.conj(sn[i]) * H[i + 1, j]      # G = [[c*, s*], [-s, c]]
            H[i + 1, j] = -sn[i] * H[i, j] + cs[i] * H[i + 1, j]
            H[i, j] = t
        a, bb = H[j, j], H[j + 1, j]
        d = np.sqrt(abs(a) ** 2 + abs(bb) ** 2)
        cs[j], sn[j] = (a / d, bb / d) if d > 0 else (1.0, 0.0)
        H[j, j] = d; H[j + 1, j] = 0
        g[j + 1] = -sn[j] * g[j]; g[j] = np.conj(cs[j]) * g[j]
        hist.append(abs(g[j + 1]) / b0)
        if hist[-1] <= tol:
            break
    m = j + 1
    y = sla.solve_triangular(H[:m, :m], g[:m])
    x = x + y @ Z[:m]
    return x, m, hist


def inner_solve(op, P, b, tol=1e-6, maxit=200):
    """B_k^{-1} b (unscaled rhs) by right-PC FGMRES."""
    x, its, h = fgmres(op.matvec, op.rhs(b), P.apply, tol=tol, maxit=maxit)
    return x, its, h


# ============================================================ outer PC (OseenPC structure, iterative per-k)
class OseenMFPC:
    """drop-in analogue of gal_pc.OseenPC with the per-k LU replaced by inner FGMRES + ElemRingSchwarz.
    .apply(v) on gal_newton packed vectors. Nonlinear in v (inexact inner) -> use fgmres outside."""

    def __init__(self, x, size, bm=1, inner_tol=1e-6, inner_maxit=200, mc=4, group=1, overlap=1, verbose=True):
        import gal_core as gc
        import gal_fourier as gf
        self.gc, self.gf = gc, gf
        self.size = gc.size_str(size)
        self.inner_tol, self.inner_maxit = inner_tol, inner_maxit
        t0 = time.time()
        x = np.asarray(x, float)
        if self.size not in gc.PHASE_REF:
            gc.set_phase_ref(self.size, gc.unpack_x(x, self.size)[0])
        C = self.C = gc._core_for(self.size)
        if getattr(C, "zone", None) is not None:     # v93 ZONE (P6): the matrix-free ring PC is single-zone only
            raise NotImplementedError("zone: gal_pcmf is single-zone only; use gal_pc mode 'oseen' "
                                      "(GAL_PC_DTYPE=f32, ZONE_SPEC §4)")
        c, Om = gc.unpack_x(x, self.size)
        self.ops, self.pcs = [], []
        with gal_pc._ProbeMemo():
            for k in range(C.K + 1):
                op = OseenK(C, c, Om, k, bm)
                self.ops.append(op)
                self.pcs.append(ElemRingSchwarz(op, C.basis, mc=mc, group=group, overlap=overlap))
        u, phi = J.border(x, self.size)
        self.inner_its = []
        self.phi = phi
        self.z = self._field(u)
        self.schur = float(phi @ self.z)
        self.t_build = time.time() - t0
        if verbose:
            print(f"[gal_pcmf] {self.size}: build {self.t_build:.0f}s, ring nnz "
                  f"{sum(p.nnz for p in self.pcs):.3g}", flush=True)

    def _field(self, fv):
        gf, C = self.gf, self.C
        K, M, n = C.K, C.M, C.n
        R = gf.unpack(np.asarray(fv, float).reshape(-1, n), K, M, -1)
        out = np.zeros_like(R)
        its = []
        for k in range(K + 1):
            y, it, _ = inner_solve(self.ops[k], self.pcs[k], R[K + k].ravel(), self.inner_tol, self.inner_maxit)
            out[K + k] = y.reshape(2 * M + 1, n); its.append(it)
        self.inner_its.append(its)
        out[:K] = np.conj(out[K + 1:][::-1, ::-1])
        out = gf.P_S(gf.make_real(out), -1)
        return gf.pack(out, -1).real.ravel()

    def apply(self, v):
        v = np.asarray(v, float)
        y = self._field(v[:-1])
        w = (self.phi @ y - v[-1]) / self.schur
        return np.concatenate([y - self.z * w, [w]])

    solve = apply


# ============================================================ memory model
def mf_memory_gb(size, K=None, store="f32", krylov_inner=40, rank=None, overlap=1, mc=4):
    """GB of the ring-Schwarz inner solver (overlap ov in elements, + exact m-coarse |m| <= mc) for all k = 0..K.
    ring factors per k: sum_e nm * w_e * (1 + 2*2 w_e) complex (band LU half-width 2 w_e, w_e = #dofs on e),
      -- 'store' = f32/f64 keeps all k (O(N_k p)); 'rebuild' keeps ONE element factor at a time (O(nm w_max^2)).
    matrix-free operator per k: mean modes |d|<=1 at quadrature points (3 x 3 fields x n_q) + basis tables
      (4 derivs x n_q x (p+1)) -- negligible; + closure low-rank (N_k x r) and the inner Krylov basis
      krylov_inner x N_k (one k at a time; k loop sequential)."""
    import gal_core as gc
    if gal_pc._zone_split(size)[1] is not None:
        raise NotImplementedError("zone: gal_pcmf is single-zone only (use gal_pc.pc_memory_gb, mode 'oseen')")
    meta = gc.parse_size(size)
    B = gc.make_basis(size)
    M = meta["M"]; K = meta["K"] if K is None else K
    nm = 2 * M + 1; n = B.n; Nk = nm * n
    w0 = np.array([len(d) for d in element_dofs(B)], float)
    w = np.array([w0[max(0, i - overlap):i + overlap + 1].sum() for i in range(len(w0))])   # ring block widths
    cb = {"f32": 8, "f64": 16, "rebuild": 16}[store]
    ring_k = float(np.sum(nm * w * (1 + 4 * w))) * (cb + 4) * 1.1
    ring = ring_k * (K + 1) if store != "rebuild" else float(nm * w.max() * (1 + 4 * w.max())) * 20 * 1.1
    r = rank if rank is not None else gal_pc.OSEEN_RANK(M)
    lowrank = (K + 1) * (nm * r * 16 + r * nm * 4 * 16)
    q = sum(2 * p + 6 for p in B.p)
    op = (K + 1) * (9 * q * 16) + 4 * q * (max(B.p) + 1) * 8
    kry = (krylov_inner + 2) * Nk * 16
    mcb = (K + 1 if store != "rebuild" else 1) * (2 * mc + 1) * n * n * 3.5 * 20      # exact m-coarse |m|<=mc LU
    GB = 1e9
    flops = float(np.sum(nm * w * (2 * w) ** 2) * 8)                                    # ring refactor per k
    return dict(N_k=Nk, nj=n, w_max=int(w.max()), ring_per_k=ring_k / GB, ring=ring / GB, mcoarse=mcb / GB,
                lowrank=lowrank / GB, op=op / GB, inner_krylov=kry / GB,
                total=(ring + mcb + lowrank + op + kry) / GB, refactor_flops_per_k=flops)


def _main(argv):
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd"); ap.add_argument("size"); ap.add_argument("x", nargs="?")
    ap.add_argument("--ks", default="0,1,2"); ap.add_argument("--variant", default="ring")
    ap.add_argument("--mc", type=int, default=8); ap.add_argument("--group", type=int, default=1)
    ap.add_argument("--sweeps", type=int, default=1); ap.add_argument("--overlap", type=int, default=0)
    ap.add_argument("--tol", type=float, default=1e-8); ap.add_argument("--maxit", type=int, default=200)
    a = ap.parse_args(argv)
    if a.cmd == "memory":
        for st in ("f64", "f32", "rebuild"):
            print(st, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in mf_memory_gb(a.size, store=st).items()})
        return
    import gal_core as gc
    x = np.load(a.x, allow_pickle=True)["x"]
    size = a.size
    C = gc._core_for(size); c, Om = gc.unpack_x(x, size); gc.set_phase_ref(size, c)
    rng = np.random.default_rng(0)
    for k in [int(t) for t in a.ks.split(",")]:
        t0 = time.time()
        import pickle, hashlib
        key = hashlib.md5(x.tobytes()).hexdigest()[:10]
        fn = os.path.join(os.environ.get("PCMF_CACHE", "/tmp"), f"pcmf_op_{size.replace(',', '_')}_{key}_k{k}.pkl")
        if os.path.exists(fn):
            op = pickle.load(open(fn, "rb"))
        else:
            with gal_pc._ProbeMemo():
                op = OseenK(C, c, Om, k, 1)
            pickle.dump(op, open(fn, "wb"))
        t1 = time.time()
        if a.variant == "bjm":
            P = BlockJacobiM(op)
        elif a.variant == "adi":          # radial lines (per m) / annulus rings (all m), symmetric
            R_ = ElemRingSchwarz(op, C.basis, group=a.group, sweeps=a.sweeps); L_ = BlockJacobiM(op)
            P = Multiplicative(op, [L_, R_, L_])
        else:
            P = ElemRingSchwarz(op, C.basis, mc=a.mc if "mc" in a.variant else None, group=a.group,
                                sweeps=a.sweeps, overlap=a.overlap)
        b = rng.standard_normal(op.N) + 1j * rng.standard_normal(op.N)
        t2 = time.time()
        xs, its, h = inner_solve(op, P, b, a.tol, a.maxit)
        tr = np.linalg.norm(op.matvec(xs) - op.rhs(b)) / np.linalg.norm(op.rhs(b))
        marks = {e: next((i for i, v in enumerate(h) if v <= 10.0 ** -e), None) for e in (2, 4, 6)}
        print(f"k={k} {a.variant} group={a.group} mc={a.mc} sweeps={a.sweeps} ov={a.overlap}: its {its} (1e-2/4/6 at {marks}) true rel {tr:.1e} "
              f"| op {t1-t0:.0f}s pc {t2-t1:.0f}s solve {time.time()-t2:.0f}s nnz {getattr(P,'nnz',0):.3g}", flush=True)


if __name__ == "__main__":
    _main(sys.argv[1:])
