"""v97 BLOCK-TRIDIAGONAL LU for the OseenPC per-k matrix (bm = 1, m-major natural order).
The per-k Oseen matrix couples only m and m+-1 (bm = 1), so block LU in m has NO fill beyond the matrix's own
blocks: storage 3 * sum_m n_m^2 (vs SuperLU's L+U with intra-block fill and assembly transients).
Pivoting is partial INSIDE each diagonal Schur block D_m (LAPACK getrf); there is no pivoting across m-blocks,
which is what NATURAL-order SuperLU with diag_pivot_thresh=1 also prefers.  Drop-in for splu in OseenPC._sb:
.solve(B), .L.dtype, .L.nnz, .U.nnz.  Env GAL_PC_BLOCKTRI=1 selects it (OseenPC._factor)."""
import numpy as np, scipy.linalg as sla, scipy.sparse as sp

class _Shim:
    def __init__(self, dtype, nnz): self.dtype, self.nnz = dtype, nnz

class BlockTriLU:
    def __init__(self, A, offs, dtype=np.complex128):
        A = sp.csr_matrix(A); off = np.asarray(offs, int); nb = len(off) - 1
        assert off[0] == 0 and off[-1] == A.shape[0] == A.shape[1]
        sl = [slice(off[i], off[i + 1]) for i in range(nb)]
        Ac = A.tocoo(); bi = np.searchsorted(off, Ac.row, side="right") - 1; bj = np.searchsorted(off, Ac.col, side="right") - 1
        bad = np.abs(bi - bj) > 1
        if bad.any():                                   # structural check (values may underflow in f32)
            raise AssertionError("BlockTriLU: %d nonzeros outside |dm| <= 1 (max |val| %.1e)" % (bad.sum(), abs(Ac.data[bad]).max()))
        del Ac, bi, bj, bad
        tot = 0; self.D, self.Lw, self.Up = [], [None] * nb, [None] * nb
        blk = lambda i, j: A[sl[i], sl[j]].toarray().astype(dtype)
        for i in range(nb):
            Ai = blk(i, i); tot += np.count_nonzero(Ai)
            if i > 0:
                Ci = blk(i, i - 1); tot += np.count_nonzero(Ci)
                Bp = self.Up[i - 1]                                   # B_{i-1}: block (i-1, i)
                X = self._rsolve(self.D[i - 1], Ci)
                self.Lw[i] = X                                        # L_i = C_i D_{i-1}^{-1}
                Ai = Ai - X @ Bp
            if i < nb - 1:
                self.Up[i] = blk(i, i + 1); tot += np.count_nonzero(self.Up[i])
            self.D.append(sla.lu_factor(Ai, check_finite=False))
        self.off, self.sl, self.nb, self.dt = off, sl, nb, dtype
        nz = sum(d[0].size for d in self.D) + sum(x.size for x in self.Lw if x is not None) + sum(u.size for u in self.Up if u is not None)
        self.L = _Shim(dtype, nz // 2); self.U = _Shim(dtype, nz - nz // 2)

    @classmethod
    def from_blocks(cls, B, ms, sizes, dtype=np.complex128):
        """B: {(m, dm): dense (n_m, n_{m+dm})}, dm in {-1, 0, 1}; blocks are CONSUMED (popped) as used."""
        self = cls.__new__(cls)
        nb = len(ms); off = np.r_[0, np.cumsum(sizes)].astype(int)
        for (m, dm) in B:
            if abs(dm) > 1:
                raise AssertionError("from_blocks: block (%d, %d) outside |dm| <= 1" % (m, dm))
        self.D, self.Lw, self.Up = [], [None] * nb, [None] * nb
        z = lambda i, j: np.zeros((sizes[i], sizes[j]), dtype)
        import os, tempfile
        mdir = os.environ.get("GAL_PC_MMAP", "")          # v97: out-of-core factors (file-backed, page-cache friendly)
        fh = None; recs = []
        if mdir:
            os.makedirs(mdir, exist_ok=True)
            fd, path = tempfile.mkstemp(dir=mdir, suffix=".btlu"); fh = os.fdopen(fd, "wb"); self._path = path
        def spill(a):
            if fh is None or a is None:
                return a
            a = np.ascontiguousarray(a); recs.append((fh.tell(), a.shape, a.dtype)); fh.write(a.tobytes()); return len(recs) - 1
        Dkeep, Ukeep = None, None
        for i, m in enumerate(ms):
            Ai = B.pop((m, 0), None); Ai = z(i, i) if Ai is None else Ai.astype(dtype)
            if i > 0:
                Ci = B.pop((m, -1), None)
                if Ci is not None:
                    X = cls._rsolve(Dkeep, Ci.astype(dtype)); self.Lw[i] = spill(X)
                    if Ukeep is not None:
                        Ai = Ai - X @ Ukeep
            if i < nb - 1:
                U_ = B.pop((m, 1), None); Ukeep = None if U_ is None else U_.astype(dtype); self.Up[i] = spill(Ukeep)
            Dkeep = sla.lu_factor(Ai, check_finite=False, overwrite_a=True)
            self.D.append(Dkeep if fh is None else (spill(Dkeep[0]), Dkeep[1]))
        if fh is not None:
            fh.close()
            mm = np.memmap(self._path, dtype=np.uint8, mode="r")
            view = lambda r: None if r is None else np.ndarray(recs[r][1], recs[r][2], buffer=mm, offset=recs[r][0])
            self.Lw = [view(r) for r in self.Lw]; self.Up = [view(r) for r in self.Up]
            self.D = [(view(a), p) for a, p in self.D]; self._mm = mm
        self.off = off; self.sl = [slice(off[i], off[i + 1]) for i in range(nb)]; self.nb = nb; self.dt = dtype
        nz = sum(d[0].size for d in self.D) + sum(x.size for x in self.Lw if x is not None) + sum(u.size for u in self.Up if u is not None)
        self.L = _Shim(dtype, nz // 2); self.U = _Shim(dtype, nz - nz // 2)
        return self

    @staticmethod
    def _rsolve(F, C):
        """C D^{-1} with D = P L U (lu_factor): solve D^T X^T = C^T."""
        return sla.lu_solve(F, C.T, trans=1, check_finite=False).T

    def solve(self, b):
        b = np.asarray(b); one = b.ndim == 1
        Y = (b[:, None] if one else b).astype(np.result_type(self.dt, b.dtype), copy=True)
        sl = self.sl
        for i in range(1, self.nb):
            if self.Lw[i] is not None:
                Y[sl[i]] -= self.Lw[i] @ Y[sl[i - 1]]
        for i in range(self.nb - 1, -1, -1):
            if i < self.nb - 1 and self.Up[i] is not None:
                Y[sl[i]] -= self.Up[i] @ Y[sl[i + 1]]
            Y[sl[i]] = sla.lu_solve(self.D[i], Y[sl[i]], check_finite=False)
        return Y[:, 0] if one else Y

def _btlu_del(self):
    p = getattr(self, "_path", None)
    if p:
        try:
            self._mm = None; self.D = self.Lw = self.Up = None
            import os; os.unlink(p)
        except Exception:
            pass
BlockTriLU.__del__ = _btlu_del
