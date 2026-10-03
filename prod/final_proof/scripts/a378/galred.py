"""378: reduced (frozen-scale hybrid) outer zone as a LINEAR MAP on gal's packed unknowns.
Per radial dof j: x[:, j] = Q_j y_j (Q_j real orthonormal in gal's Fix(S)-packed layout).
  inner dofs (support touches r < r_d):  Fourier band |m| <= M_in   (+ frozen hybrid columns of outer elements they touch)
  outer dofs:                            union over supporting outer elements e of frozen hybrid columns at r_e = sqrt(a_e b_e)
F_red(y) = [Q_j^T R_packed[:, j]]_j (+ phase row),  J_red v = Q^T J (Q v)  -- gal's own residual / jac_action at band M."""
import numpy as np, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
sys.path[:0] = [os.path.join(SC, 'gal'), os.path.join(SC, 'a377')]
import gal_core as gc, gal_fourier as gf, gal_jac as gj
import hbasis as hb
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
            U, sv, _ = np.linalg.svd(A, full_matrices=False); return U[:, sv > tol*sv.max()]
        # frozen hybrid columns -> Fourier coefficients |m| <= M
        mm = np.arange(-M, M+1); E = np.exp(-1j*np.outer(mm, th))/NT
        self.trunc = {}
        Hcols = {}
        for e in outer:
            re = np.sqrt(el[e][0]*el[e][1]); thc = th - 2*np.pi*(th > np.pi)          # centre theta at 0
            B = hb.basis_rderivs(re, thc, m0, n, s, nu)[0]                             # (Nb, NT)
            F = B @ E.T                                                                # (Nb, 2M+1)
            back = F @ np.exp(1j*np.outer(mm, th)); self.trunc[e] = np.abs(back - B).max()/np.abs(B).max()
            Hcols[e] = list(F)
        tmax = os.environ.get('TRUNC_MAX')                       # v101: fail fast, before the expensive Q build
        if tmax is not None and max(self.trunc.values()) > float(tmax):
            raise SystemExit(f"ABORT (early): frozen-column truncation {max(self.trunc.values()):.1e} > {tmax} at band M={M}; raise M")
        log(f"[galred] frozen-column truncation {max(self.trunc.values()):.2e} OK")
        band = [np.eye(2*M+1)[M+m] for m in range(-M_in, M_in+1)]
        self.Q = []; self.W = []          # W: per-dof complex angular basis (2M+1, n_j) for the per-harmonic PC
        cache = {}                        # v101: Q/W depend only on the column set -> build once per distinct set
        for j in range(C.n):
            if any(e not in outer for e in sup[j]): key = 'band'         # touches the inner zone: Fourier band only
            else: key = tuple(sorted(sup[j] & set(outer)))               # (zone convention: r_d node dofs carry M_in)
            if key not in cache:
                fl = band if key == 'band' else [v for e in key for v in Hcols[e]]
                if key == 'band': Wk = np.array(fl).T                     # v101: exact selection (keeps Wm sparse)
                else:
                    U, sv, _ = np.linalg.svd(np.array(fl).T, full_matrices=False); Wk = U[:, sv > tol*sv.max()]
                cache[key] = (orth(packcols(fl)), Wk)
                log(f"[galred] basis set {key if key == 'band' else key[:3]} built ({len(cache)} sets, dof {j}/{C.n})")
            self.Q.append(cache[key][0]); self.W.append(cache[key][1])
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
    def build_pc(self, y):
        import scipy.sparse as sp, scipy.linalg as sl, gal_jac as J, gal_pc as GP
        C = self.C; K, M, n = self.K, self.M, self.n; nm = 2*M + 1
        c, Om = gc.unpack_x(self.full(y), self.S)
        if getattr(C, 'zone', None) is not None: C = C._zfull if hasattr(C, '_zfull') else C
        rows, cols, vals = [], [], []; off = 0
        for j, Wj in enumerate(self.W):
            mi, ci = np.nonzero(np.abs(Wj) > 0)
            rows.append(mi*n + j); cols.append(off + ci); vals.append(Wj[mi, ci]); off += Wj.shape[1]
        Wm = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nm*n, off))
        self.Wm = Wm; self.lu = []
        for k in range(K + 1):
            bmk = 1 if k <= int(os.environ.get('RED_BM1_KMAX', '999')) else 0
            B = J.block(C, c, Om, k, k, bmk).tocsr()
            if C.use_bc_rows:
                kept, band, lr = GP._closure_parts(C, Om, k, bmk); ti = np.asarray(C.basis.trace_idx); r_, c_, v_ = [], [], []
                for key in set(kept) | set(band):
                    D = kept.get(key, 0) - band.get(key, 0)
                    if np.any(D):
                        tt, jj = np.nonzero(D); r_.append(key[0]*n + ti[tt]); c_.append(key[1]*n + jj); v_.append(D[tt, jj])
                if r_: B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))), shape=B.shape)
            Ar = (Wm.conj().T @ (B @ Wm)).tocsc()          # sparse: inner Fourier part stays banded, outer blocks dense-ish
            import scipy.sparse.linalg as spla
            self.lu.append(spla.splu(Ar, permc_spec='COLAMD'))
    def pc_apply(self, v):
        import scipy.linalg as sl
        K, M, n = self.K, self.M, self.n; nm = 2*M + 1
        c, w = gc.unpack_x(self.full(v), self.S)
        out = np.zeros_like(c)
        for k in range(K + 1):
            z = self.Wm.conj().T @ c[K + k].reshape(nm*n)
            u = self.Wm @ self.lu[k].solve(z)
            out[K + k] = u.reshape(nm, n)
            if k > 0: out[K - k] = np.conj(u.reshape(nm, n))[::-1]
        out = gf.P_S(gf.make_real(out), -1)
        X = gf.pack(out, -1)
        return self._proj(X, w)
