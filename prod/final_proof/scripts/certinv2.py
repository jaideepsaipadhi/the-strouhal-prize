"""certinv2.py -- STRUCTURED certified inverse bound: never forms or stores an n x n object (56_CERTINV2.md is the documentation).

PROBLEM (as certinv.py).  L real n x n (sparse), optional entrywise radius Lrad (|L* - L| <= Lrad), weights w > 0.
    ||x||_w = max_i |x_i|/w_i,   ||M||_w = max_i (1/w_i) sum_j |M_ij| w_j.
OUTPUT (rigorous):  L* invertible and  ||L*^{-1}||_w <= bound,  via  bound = max_i T_i/w_i  with  T >= |L*^{-1}| w.

STRUCTURE.  Index set = I_0 u ... u I_{E-1} u G, G = G_0 u ... u G_{m-1} (interface blocks, a CHAIN):
    * L[I_e, I_f] = 0 for e != f                       (element interiors do not couple),
    * element e touches a set Tb(e) of interface blocks; all touched blocks of one element are chain-adjacent,
    * L[G_i, G_j] = 0 for |i - j| > 1                  (=> the Schur complement S is block tridiagonal).
    m = 1 is the general (dense-interface) case.  The radial spectral-element blocks of 34/47 are chains.

THEOREM (56 Sec.2).  With D_e = L[I_e,I_e], C_e = L[I_e,G], R_e = L[G,I_e], S = L[G,G] - sum_e R_e D_e^{-1} C_e, the
block inverse is  rows I_e: [delta_ef D_e^{-1} + W_e H Q_f , -W_e H],  rows G: [-H Q_f , H]  (W = D^{-1}C, Q = R D^{-1},
H = S^{-1}).  All float objects (Z_e ~ D_e^{-1}, W~, Q~, G~ ~ S~^{-1}) are UNTRUSTED; rigour comes from
    Lemma V (left):  Ebar >= |I - Z M|, u >= 0, g >= |Z|u, g > 0, delta = max (Ebar g)/g < 1
                     => M invertible, |M^{-1}| u <= g/(1-delta)                      [elements, u = w_e and u = |rhoW| w_G]
    Lemma R (right): Fu >= |I - M Z| u, u > 0, c = max (Fu)/u < 1
                     => M invertible, |M^{-1}| u <= |Z|u/(1-c), |M^{-1} - Z| u <= |Z| Fu/(1-c)     [interface, u = v]
plus the exact residual identities D^{-1} = Z + E_D D^{-1}, W = W~ + D^{-1} rho_W, Q = Q~ + rho_Q D^{-1},
R*W* - R W~ = Q* rho_W + (R*-R) W~ (keeps the sign structure: no |R||D^{-1}| product), H = G~ + H F_S.
Every rounding error: |fl(AB) - AB| <= gamma_k |A||B| (any order, FMA; doubled to absorb (1+u) factors); every
nonnegative float expression is inflated by (1+u)^(depth+6) plus an absolute (depth+6)*2^-1022 (underflow/FTZ).
Element pairs within chain distance `near` are evaluated exactly from float products; farther pairs first by the
cheap bound |W~| z (z = exact |G~ Q~_f| w_f), and EXACTLY for every row whose cheap bound exceeds the running maximum.
So the result equals the exact max_r (|L~^{-1}| w)_r / w_r up to the certified radius; `near` only trades time.

MEMORY: one element (~7 n_e^2), the interface chain (S~, Srad blocks + sparse LU of S~^T), a few interface row blocks
(b x nG), the Q~ and rho_W stores (2 x g_e x n_e per element; `--store DIR` puts them in .npy memmaps).  Never n x n.
Interface rows G~ are recomputed in later passes and checked bitwise (SHA1) against the first computation.
BLAS: set OPENBLAS_NUM_THREADS explicitly (sandbox: 2 threads made a 240x240 LU 40x slower than 1 thread).

CLI
  python3 certinv2.py cert L.npz --parts P.npz [--rad R.npz] [--w w.npy] [--near d] [--store DIR] [--out o.json]
                    [--workers W] [--blas T] [--mem GB]      (v2: W fork workers x T BLAS threads; W capped by GB budget)
                    [--rad-mode both|outer|inner]            (v2: outer = Neumann on the float-L bound; default both = min, 2x cost)
                    [--transpose]  certify L^T (same parts)                                            (v3, 90)
                    [--wlist W.npy [--rhs-out T.npy]]   T[:,c] >= |L*^-1| W[:,c] per column              (v3)
                    [--rhs B.npy [--rhs-out o.npz]]     X~, dX >= |L*^-1 B - X~| (with --transpose: L*^-T) (v3)
                    [--border UB.npy VB.npy CB.npy [--wb wb.npy] [--rhs-out o.npz]]  arrowhead, Theorem B (v3)
        P.npz: e0,e1,...  (element interior index arrays), g0,g1,...  (interface blocks, chain order)
  python3 certinv2.py fixs L.npz --perm perm.npy --sign sign.npy [--rad R.npz] --out Lred.npz   (Fix(S) reduction)
  python3 certinv2.py sebuild PREFIX k Ne1,Ne2,.. Np [orbit.npy N,Np,K]   real SE harmonic block (Fix(S), realified)
        -> PREFIX_L.npz, PREFIX_R.npz (rounding radius of the reduction only), PREFIX_P.npz
  python3 certinv2.py selftest {synth|split|par|arb|se|fixs|scale|border|gamma}
  python3 certinv2.py model --n N --s S [--E E] [--near d]    cost/memory model (no --E: best E under 55 GB) (56 Sec.5)
"""
import sys, os, json, time, math, argparse, resource
import numpy as np, scipy.sparse as sp, scipy.linalg as sla

U = 2.0**-53
TINY = 2.0**-1022


def gam(k): return k*U/(1 - k*U)


def upf(d): return float(np.nextafter((1 + U)**(d + 6), 2))


def up(x, d):
    """upper bound for an exact nonneg quantity whose float evaluation had depth <= d."""
    return x*upf(d) + (d + 6)*TINY


def nnmv(Aabs, x):   # upper bound of |A| x  (Aabs = |A| exact in float, x >= 0)
    return up(Aabs @ x, Aabs.shape[1] + 2)


def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6


class Fail(Exception): pass


CHUNK = int(os.environ.get('CERTINV2_CHUNK', '4096'))
ROWS = os.environ.get('CERTINV2_ROWS', 'lu')     # 'lu' (SuperLU on S~^T) or 'rec' (block recurrences)
DEBUG = bool(int(os.environ.get('CERTINV2_DEBUG', '0')))


# ============================================================ Lemma V
def lemma_v(Z_abs_u, Ebar_g_fn):
    """g = Z_abs_u (+floor), delta = max Ebar g / g;  returns (x >= |M^{-1}| u, delta)."""
    g = Z_abs_u + TINY*1e10*max(1.0, float(Z_abs_u.max()))
    Eg = Ebar_g_fn(g)
    delta = float(up((Eg/g).max(), 2))
    if not delta < 1: raise Fail("Lemma V: delta = %.3e >= 1" % delta)
    return up(g/(1 - delta), 4), delta


# ============================================================ split (error-free) residuals   [v2, 74 Sec.1]
SPLIT = bool(int(os.environ.get('CERTINV2_SPLIT', '1')))
UF = bool(int(os.environ.get('CERTINV2_UF', '0')))     # signed |F_S Q_f| vector (56 R3 as designed): costs ~ the z pass,
                                                       # measured gain 0 on the SE k = 0 block (74 Sec.1); off by default


def _split(A, bits, axis):
    """A = A1 + A2 exactly; A1 = integers * 2^(s - bits) with |integer| <= 2^bits, s = exponent of the max |.| along
    `axis` (per row: axis=1, per column: axis=0), |A2| <= 2^(s - bits - 1).  Returns A1, A2, s (int; -huge for 0)."""
    mx = np.abs(A).max(axis=axis)
    _, s = np.frexp(mx); s = s.astype(np.int64)                  # mx <= 2^s  (mx = f 2^s, f in [0.5,1))
    s[mx == 0] = -100000
    sh = (s - bits) if axis == 1 else (s - bits)
    scale = sh[:, None] if axis == 1 else sh[None, :]
    A1 = np.ldexp(np.round(np.ldexp(A, -np.clip(scale, -1070, 1023))), np.clip(scale, -1070, 1023))
    A2 = A - A1                                                  # exact (both on the grid of ulp(A))
    return A1, A2, s


def resid_split(B, A, X):
    """B - A X with a rigorous entrywise error bound, via one Ozaki split (classical GEMM, no Strassen assumed):
    A1 X1 is EXACT in any summation order/FMA when a + b + ceil(log2 k) <= 53 and no underflow; the rest
    A1 X2 + A2 X is bounded by gamma_k times rank-one majorants (|X2| <= 2^(t_j-b-1), |A2| <= 2^(s_i-a-1)).
    Returns (r~, err) with |(B - A X) - r~| <= err (before the caller's up())."""
    k = A.shape[1]; lk = int(math.ceil(math.log2(max(k, 2))))
    a = (53 - lk)//2; b = 53 - lk - a
    A1, A2, s = _split(A, a, 1); X1, X2, t = _split(X, b, 0)
    lo = (s[:, None] + t[None, :] - a - b)[(s[:, None] > -99999) & (t[None, :] > -99999)]
    if (lo.size and lo.min() < -1020) or not (np.all(np.isfinite(A)) and np.all(np.isfinite(X))):
        return _resid_classic(B, A, X)
    P1 = A1 @ X1                                                  # exact
    P2 = A1 @ X2 + A2 @ X
    aa = B - P1; r = aa - P2
    ra1 = np.abs(A1).sum(1); cx = np.abs(X).sum(0)
    tj = np.ldexp(1.0, np.clip(t - b - 1, -1074, 1023)); tj[t < -99999] = 0
    si = np.ldexp(1.0, np.clip(s - a - 1, -1074, 1023)); si[s < -99999] = 0
    err = U*(np.abs(aa) + np.abs(P2) + np.abs(r))*(1 + 4*U) + (2*gam(k + 2))*(np.outer(ra1, tj) + np.outer(si, cx))
    if not (np.all(np.isfinite(r)) and np.all(np.isfinite(err))): return _resid_classic(B, A, X)
    return r, err


def _resid_classic(B, A, X):
    """fallback (v1 bound): |fl(B - fl(AX)) - (B - AX)| <= 2 gamma_(k+2) |A||X| + 2u|B - fl(AX)|."""
    r = B - A @ X
    if not np.all(np.isfinite(r)): raise Fail("residual not finite")
    return r, (2*gam(A.shape[1] + 2))*(np.abs(A) @ np.abs(X)) + (2*U)*np.abs(r)


# ============================================================ element data
class Elem:
    """all rigorous/float data of one element e (recomputed per pass; deterministic or not, rigour is per pass)."""
    def __init__(self, L, Lrad, w, I, Gi, wG_e):
        ne = len(I); self.ne = ne
        LI = L[I]; D = LI[:, I].toarray(); C = LI[:, Gi].toarray(); R = L[Gi][:, I].toarray()
        if Lrad is not None:
            LrI = Lrad[I]; Dr = LrI[:, I].toarray(); Cr = LrI[:, Gi].toarray(); Rr = Lrad[Gi][:, I].toarray()
        else:
            Dr = Cr = Rr = None
        lu = sla.lu_factor(D, check_finite=False)
        Z = sla.lu_solve(lu, np.eye(ne), check_finite=False)
        if not np.all(np.isfinite(Z)): raise Fail("element inverse not finite")
        Da = np.abs(D); Za = np.abs(Z)
        # Ebar_D >= |I - Z D*|:  |fl(I - fl(ZD))| + 2 gamma |Z||D| + |Z| Dr
        Em = np.eye(ne) - Z @ D
        Bx = (2*gam(ne))*Da if Dr is None else (2*gam(ne))*Da + Dr
        self.Eb = up(np.abs(Em) + Za @ Bx, ne + 4); del Em, Bx
        we = w[I]
        self.y, self.deltaD = lemma_v(nnmv(Za, we), lambda g: nnmv(self.Eb, g))      # y >= |D*^{-1}| w_e
        # W~ = Z C ;  rhoW >= |C* - D* W~|
        W = Z @ C; Wa = np.abs(W)
        if SPLIT:                                            # v2 (R3): Ozaki-split residual, a-priori term ~2^-20 smaller
            r_, er_ = resid_split(C, D, W); rW = np.abs(r_) + er_; del r_, er_
        else:
            rW = np.abs(C - D @ W) + (2*gam(ne))*(Da @ Wa)
        if Cr is not None: rW = rW + Cr + Dr @ Wa
        rW = up(rW, ne + 4)
        a = nnmv(rW, wG_e)                                   # |rhoW| w_G
        self.yA, _ = lemma_v(nnmv(Za, a), lambda g: nnmv(self.Eb, g))   # yA >= |D*^{-1}| |rhoW| w_G  => |Delta W| u <= max(u/w_G) yA
        # Q~ = R Z ;  rhoQ >= |R* - Q~ D*|
        Q = R @ Z; Qa = np.abs(Q)
        if SPLIT:
            r_, er_ = resid_split(R, Q, D); rQ = np.abs(r_) + er_; del r_, er_
        else:
            rQ = np.abs(R - Q @ D) + (2*gam(ne))*(Qa @ Da)
        if Rr is not None: rQ = rQ + Rr + Qa @ Dr
        rQ = up(rQ, ne + 4)
        self.dq = nnmv(rQ, self.y)                           # >= |Q* - Q~| w_e
        self.q = nnmv(Qa, we)                                # >= |Q~| w_e
        # Schur piece P = fl(R W~) and its radius (except the Delta W part, kept as beta * r)
        Ra = np.abs(R)
        if SPLIT:                                            # P = fl-split(R W~) with a split error bound
            r_, Mr = resid_split(np.zeros((R.shape[0], W.shape[1])), R, W); self.P = -r_; del r_
        else:
            self.P = R @ W
            Mr = (2*gam(ne))*(Ra @ Wa)
        if Rr is not None: Mr = Mr + Rr @ Wa; Ra = Ra + Rr
        self.Mrad = up(Mr, ne + 4)
        # |R* W* - R W~| u <= Rrad|W~|u + |Q*| |rhoW| u   (R* D*^{-1} rho_W* = Q* rho_W*, no |R||D^{-1}| product)
        #                  <= Mrad u + max(u/w_G) * r,   r = |Q~| a + rhoQ yA   (|Q* - Q~| a <= rhoQ |D*^{-1}| a <= rhoQ yA)
        self.rW = rW; self.a = a; self.qa = nnmv(Qa, a); self.rQyA = nnmv(rQ, self.yA)
        self.r = up(self.qa + self.rQyA, 2)
        self.Z, self.W, self.Q, self.we = Z, W, Q, we


# ============================================================ interface chain
class Chain:
    """block tridiagonal S~ (mid) with radius Srad; float row blocks of an approximate inverse G~."""
    def __init__(self, sizes):
        self.m = len(sizes); self.b = list(sizes); self.off = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
        self.nG = int(self.off[-1])
        self.A = {}; self.Ar = {}

    def blk(self, i, j):
        if (i, j) not in self.A:
            self.A[(i, j)] = np.zeros((self.b[i], self.b[j])); self.Ar[(i, j)] = np.zeros((self.b[i], self.b[j]))
        return self.A[(i, j)], self.Ar[(i, j)]

    def factor(self):
        m = self.m; A = lambda i, j: self.A.get((i, j))
        self.Dri = [None]*m; self.Dli = [None]*m
        for i in range(m - 1, -1, -1):
            T = A(i, i).copy()
            if i + 1 < m and A(i, i + 1) is not None and A(i + 1, i) is not None:
                T -= A(i, i + 1) @ self.Dri[i + 1] @ A(i + 1, i)
            self.Dri[i] = np.linalg.inv(T)
        for i in range(m):
            T = A(i, i).copy()
            if i > 0 and A(i, i - 1) is not None and A(i - 1, i) is not None:
                T -= A(i, i - 1) @ self.Dli[i - 1] @ A(i - 1, i)
            self.Dli[i] = np.linalg.inv(T)

    def factor_lu(self):
        """alternative (default): sparse LU of S~^T (SuperLU, backward stable, single-threaded => reproducible)."""
        import scipy.sparse.linalg as spla
        o = self.off; blocks = [[None]*self.m for _ in range(self.m)]
        for (i, j), B in self.A.items(): blocks[i][j] = sp.csr_matrix(B)
        St = sp.bmat(blocks, format='csc').T.tocsc()
        self.lu = spla.splu(St, permc_spec='COLAMD')

    def row(self, i):
        """float row block G~[G_i, :] (b_i x nG)."""
        if ROWS == 'lu':
            o = self.off; Ei = np.zeros((self.nG, self.b[i])); Ei[o[i]:o[i + 1]] = np.eye(self.b[i])
            out = np.ascontiguousarray(self.lu.solve(Ei).T)
            if not np.all(np.isfinite(out)): raise Fail("interface row not finite")
            return out
        m = self.m; A = lambda p, q: self.A.get((p, q))
        T = A(i, i).copy()
        if i > 0 and A(i, i - 1) is not None: T -= A(i, i - 1) @ self.Dli[i - 1] @ A(i - 1, i)
        if i + 1 < m and A(i, i + 1) is not None: T -= A(i, i + 1) @ self.Dri[i + 1] @ A(i + 1, i)
        out = np.zeros((self.b[i], self.nG)); o = self.off
        Gii = np.linalg.inv(T); out[:, o[i]:o[i + 1]] = Gii
        cur = Gii
        for j in range(i + 1, m):
            if A(j - 1, j) is None: break
            cur = -(cur @ A(j - 1, j)) @ self.Dri[j]; out[:, o[j]:o[j + 1]] = cur
        cur = Gii
        for j in range(i - 1, -1, -1):
            if A(j + 1, j) is None: break
            cur = -(cur @ A(j + 1, j)) @ self.Dli[j]; out[:, o[j]:o[j + 1]] = cur
        if not np.all(np.isfinite(out)): raise Fail("interface row not finite")
        return out

    def rowtimes(self, Grow, absval=False):
        """Grow (b x nG) times S~ (or |Grow| |S~| if absval), exploiting tridiagonality."""
        o = self.off; out = np.zeros_like(Grow)
        for k in range(self.m):
            acc = None
            for j in (k - 1, k, k + 1):
                if 0 <= j < self.m and (j, k) in self.A:
                    Gj = Grow[:, o[j]:o[j + 1]]; Sj = self.A[(j, k)]
                    t = (np.abs(Gj) @ np.abs(Sj)) if absval else (Gj @ Sj)
                    acc = t if acc is None else acc + t
            if acc is not None: out[:, o[k]:o[k + 1]] = acc
        return out

    def mv(self, x, which='abs'):
        """|S~| x  or  Srad x  (upper bounds, nonneg x)."""
        o = self.off; out = np.zeros(self.nG)
        for (i, j), B in (self.A if which == 'abs' else self.Ar).items():
            M = np.abs(B) if which == 'abs' else B
            out[o[i]:o[i + 1]] += M @ x[o[j]:o[j + 1]]
        return up(out, 3*max(self.b) + 4)


# ============================================================ the certificate
# v2 (74_CERTINV2_V2.md):
#  (R3) the interface radius no longer multiplies |F_S| by the triangle vector v = w_G + sum |Q_f| w_f.  With
#       H - G~ = H F_S = G~ F_S + H F_S^2 the perturbation of every row is bounded by
#           |Y~| uF + c_F/(1-c_F) |Y~| Fv,     uF >= |F_S| w_G + sum_f |F_S Q*_f| w_f   (signed products, exact Q*),
#       Y~ = G~_i (G rows) or X~ = W~ G~[G_e,:] (element rows).  (Proof: 74 Sec.1.)
#  (P)  element- and row-block-parallel execution (fork pool; `workers`), bounded memory per worker; every phase
#       merges in a fixed order, so S~, Srad, v, dq, Fv, uF are bitwise identical to workers = 1; the final bound
#       is a max of rigorous per-row bounds and is identical as well (74 Sec.2).
import hashlib
import multiprocessing as _mp

_S = {}          # fork-shared state of the running certificate (read-only in workers, except the shared 'best')
_RC = {}         # per-process interface row cache


def _blas(t):
    if t:
        try:
            import threadpoolctl; threadpoolctl.threadpool_limits(int(t))
        except Exception:
            pass


def _map(fn, tasks, workers, blas=None):
    """ordered map; workers <= 1 runs in-process (same code path)."""
    _RC.clear()
    if workers <= 1 or len(tasks) <= 1:
        return [fn(t) for t in tasks]
    ctx = _mp.get_context('fork')
    with ctx.Pool(min(workers, len(tasks)), initializer=_blas, initargs=(blas,)) as pool:
        return pool.map(fn, tasks, chunksize=1)


def _row(j):
    """float interface row block G~[G_j,:]; SHA1 recorded (returned to the parent, which checks all passes)."""
    if j not in _RC:
        if len(_RC) >= 3: _RC.pop(min(_RC))
        r = _S['ch'].row(j)
        h0 = _S['hashes'].get(j); h = hashlib.sha1(r.tobytes()).hexdigest()
        if h0 is not None and h0 != h: raise Fail("interface row %d not reproducible (BLAS non-determinism)" % j)
        _RC[j] = (r, h)
    return _RC[j]


def _chunks(m, k):
    k = max(1, min(k, m)); cut = np.linspace(0, m, k + 1).round().astype(int)
    return [(int(cut[i]), int(cut[i + 1])) for i in range(k) if cut[i + 1] > cut[i]]


def _p1(e):
    S = _S; el = Elem(S['L'], S['Lrad'], S['w'], S['elems'][e], S['Gi_of'][e], S['w'][S['Gi_of'][e]])
    Q, rW = el.Q, el.rW
    if S['store']:
        np.save(os.path.join(S['store'], 'Q%d.npy' % e), Q); np.save(os.path.join(S['store'], 'rW%d.npy' % e), rW)
        Q = rW = None
    return dict(P=el.P, Mrad=el.Mrad, q=el.q, dq=el.dq, deltaD=el.deltaD, Q=Q, rW=rW)


def _pif(chunk):
    """interface sweep on row blocks [i0, i1): gv, Fv >= |F_S| v and uF >= |F_S| w_G + sum_f |F_S Q*_f| w_f."""
    S = _S; ch = S['ch']; o = ch.off; m = ch.m; v = S['v']; wG = S['wG']; w = S['w']; E = S['E']
    Tb, Gp_of, elems = S['Tb'], S['Gp_of'], S['elems']
    out = {}; gv = {}; hs = {}
    kk = 3*max(ch.b) + 2
    for i in range(*chunk):
        win = {}
        for j in (i - 1, i, i + 1):
            if 0 <= j < m:
                r, h = _row(j); win[j] = r; hs[j] = h
                if j not in gv: gv[j] = nnmv(np.abs(r), v)
        gvf = lambda j: gv[j]
        js = [j for j in (i - 1, i, i + 1) if (i, j) in ch.A]
        Fr = np.zeros(ch.b[i])
        if SPLIT:     # F~ = I - S~_i. G~ by split residual in column chunks; |F~ - (I - S~ G~)| <= Err
            Acat = np.hstack([ch.A[(i, j)] for j in js]); Res = np.empty((ch.b[i], ch.nG)); Ev = np.zeros(ch.b[i])
            for c0 in range(0, ch.nG, CHUNK):
                c1 = min(ch.nG, c0 + CHUNK); Bc = np.zeros((ch.b[i], c1 - c0))
                lo, hi = max(c0, o[i]), min(c1, o[i + 1])
                if lo < hi: Bc[np.arange(lo, hi) - o[i], np.arange(lo, hi) - c0] = 1.0
                r_, er_ = resid_split(Bc, Acat, np.vstack([win[j][:, c0:c1] for j in js]))
                Res[:, c0:c1] = r_; Ev += er_ @ v[c0:c1]; del r_, er_, Bc
            del Acat
            Fr += up(Ev, ch.nG + 4)
        else:
            SG = sum(ch.A[(i, j)] @ win[j] for j in js)
            Res = -SG; Res[:, o[i]:o[i + 1]] += np.eye(ch.b[i]); del SG          # F~ = fl(I - S~ G~) (rows G_i)
            for j in js: Fr += (2*gam(kk))*nnmv(np.abs(ch.A[(i, j)]), gvf(j))
        Ra = np.abs(Res)
        # radius part: |F_S - F~| v  (rounding of F~, Srad, and the Q* rho_W part of S* - S~)
        for j in js: Fr += nnmv(ch.Ar[(i, j)], gvf(j))
        gvG = np.zeros(ch.nG)
        for j in gv: gvG[o[j]:o[j + 1]] = gv[j]
        for e in S['touch'][i]:
            gp = Gp_of[e]; t_ = nnmv(np.asarray(S['rWstore'](e)), gvG[gp]); Qa_ = np.abs(np.asarray(S['Qstore'](e)))
            loc = np.concatenate([[0], np.cumsum([ch.b[t] for t in Tb[e]])]).astype(int); a_ = Tb[e].index(i)
            sl = slice(loc[a_], loc[a_ + 1])
            Fr += up(nnmv(Qa_[sl], t_) + float(up((t_/w[elems[e]]).max(), 2))*S['dqv'][e][sl], 4)
        if DEBUG:
            vi = v[o[i]:o[i + 1]]; e_ = up(Ev, ch.nG + 4) if SPLIT else 0*vi
            sr = sum(nnmv(ch.Ar[(i, j)], gvf(j)) for j in js)
            print('Fv blk %d: |F~|v %.2e  split-err %.2e  Srad %.2e  Q*rhoW %.2e' % (i, (nnmv(Ra, v)/vi).max(),
                  (e_/vi).max(), (sr/vi).max(), ((Fr - e_ - sr)/vi).max()), flush=True)
        Fr = up(Fr, 3*E + 8)
        Fv_i = up(nnmv(Ra, v) + Fr, 3*E + 12)
        # uF: signed products F~ Q~_f (exact up to 2 gamma |F~||Q~_f| w_f), + |F~| (w_G + dq) + radius part
        if not UF:                      # uF := Fv  (then |Y|uF + c/(1-c)|Y|Fv = |Y|Fv/(1-c), the v1 radius)
            out[i] = (Fv_i, Fv_i); continue
        uf = nnmv(Ra, wG + S['dq'])
        for f in range(E):
            if not Tb[f]: continue
            gp = Gp_of[f]; Rf = Res[:, gp]
            uf += nnmv(np.abs(Rf @ np.asarray(S['Qstore'](f))), w[elems[f]]) \
                + (2*gam(len(gp) + 2))*nnmv(np.abs(Rf), S['qv'][f])
        uF_i = up(uf + Fr, 3*E + 12)
        out[i] = (Fv_i, uF_i)
    return out, {j: gv[j] for j in range(*chunk)}, hs


def _pg(chunk):
    """G rows: z[i][f] = |G~_i Q~_f| w_f (exact at this level) and T = z + |G~_i|(w_G + dq + uF) + c/(1-c)|G~_i| Fv."""
    S = _S; ch = S['ch']; o = ch.off; E = S['E']; w = S['w']; Tb, Gp_of = S['Tb'], S['Gp_of']
    res = []; hs = {}
    for i in range(*chunk):
        Gr, h = _row(i); hs[i] = h; Ga = np.abs(Gr)
        zi = {}
        for f in range(E):
            if not Tb[f]: continue
            gp = Gp_of[f]; Gf = Gr[:, gp]; Qf = np.asarray(S['Qstore'](f))
            zi[f] = up(nnmv(np.abs(Gf @ Qf), w[S['elems'][f]]) + (2*gam(len(gp) + 2))*nnmv(np.abs(Gf), S['qv'][f]), 4)
        T = nnmv(Ga, S['wG'] + S['dq'] + S['uF']) + S['cFr']*nnmv(Ga, S['Fv']) + sum(zi.values())
        T = up(T, 3*E + 8)
        rr = T/S['wG'][o[i]:o[i + 1]]; k = int(rr.argmax())
        res.append((i, zi, float(rr[k]), k, T if S.get('tvec') else None))
    return res, hs


def _p2(e):
    """element rows of element e (cheap far bound, then exact far pairs on rows above the shared running best)."""
    S = _S; L, Lrad, w, elems, Tb, Gp_of = S['L'], S['Lrad'], S['w'], S['elems'], S['Tb'], S['Gp_of']
    E = S['E']; ch = S['ch']; nG = ch.nG; z = S['z']; qv = S['qv']; near = S['near']; best_ = S['best']
    el = Elem(L, Lrad, w, elems[e], S['Gi_of'][e], w[S['Gi_of'][e]]); we = el.we; Wa = np.abs(el.W)
    hs = {}; nref = 0
    if not Tb[e]:
        T = up(nnmv(np.abs(el.Z), we) + nnmv(el.Eb, el.y), 4)
    else:
        rows = []
        for i in Tb[e]:
            r, h = _row(i); rows.append(r); hs[i] = h
        Grow = np.vstack(rows); del rows; Ga = np.abs(Grow)
        ge = Grow.shape[0]; kW = ge + 2
        nearf = [f for f in range(E) if Tb[f] and f != e and _hdist(Tb[e], Tb[f]) <= near]
        far = [f for f in range(E) if Tb[f] and f != e and f not in nearf]
        need = np.concatenate([Gp_of[f] for f in [e] + nearf]); cpos = np.full(nG, -1); cpos[need] = np.arange(len(need))
        K = el.W @ Grow[:, need]; Ka = np.abs(K)                      # fl(W~ G~[G_e, near])
        VW = S['VW']
        KV = np.zeros((len(we), VW.shape[1]))                        # |fl(W~ G~[G_e,:])| [w_G, dq, Fv, uF], chunked
        for c0 in range(0, nG, CHUNK):
            KV += np.abs(el.W @ Grow[:, c0:c0 + CHUNK]) @ VW[c0:c0 + CHUNK]
        KV = up(KV, nG + 4) + (2*gam(kW))*nnmv(Wa, nnmv(Ga, VW))     # >= |X~| [w_G, dq, Fv, uF],  X~ = W~ G~[G_e,:]
        # (1) diagonal block F = Z + K[:, G_e] Q_e
        ce = cpos[Gp_of[e]]; F = el.Z + K[:, ce] @ np.asarray(S['Qstore'](e))
        T = nnmv(np.abs(F), we) + (2*gam(len(ce) + 2))*nnmv(Ka[:, ce], qv[e]) \
            + (2*gam(kW))*nnmv(Wa, nnmv(Ga[:, Gp_of[e]], qv[e])); del F
        # (2) near pairs, exact
        for f in nearf:
            cf = cpos[Gp_of[f]]; Qf = np.asarray(S['Qstore'](f))
            T += nnmv(np.abs(K[:, cf] @ Qf), w[elems[f]]) + (2*gam(len(cf) + 2))*nnmv(Ka[:, cf], qv[f]) \
                 + (2*gam(kW))*nnmv(Wa, nnmv(Ga[:, Gp_of[f]], qv[f]))
        # (3) |X~| w_G ; (6) radius: |dZ| w_e + |dW| x + |X~| dq + |X~| uF + c/(1-c) |X~| Fv   (R3 form)
        cx = float(up((S['x'][Gp_of[e]]/S['wG'][Gp_of[e]]).max(), 2))
        rad = nnmv(el.Eb, el.y) + up(cx*el.yA, 4) + KV[:, 1] + KV[:, 3] + S['cFr']*KV[:, 2]
        if DEBUG:
            print('   e %d: main %.3e  Eb*y %.3e  cx*yA %.3e  X*dq %.3e  X*uF %.3e  c/(1-c) X*Fv %.3e' % (
                e, ((T + KV[:, 0])/we).max(), (nnmv(el.Eb, el.y)/we).max(), (cx*el.yA/we).max(),
                (KV[:, 1]/we).max(), (KV[:, 3]/we).max(), (S['cFr']*KV[:, 2]/we).max()))
        T += KV[:, 0] + rad
        # (5) far pairs: cheap
        zf = np.concatenate([up(sum((z[i][f] for f in far), np.zeros(ch.b[i])), len(far) + 4) for i in Tb[e]])
        Tc = up(T + nnmv(Wa, zf), 3*E + 12)
        with best_.get_lock(): b0 = best_.value
        if S.get('tvec'): b0 = -1.0                                # v3: every row exact (T is a per-row output)
        ref = np.where(Tc/we > b0)[0] if far else np.zeros(0, int)
        if len(ref):                                               # exact far pairs on the rows that matter
            nref = len(ref)
            Tr = T[ref].copy(); Wr = el.W[ref]; Wra = Wa[ref]
            for f in far:
                Yf = Grow[:, Gp_of[f]] @ np.asarray(S['Qstore'](f))     # fl(G~[G_e,G_f] Q~_f)   (g_e x n_f)
                Tr += nnmv(np.abs(Wr @ Yf), w[elems[f]]) + (2*gam(kW))*nnmv(Wra, nnmv(np.abs(Yf), w[elems[f]])) \
                      + (2*gam(len(Gp_of[f]) + 2))*nnmv(Wra, nnmv(Ga[:, Gp_of[f]], qv[f]))
            Tc[ref] = up(Tr, 3*E + 12)
        T = Tc
    rr = T/we; k = int(rr.argmax())
    with best_.get_lock():
        if rr[k] > best_.value: best_.value = float(rr[k])
    if DEBUG: print('e', e, 'rows refined %d/%d  max %.4e' % (nref, len(we), rr[k]), flush=True)
    return e, float(rr[k]), k, nref, len(we), hs, el.deltaD, (T if S.get('tvec') else None)


def worker_mem_GB(ne, g, nG, near=1):
    """per-worker working-set model (bytes/8): element (~8 ne^2), 3 interface rows + |.|, KV chunk, near products."""
    return 8*(11*ne**2 + 4*g*nG + 2*ne*CHUNK + ne*g*(2*near + 2) + 4*ne*g)/1e9


def certify2(L, parts, w=None, Lrad=None, near=1, store=None, verbose=False, workers=1, blas=None, mem_GB=None,
             rad_mode=None, tvec=False):
    """tvec (v3, 90 Sec.1): also return the componentwise vector T >= |L*^{-1}| w (out['T'], global index order);
    forces rad_mode 'inner' (the Neumann branch only yields a norm) and exact far pairs on EVERY element row.
    rad_mode (only with Lrad): 'outer' (default) = certify beta >= ||L^-1||_w for the float L, then
    ||L*^-1||_w <= beta/(1 - theta), theta = beta ||Lrad||_w < 1 (Neumann; 74 Sec.1.3), falling back to 'inner' if
    theta >= 1/2;  'inner' = Lrad threaded through Theorem 1 (v1);  'both' (default) = min of the two."""
    rad_mode = rad_mode or os.environ.get('CERTINV2_RADMODE', 'both')
    if Lrad is not None and rad_mode in ('outer', 'both') and not tvec:
        kw = dict(near=near, store=store, verbose=False, workers=workers, blas=blas, mem_GB=mem_GB, rad_mode='inner')
        wv = np.ones(L.shape[0]) if w is None else np.asarray(w, float)
        Lr = sp.csr_matrix(Lrad); assert Lr.data.min(initial=0) >= 0 and np.all(np.isfinite(Lr.data))
        rn = float(up((up(abs(Lr) @ wv, int(np.diff(Lr.indptr).max(initial=0)) + 2)/wv).max(), 4))   # >= ||Lrad||_w
        o0 = certify2(L, parts, w, None, **kw)
        th = float(up(o0['bound']*rn, 2))
        out = dict(o0); out.update(rad_mode='outer', bound_float_L=o0['bound'], Lrad_w=rn, theta=th)
        if th < 0.5:
            out['bound'] = float(up(o0['bound']/(1 - th), 4))
        else:
            out['bound'] = float('inf')
        if rad_mode == 'both' or th >= 0.5:
            o1 = certify2(L, parts, w, Lrad, **kw)
            if o1['bound'] < out['bound']:
                o1.update(rad_mode='inner', theta=th, bound_outer=out['bound']); out = o1
            else:
                out['bound_inner'] = o1['bound']
        if verbose: print(json.dumps(out), flush=True)
        return out
    t0 = time.time()
    L = sp.csr_matrix(L); n = L.shape[0]
    w = np.ones(n) if w is None else np.asarray(w, float); assert np.all(w > 0) and np.all(np.isfinite(w))
    if not np.all(np.isfinite(L.data)): raise ValueError("non-finite L")
    if Lrad is not None:
        Lrad = sp.csr_matrix(Lrad); assert Lrad.data.min(initial=0) >= 0 and np.all(np.isfinite(Lrad.data))
    elems, gblk = parts['elems'], parts['iface']
    E, m = len(elems), len(gblk)
    Gall = np.concatenate(gblk); nG = len(Gall)
    cover = np.concatenate(list(elems) + [Gall]); assert len(cover) == n and len(np.unique(cover)) == n, "not a partition"
    pos = np.full(n, -1); pos[Gall] = np.arange(nG)                # global index -> position in G ordering
    blk_of = np.full(n, -1)
    for i, g in enumerate(gblk): blk_of[g] = i
    lab = np.full(n, -1)
    for e, I in enumerate(elems): lab[I] = e
    Cc = L.tocoo()
    li, lj = lab[Cc.row], lab[Cc.col]
    assert not np.any((li >= 0) & (lj >= 0) & (li != lj) & (Cc.data != 0)), "interiors of different elements couple"
    if Lrad is not None:
        Cr_ = Lrad.tocoo(); assert not np.any((lab[Cr_.row] >= 0) & (lab[Cr_.col] >= 0) & (lab[Cr_.row] != lab[Cr_.col])
                                              & (Cr_.data != 0)), "Lrad couples interiors of different elements"
        br_, bc_ = blk_of[Cr_.row], blk_of[Cr_.col]
        assert not np.any((br_ >= 0) & (bc_ >= 0) & (np.abs(br_ - bc_) > 1) & (Cr_.data != 0)), "Lrad breaks the chain"
    bi, bj = blk_of[Cc.row], blk_of[Cc.col]
    assert not np.any((bi >= 0) & (bj >= 0) & (np.abs(bi - bj) > 1) & (Cc.data != 0)), "interface not a chain"
    del Cc, li, lj
    Lc = L.tocsc()
    Tb = []
    for e, I in enumerate(elems):
        sub = L[I]; cols = np.unique(sub.indices[sub.data != 0]); rows = Lc[:, I]
        rws = np.unique(rows.indices[rows.data != 0])
        tb = sorted(set(blk_of[cols][blk_of[cols] >= 0]) | set(blk_of[rws][blk_of[rws] >= 0]))
        if Lrad is not None:
            s2 = Lrad[I]; tb = sorted(set(tb) | set(blk_of[s2.indices][blk_of[s2.indices] >= 0]))
        assert len(tb) == 0 or tb[-1] - tb[0] <= 1, "element %d touches non-adjacent interface blocks %s" % (e, tb)
        Tb.append(tb)
    del Lc
    wG = w[Gall]
    Gi_of = [np.concatenate([gblk[i] for i in Tb[e]]) if Tb[e] else np.zeros(0, int) for e in range(E)]
    Gp_of = [pos[g] for g in Gi_of]
    ch = Chain([len(g) for g in gblk]); o = ch.off
    # ---- worker count under the memory budget
    ne_max = max(len(I) for I in elems); g_max = max((len(g) for g in Gi_of), default=0)
    wm = worker_mem_GB(ne_max, g_max, nG, near)
    if mem_GB and workers > 1:
        workers = max(1, min(workers, int(mem_GB // max(wm, 1e-9))))
    for i in range(m):
        for j in (i - 1, i, i + 1):
            if 0 <= j < m:
                B = L[gblk[i]][:, gblk[j]]
                if B.nnz or i == j:
                    Am, Ar = ch.blk(i, j); Am += B.toarray()
                    if Lrad is not None: Ar += Lrad[gblk[i]][:, gblk[j]].toarray()
    _S.clear(); _RC.clear()
    _S.update(L=L, Lrad=Lrad, w=w, elems=elems, Gi_of=Gi_of, Gp_of=Gp_of, Tb=Tb, E=E, store=store, ch=ch, wG=wG,
              near=near, hashes={}, tvec=tvec)
    Tfull = np.full(n, np.nan) if tvec else None
    # ---- PASS 1: elements (parallel) -> merged in element order: S~, Srad, v, dq
    res1 = _map(_p1, list(range(E)), workers, blas)
    Qmem = {}; rWmem = {}; qv = []; dqv = []; stats = dict(deltaD=0.0)
    v = wG.copy(); dq = np.zeros(nG)
    for e, r in enumerate(res1):
        stats['deltaD'] = max(stats['deltaD'], r['deltaD'])
        gp = Gp_of[e]
        v[gp] += up(r['q'] + r['dq'], 2); dq[gp] += r['dq']
        loc = np.concatenate([[0], np.cumsum([ch.b[i] for i in Tb[e]])]).astype(int)
        for a_, i in enumerate(Tb[e]):
            for b_, j in enumerate(Tb[e]):
                Am, Ar = ch.blk(i, j)
                Am -= r['P'][loc[a_]:loc[a_ + 1], loc[b_]:loc[b_ + 1]]
                Ar += r['Mrad'][loc[a_]:loc[a_ + 1], loc[b_]:loc[b_ + 1]] + U*np.abs(Am)
        if store:
            Qmem[e] = np.load(os.path.join(store, 'Q%d.npy' % e), mmap_mode='r')
            rWmem[e] = np.load(os.path.join(store, 'rW%d.npy' % e), mmap_mode='r')
        else:
            Qmem[e] = r['Q']; rWmem[e] = r['rW']
        qv.append(r['q']); dqv.append(r['dq'])
    del res1
    for k in ch.Ar: ch.Ar[k] = up(ch.Ar[k], 3*E + 4)
    v = up(v, 2*E + 4); dq = up(dq, 2*E + 4)
    t1 = time.time()
    # ---- interface: Lemma R with u = v (c_F, x) and the R3 vector uF
    (ch.factor_lu if ROWS == 'lu' else ch.factor)()
    touch = [[e for e in range(E) if i in Tb[e]] for i in range(m)]
    _S.update(Qstore=Qmem.__getitem__, rWstore=rWmem.__getitem__, qv=qv, dqv=dqv, v=v, dq=dq, touch=touch)
    nch = min(m, max(1, 4*workers)) if workers > 1 else 1
    hashes = _S['hashes']

    def merge_h(hs):
        for j, h in hs.items():
            if hashes.setdefault(j, h) != h: raise Fail("interface row %d not reproducible (BLAS non-determinism)" % j)
    Fv = np.zeros(nG); uF = np.zeros(nG); gv = np.zeros(nG)
    for out, gvd, hs in _map(_pif, _chunks(m, min(m, workers)), workers, blas):   # contiguous: 2 extra rows per chunk
        merge_h(hs)
        for i, (a1, a2) in out.items(): Fv[o[i]:o[i + 1]] = a1; uF[o[i]:o[i + 1]] = a2
        for j, g_ in gvd.items(): gv[o[j]:o[j + 1]] = g_
    cF = float(up((Fv/v).max(), 2))
    if not cF < 1: raise Fail("Lemma R on S: c_F = %.3e >= 1" % cF)
    x = up(gv/(1 - cF), 4)                                      # x >= |S*^{-1}| v
    cFr = float(up(cF/(1 - cF), 4))
    t2 = time.time()
    # ---- PASS 2a: G rows (parallel over row-block chunks)
    _S.update(Fv=Fv, uF=uF, cFr=cFr, x=x)
    z = {}; best = 0.0; arg = None
    for res, hs in _map(_pg, _chunks(m, nch), workers, blas):
        merge_h(hs)
        for (i, zi, r_, k, Ti) in res:
            z[i] = zi
            if tvec: Tfull[gblk[i]] = Ti
            if r_ > best: best, arg = r_, ('G', i, k)
    # ---- PASS 2b: element rows (parallel over elements; shared running best, only ever increases)
    bestv = _mp.get_context('fork').Value('d', best)
    _S.update(z=z, best=bestv, VW=np.stack([wG, dq, Fv, uF], 1))
    nref = [0, 0]
    for (e, r_, k, nr, ne_, hs, dD, Te) in _map(_p2, list(range(E)), workers, blas):
        merge_h(hs)
        nref[0] += nr; nref[1] += ne_ if Tb[e] else 0
        if tvec: Tfull[elems[e]] = Te
        if r_ > best: best, arg = r_, ('I', e, k)
    bound = float(up(best, 4))
    _S.clear(); _RC.clear()
    out = dict(n=n, E=E, m=m, nG=nG, ne_max=ne_max, near=near, bound=bound, argmax=str(arg),
               rows_refined=nref[0], rows_elem=nref[1], workers=workers, worker_GB_model=wm,
               deltaD_max=stats['deltaD'], cF=cF, uF_over_Fv=float((uF/Fv).max()), t_pass1=t1 - t0, t_iface=t2 - t1,
               t_pass2=time.time() - t2, t=time.time() - t0, peak_GB=rss_gb(),
               peak_GB_children=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1e6)
    if tvec:
        assert np.all(np.isfinite(Tfull)) and np.all(Tfull >= 0), "T vector incomplete"
        out['T'] = Tfull
    if verbose: print(json.dumps({k_: v_ for k_, v_ in out.items() if k_ != 'T'}), flush=True)
    return out


def _bdist(A, B): return min(abs(a - b) for a in A for b in B)


def _hdist(A, B): return max(min(abs(a - b) for a in A) for b in B)   # every block of B within this of A


# ============================================================ v3: T-vectors, RHS enclosures, transpose, border (90)
def tvectors(L, parts, W, Lrad=None, **kw):
    """--wlist:  columns of T with T[:, c] >= |L*^{-1}| W[:, c]  (W > 0; one Theorem-1 run per column, 90 Sec.1.1).
    Returns (T (n x m), list of per-run json dicts without the T arrays)."""
    W = np.asarray(W, float); W = W[:, None] if W.ndim == 1 else W
    assert np.all(W > 0) and np.all(np.isfinite(W)), "weights must be > 0"
    T = np.empty_like(W); info = []
    for c in range(W.shape[1]):
        o = certify2(L, parts, W[:, c], Lrad, tvec=True, **kw)
        T[:, c] = o.pop('T'); info.append(o)
    return T, info


def _spresid(B, L, X):
    """r~ = fl(B - L X) (L sparse) and err >= |r~ - (B - L X)|  (classical bound: k = max row nnz)."""
    L = sp.csr_matrix(L); k = int(np.diff(L.indptr).max(initial=0))
    r = B - L @ X
    if not np.all(np.isfinite(r)): raise Fail("rhs residual not finite")
    La = abs(L)
    err = (2*gam(k + 2))*up(La @ np.abs(X), k + 2) + (2*U)*np.abs(r)
    return r, up(err, 4)


def solve_enclose(L, parts, B, Lrad=None, w0=None, transpose=False, Brad=None, T0=None, scalar=False, **kw):
    """--rhs (90 Lemma X):  X~ = float solve of L* X = B (L*^T X = B if transpose) and dX >= |L*^{-1} B - X~|.
    dX[:, c] = T(r_c + eta_c w0)  with r_c >= |B_c - L X~_c| + Lrad |X~_c| + Brad_c,  eta_c = 2^-50 max(r_c)/max(w0) (> 0).
    T0 (v22): a certified T0 >= |L*^{-1}| w0 (same L*, same transpose flag).  If Theorem 1 fails for the strongly
    non-uniform weight r_c + eta w0 (Lemma R constants depend on the weight), fall back to the scalar bound
    |L*^{-1}| r_c <= lam_c |L*^{-1}| w0 <= lam_c T0,  lam_c = max_i r_ci/w0_i  (valid since r_c <= lam_c w0).
    Brad (v22, 90 Thm B-rad): entrywise radius of the rhs: dX then bounds |L*^{-1} B* - X~| for EVERY B* in [B +- Brad]."""
    import scipy.sparse.linalg as spla
    L = sp.csr_matrix(L); Lr = None if Lrad is None else sp.csr_matrix(Lrad)
    if transpose:
        L = L.T.tocsr(); Lr = None if Lr is None else Lr.T.tocsr()
    B = np.asarray(B, float); B = B[:, None] if B.ndim == 1 else B
    n = L.shape[0]; w0 = np.ones(n) if w0 is None else np.asarray(w0, float)
    lu = spla.splu(L.tocsc(), permc_spec='COLAMD')
    X = lu.solve(B)
    r, er = _spresid(B, L, X); X = X + lu.solve(r)               # one refinement step (untrusted; tightness only)
    r, er = _spresid(B, L, X)
    R = up(np.abs(r) + er, 2)
    if Lr is not None:
        kr = int(np.diff(Lr.indptr).max(initial=0)); R = up(R + up(Lr @ np.abs(X), kr + 2), 2)
    if Brad is not None:
        Brad = np.asarray(Brad, float).reshape(B.shape); assert np.all(Brad >= 0); R = up(R + Brad, 1)
    eta = np.maximum(R.max(0), TINY*1e10)*2.0**-50/float(w0.max())
    Wt = R + eta[None, :]*w0[:, None]
    try:
        if scalar: raise Fail("scalar mode requested")
        dX, info = tvectors(L, parts, Wt, Lr, **kw); mode = 'weighted'
    except Fail as e:
        if T0 is None: raise
        lam = np.array([float(up((Wt[:, c]/w0).max(), 2)) for c in range(Wt.shape[1])])
        dX = up(np.asarray(T0, float)[:, None]*lam[None, :], 2); info = [dict(bound=None, fallback=str(e))]; mode = 'scalar'
    return X, dX, dict(mode=mode, max_dX=[float(v) for v in dX.max(0)], max_X=[float(v) for v in np.abs(X).max(0)],
                       max_resid=[float(v) for v in R.max(0)], runs=info)


def _arb_up(x):
    """float upper bound of an arb (>= every point of the ball)."""
    import flint
    v = float(x.upper().mid()); a = flint.arb(v)
    while not (a >= x.upper()): v = float(np.nextafter(v, np.inf)); a = flint.arb(v)
    return v


def border_certify(L, parts, UB, VB, CB, w=None, wb=None, Lrad=None, Urad=None, Vrad=None, Crad=None, **kw):
    """--border (90 Theorem B):  M* = [[L*, UB], [VB, CB]]  (UB n x b, VB b x n, CB b x b; exact float data).
    Certifies L* (Theorem 1, T-vector mode), encloses W = L*^{-1} UB and Lam = VB L*^{-1} (--rhs, --transpose),
    encloses the Schur complement s = CB - VB W in arb and inverts it rigorously.  Then M* is invertible and
       |M*^{-1}| [w; wb] <= [ T + (|W~| + dW) Sig (|Lam~| w + dLam w + wb) ;  Sig (|Lam~| w + dLam w + wb) ],
    Sig >= |s^{-1}| entrywise.  v22 (90 Thm B-rad): Urad/Vrad/Crad >= 0 entrywise radii of the border data; the
    conclusions then hold for every M* with U* in [UB +- Urad], V* in [VB +- Vrad], C* in [CB +- Crad].  Returns dict(bound, s_mid, s_rad, sinv_abs_up, TB (n + b), ...)."""
    import flint
    L = sp.csr_matrix(L); n = L.shape[0]
    UB = np.asarray(UB, float).reshape(n, -1); b = UB.shape[1]
    VB = np.asarray(VB, float).reshape(b, n); CB = np.asarray(CB, float).reshape(b, b)
    w = np.ones(n) if w is None else np.asarray(w, float); wb = np.ones(b) if wb is None else np.asarray(wb, float)
    assert np.all(w > 0) and np.all(wb > 0)
    Ur = np.zeros((n, b)) if Urad is None else np.asarray(Urad, float).reshape(n, b)
    Vr = np.zeros((b, n)) if Vrad is None else np.asarray(Vrad, float).reshape(b, n)
    Cr = np.zeros((b, b)) if Crad is None else np.asarray(Crad, float).reshape(b, b)
    assert np.all(Ur >= 0) and np.all(Vr >= 0) and np.all(Cr >= 0)
    t0 = time.time()
    # (i) Theorem 1 on L* with the proof weight, T-vector
    T, i0 = tvectors(L, parts, w, Lrad, **kw); T = T[:, 0]
    # (ii) W = L*^{-1} UB,  (iii) Lam^T = L*^{-T} VB^T
    Wt, dW, iW = solve_enclose(L, parts, UB, Lrad, w0=w, Brad=(Ur if Urad is not None else None), T0=T, **kw)
    TT = None
    try:
        Lt, dL, iL = solve_enclose(L, parts, VB.T, Lrad, w0=w, transpose=True, Brad=(Vr.T if Vrad is not None else None), **kw)
    except Fail:                                    # scalar fallback needs T^T >= |L*^{-T}| w: one transpose run
        TT, _ = tvectors(L.T.tocsr(), parts, w, None if Lrad is None else sp.csr_matrix(Lrad).T.tocsr(), **kw)
        Lt, dL, iL = solve_enclose(L, parts, VB.T, Lrad, w0=w, transpose=True, Brad=(Vr.T if Vrad is not None else None),
                                   T0=TT[:, 0], **kw)
    # (iv) s = CB - VB W  in [s~ +- srad]
    s_t = CB - VB @ Wt
    VBa = np.abs(VB)
    srad = (2*gam(n + 2))*up(VBa @ np.abs(Wt) + np.abs(CB), n + 2) + (2*U)*np.abs(s_t) + up(VBa @ dW, n + 2)
    if Urad is not None or Vrad is not None or Crad is not None:     # |C*-C| + |V*-V||W*| (|W*| <= |W~| + dW)
        srad = srad + Cr + up(Vr @ up(np.abs(Wt) + dW, 1), n + 2)
    srad = up(srad, 4)
    S = flint.arb_mat([[flint.arb(float(s_t[i, j]), float(srad[i, j])) for j in range(b)] for i in range(b)])
    try:
        Si = S.inv()
    except ZeroDivisionError:
        raise Fail("border: Schur complement s not certified invertible (ball contains a singular matrix)")
    Sig = np.array([[_arb_up(abs(Si[i, j])) for j in range(b)] for i in range(b)])
    # (v) the bordered bound
    lw = up(np.abs(Lt).T @ w + dL.T @ w, n + 3) + wb                     # >= |Lam| w + wb   (b)
    sl = up(Sig @ lw, b + 2)                                             # border rows
    Wa = up(np.abs(Wt) + dW, 1)
    Tf = up(T + up(Wa @ sl, b + 2), 2)                                   # field rows
    TB = np.concatenate([Tf, sl])
    bound = float(up((TB/np.concatenate([w, wb])).max(), 2))
    smid = [[float(S[i, j].mid()) for j in range(b)] for i in range(b)]
    return dict(n=n, b=b, bound=bound, bound_L=float(up((T/w).max(), 2)), s_mid=smid,
                s_rad=srad.tolist(), sinv_abs_up=Sig.tolist(),
                s_arb=[[str(S[i, j]) for j in range(b)] for i in range(b)],
                enclose_modes=[iW['mode'], iL['mode']], max_dW=iW['max_dX'], max_W=iW['max_X'], max_dLam=iL['max_dX'], max_Lam=iL['max_X'],
                t=time.time() - t0, TB=TB, W=Wt, dW=dW, Lam=Lt.T, dLam=dL.T)


def gamma_galerkin(K, M, E, p, seed=0, Omega=0.8):
    """sandbox gamma enclosure (90 Sec.3): Galerkin k = 1 time-mean block L1 (gal_jac.time_mean_block, synthetic
    gal_jac.State), realified; u1 = dR_1/dOmega, phase row phi1 (dphase = Im(p . dc) = [Im p, Re p] . [a; b]).
    The arrowhead [[L1, u1], [-phi1^T, 1]] has Schur complement s = 1 + phi1^T L1^{-1} u1 = gamma (Theorem B).
    Partition: one element = all bubble dofs, one interface block = all vertex/trace dofs (the Galerkin block is not a
    radial chain: the Stokes pairing couples non-adjacent nodes; m = 1 is the dense-interface case of Theorem 1)."""
    here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, 'gal'))
    import gal_jac as J, gal_core as gc
    from gal_basis import RadialBasis, uniform_geometric
    core = gc.Core(RadialBasis(uniform_geometric(E), p), K, M)
    st = J.State(core=core, seed=seed, Omega=Omega)
    nj = st.nj; nm = st.nm
    L1 = J.time_mean_block(st, 1).tocsr(); bvec, pvec = J.border(st)
    u = bvec.reshape(st.nk, -1)[1]; ph = pvec.reshape(st.nk, -1)[1]
    Lr = realify(L1); n = Lr.shape[0]
    UB = np.concatenate([u.real, u.imag])[:, None]; VB = -np.concatenate([ph.imag, ph.real])[None, :]
    isv = np.zeros(nj, bool)
    for (_, _), j in core.basis.vertex_idx.items(): isv[j] = True
    isv[np.asarray(core.basis.trace_idx)] = True
    jr = np.arange(n) % nj
    parts = dict(elems=[np.where(~isv[jr])[0]], iface=[np.where(isv[jr])[0]])
    gf_ = 1.0 - float((VB @ np.linalg.solve(Lr.toarray(), UB))[0, 0])
    o = border_certify(Lr, parts, UB, VB, np.array([[1.0]]), near=0)
    import flint
    g = flint.arb(o['s_mid'][0][0], o['s_rad'][0][0])
    o.update(gamma_float=gf_, excl0=bool(not g.contains(0)), gamma_low=float(abs(g).lower().mid()),
             nm=nm, nj=nj)
    return o


def drag_k0_galerkin(seed=None, size=(4, 8, 6), Re=65.0, rad=True, seed_Re=True):
    """v22 (90 Sec.3b): the Galerkin k = 0 time-mean block with the drag border, certified by Theorem B(-rad).
    gal_bc eliminates D inside the trace rows: L0^D = L0 + U V (U = d rows/dD on ring row A, m != 0; V = drag
    functional).  Here L0 (D NOT eliminated) is formed by gal_jac.block with bordered_k0 stubbed to zero, and
       M_D = [[L0, U], [-V, 1]]   (rows: field eq. L0 c + U D = f;  drag eq. D - V c = 0),
    whose Schur complement is s_D = 1 + V L0^{-1} U  (det L0^D = det L0 * s_D).  Complex-linear, realified (b = 2).
    seed: npz from b8_seed.py (key c0 (2M+1, n)); None -> zero perturbation (base flow only).
    rad: pass Urad = Vrad = 4u|.| (illustrates the radius path; the float U, V are then only needed to 2 ulp)."""
    here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, 'gal'))
    import gal_jac as J, gal_core as gc, gal_bc as bc
    E, p, M = size
    if seed_Re and seed is not None and 'Re' in np.load(seed).files: Re = float(np.load(seed)['Re'])   # block about the seed's own Re
    core = gc.Core(gc.make_basis(E, p), 0, M, nu=2.0/Re)
    nj = core.n; nm = 2*M + 1
    c = np.zeros((1, nm, nj), complex)
    if seed is not None:
        z = np.load(seed); c0 = z['c0']; assert c0.shape == (nm, nj), (c0.shape, nm, nj); c[0] = c0
    LD = J.block(core, c, 0.0, 0, 0).tocsr()
    orig = bc.bordered_k0
    bc.bordered_k0 = lambda core_, eps=1.0: tuple(np.zeros_like(a) for a in orig(core_, eps))
    try:
        L0 = J.block(core, c, 0.0, 0, 0).tocsr()
    finally:
        bc.bordered_k0 = orig
    Uc, Vc = orig(core); ti0 = int(np.asarray(core.basis.trace_idx)[0])
    u = np.zeros(nm*nj, complex); v = np.zeros(nm*nj, complex)
    for mo in range(nm):
        if mo != M: u[mo*nj + ti0] = Uc[mo, ti0]          # gal_jac: GA[M] = 0 (flux row keeps its Galerkin row)
    v[:] = Vc.ravel()
    chk = abs(LD - L0 - sp.csr_matrix(np.outer(u, v))).max() / max(abs(LD).max(), 1e-300)
    Lr = realify(L0); n = Lr.shape[0]
    UB = np.block([[u.real[:, None], -u.imag[:, None]], [u.imag[:, None], u.real[:, None]]])
    VB = -np.block([[v.real[None, :], -v.imag[None, :]], [v.imag[None, :], v.real[None, :]]])
    isv = np.zeros(nj, bool)
    for (_, _), j in core.basis.vertex_idx.items(): isv[j] = True
    isv[np.asarray(core.basis.trace_idx)] = True
    jr = np.arange(n) % nj
    parts = dict(elems=[np.where(~isv[jr])[0]], iface=[np.where(isv[jr])[0]])
    L0d = L0.toarray()
    sf = 1.0 + complex(v @ np.linalg.solve(L0d, u))
    sv = np.linalg.svd(L0d, compute_uv=False); svD = np.linalg.svd(LD.toarray(), compute_uv=False)
    kw = dict(Urad=4*U*np.abs(UB), Vrad=4*U*np.abs(VB)) if rad else {}
    o = border_certify(Lr, parts, UB, VB, np.eye(2), near=0, **kw)
    import flint
    S = [[flint.arb(o['s_mid'][i][j], o['s_rad'][i][j]) for j in range(2)] for i in range(2)]
    sre, sim = S[0][0], S[1][0]                          # realify(s) = [[Re, -Im], [Im, Re]]
    mod2 = sre*sre + sim*sim
    o.update(sD_float=[sf.real, sf.imag], sD_re=str(sre), sD_im=str(sim), sD_abs_low=max(float(mod2.lower().mid()), 0.0)**0.5 * (1 - 1e-12),
             excl0=bool(not mod2.contains(0)), Re=Re, elim_check=float(chk), nj=nj, nm=nm,
             smin_L0=float(sv[-1]), smin2_L0=float(sv[-2]), smin_L0D=float(svD[-1]),
             realify_consistent=bool(abs(o['s_mid'][0][0] - o['s_mid'][1][1]) <= o['s_rad'][0][0] + o['s_rad'][1][1] and
                                     abs(o['s_mid'][1][0] + o['s_mid'][0][1]) <= o['s_rad'][1][0] + o['s_rad'][0][1]))
    return o


# ============================================================ Fix(S) reduction
def fixs_reduce(L, perm, sign, Lrad=None, w=None):
    """Signed-permutation symmetry P x = s * x[perm] (involution), P L* P = L*.  Fix(P) is parametrised by one
    representative j per orbit {j, perm[j]} (x_perm[j] = s_j x_j), dropping fixed points with s_j = -1.
    Returns L+ (rep x rep), Lrad+, w+, reps.  If w is P-invariant, ||x||_w = ||x_reps||_{w+} on Fix(P) and
    ||(L*|Fix)^{-1}||_w = ||(L*_+)^{-1}||_{w+} exactly."""
    n = L.shape[0]; perm = np.asarray(perm); sign = np.asarray(sign, float)
    assert np.all(perm[perm] == np.arange(n)) and np.all(sign[perm]*sign == 1)
    reps = np.array([j for j in range(n) if (j < perm[j]) or (j == perm[j] and sign[j] > 0)])
    if w is not None: assert np.allclose(w[perm], w, rtol=0, atol=0), "weights not P-invariant"
    L = sp.csr_matrix(L)
    pair = perm[reps] != reps
    Ecols = sp.csr_matrix((np.ones(len(reps)), (reps, np.arange(len(reps)))), shape=(n, len(reps)))
    Ecols = Ecols + sp.csr_matrix((sign[perm[reps]][pair], (perm[reps][pair], np.arange(len(reps))[pair])),
                                  shape=(n, len(reps)))
    Lp = (L[reps] @ Ecols).tocsr()                  # one addition per entry: radius u|.| + input radii
    Rp = abs(Lp)*(2*U)
    if Lrad is not None: Rp = Rp + (sp.csr_matrix(Lrad)[reps] @ abs(Ecols))*(1 + 4*U)
    return Lp, Rp.tocsr(), (None if w is None else w[reps]), reps


def realify(B):
    return sp.bmat([[B.real, -B.imag], [B.imag, B.real]], format='csr')


# ============================================================ test operators
def synth_chain(E, q, m_ang, seed=0, pe=0.4, diag=4.0):
    """radial nodes (E elements of q interior nodes, E-1 interface nodes), each an m_ang-vector; node blocks dense."""
    rng = np.random.default_rng(seed); R = E*q + (E - 1)
    blocks = {}
    for r in range(R):
        x = r/R
        blocks[(r, r)] = (diag + 2*x)*np.eye(m_ang) + (0.8/np.sqrt(m_ang))*rng.standard_normal((m_ang, m_ang)) \
            + np.diag(np.linspace(0, 1, m_ang))
        if r + 1 < R:
            blocks[(r, r + 1)] = -(1 + pe)*np.eye(m_ang) + (0.1/np.sqrt(m_ang))*rng.standard_normal((m_ang, m_ang))
            blocks[(r + 1, r)] = -(1 - pe)*np.eye(m_ang) + (0.1/np.sqrt(m_ang))*rng.standard_normal((m_ang, m_ang))
    L = sp.bmat([[blocks.get((r, t)) if abs(r - t) <= 1 else None for t in range(R)] for r in range(R)], format='csr')
    node = lambda r: np.arange(r*m_ang, (r + 1)*m_ang)
    elems = [np.concatenate([node(e*(q + 1) + k) for k in range(q)]) for e in range(E)]
    iface = [node(e*(q + 1) + q) for e in range(E - 1)]
    th = np.linspace(0, 1, m_ang); w = np.concatenate([(1 + 3*r/R)*(1 + th) for r in range(R)])
    return L, dict(elems=elems, iface=iface), w


def se_block(k=1, Ne=(8,)*6, Np=33, fix=True, orbit=None, N0=(24, 25, 2), a0=0.3, rb=None):
    """a REAL radial spectral-element harmonic block (PcHarmSE, 34) about the N24 orbit prolonged to the SE grid;
    Fix(S)-reduced (via fixs_reduce, NOT the orthonormal Q of PcHarmSE) and realified; partition by radial node."""
    here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, '/root/cyl/prod')
    import spec_core_se as SE, spec_core, spec_newton as SN
    x0 = np.load(orbit or '/root/cyl/prod/orbit65_N24_Np25_K2.npy')
    if orbit and orbit.endswith('_se.npy'):          # already on the target SE grid (pod: se_newton output)
        S = SE.SpecSE(list(Ne), Np, N0[2], rb=rb, basis='r', amap='const', a0=a0); x = x0
    else:
        A = spec_core.Spec(*N0); A.set_conj(on=False)
        S = SE.SpecSE(list(Ne), Np, N0[2], rb=rb, basis='r', amap='const', a0=a0); x = SN.S_proj(S, SE.prolong(A, x0, S))
    S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
    ph = np.ones(S.Nx*S.Np, complex)/np.sqrt(S.Nx*S.Np)
    pc = SE.PcHarmSE(S, None, x, 'fixRe', 0.0, ph, 65.0, parity=False)
    B = pc.blocks[k].tocsr(); Nx = S.Nx
    nc = B.shape[0]; f_, rem = np.divmod(np.arange(nc), Nx*Np); ri, j = np.divmod(rem, Np)
    if fix:
        perm = f_*Nx*Np + ri*Np + ((-j) % Np); sg = -(-1)**(k % 2)
        Bp, Rp, _, reps = fixs_reduce(B.real, perm, np.full(nc, float(sg)))
        Bi, Ri, _, _ = fixs_reduce(B.imag, perm, np.full(nc, float(sg)))
        Bc = (Bp + 1j*Bi).tocsr(); Rc = (Rp + Ri).tocsr(); rnode = ri[reps]
    else:
        Bc = B; Rc = None; rnode = ri
    Lr = realify(Bc)
    Rr = None if Rc is None else sp.bmat([[Rc, Rc], [Rc, Rc]], format='csr')
    rnode = np.concatenate([rnode, rnode]); ncr = Lr.shape[0]
    ifnodes = sorted(set(sum([list(p) for p in S.iface], [])))
    iface = [np.where(np.isin(rnode, list(p)))[0] for p in S.iface]
    elems = []
    for (i0, i1, _, _) in S.elems:
        elems.append(np.where((rnode >= i0) & (rnode < i1) & ~np.isin(rnode, ifnodes))[0])
    return Lr, Rr, dict(elems=elems, iface=iface), S


# ============================================================ self-tests
def _mono(L, w, Lrad=None):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import certinv as C
    return C.certify(sp.csr_matrix(L), w=w, Lrad=Lrad, fac='dense', chunk=256)


def _true(L, w):
    Li = np.linalg.inv(L.toarray()); return float(((np.abs(Li)*w[None, :]).sum(1)/w).max())


def selftest(which):
    if which == 'synth':
        for (E, q, ma, pe) in [(3, 6, 24, 0.4), (6, 8, 30, 0.4), (8, 6, 30, 0.9)]:
            L, P, w = synth_chain(E, q, ma, pe=pe); tr = _true(L, w); mono = _mono(L, w)
            s = "E=%d n=%d pe=%.1f  true %.6f  certinv %.6f |" % (E, L.shape[0], pe, tr, mono['inv_bound'])
            for d in (0, 1, 2, 99):
                c = certify2(L, P, w, near=d); s += " d=%d %.6f (x%.4f)" % (d, c['bound'], c['bound']/tr)
                assert c['bound'] >= tr*(1 - 1e-12)
            print(s, flush=True)
        # with an enclosure radius
        L, P, w = synth_chain(6, 8, 30); Lr = abs(L)*1e-10
        c = certify2(L, P, w, Lrad=Lr, near=99); mono = _mono(L, w, Lr)
        print("with Lrad=1e-10|L|: certinv2 %.8f  certinv %.8f" % (c['bound'], mono['inv_bound']), flush=True)
    elif which == 'split':     # resid_split vs exact rational arithmetic (the Ozaki exactness + error bound)
        from fractions import Fraction as Fr_
        rng = np.random.default_rng(1); worst = 0.0
        for (p, k, q, dyn) in [(7, 5, 6, 0), (9, 40, 7, 8), (6, 300, 5, 30), (5, 1100, 4, 3), (4, 64, 4, 100), (4, 30, 4, 160)]:
            A = rng.standard_normal((p, k))*10.0**rng.uniform(-dyn, dyn, (p, k))
            X = rng.standard_normal((k, q))*10.0**rng.uniform(-dyn, dyn, (k, q))
            A[0, :3] = 0.0; X[:, 0] = 0.0 if q > 2 else X[:, 0]
            B = A @ X*(1 + 1e-9*rng.standard_normal((p, q)))
            r, err = resid_split(B, A, X)
            for i in range(p):
                for j in range(q):
                    ex = Fr_(B[i, j]) - sum(Fr_(A[i, l])*Fr_(X[l, j]) for l in range(k))
                    d = abs(ex - Fr_(r[i, j]))
                    assert d <= Fr_(err[i, j]), (p, k, q, i, j, float(d), err[i, j])
                    if err[i, j] > 0: worst = max(worst, float(d/Fr_(err[i, j])))
            e0 = (2*gam(k))*(np.abs(A) @ np.abs(X))
            print("split p=%d k=%d q=%d dyn=1e%d: exact error <= bound everywhere; median bound/(2 gamma_k |A||X|) = %.1e"
                  % (p, k, q, dyn, np.median(err/np.maximum(e0, 1e-300))), flush=True)
        print("worst (true error)/bound = %.3f" % worst)
    elif which == 'par':       # workers = 1 vs 2: every output identical
        for (E, q, ma) in [(8, 6, 30), (12, 8, 24)]:
            L, P, w = synth_chain(E, q, ma, pe=0.9)
            c1 = certify2(L, P, w, near=1, workers=1); c2 = certify2(L, P, w, near=1, workers=2, blas=1)
            same = c1['bound'] == c2['bound'] and c1['cF'] == c2['cF']
            print("par E=%d n=%d: w1 %.17g (%.1fs)  w2 %.17g (%.1fs)  identical %s  refined %d vs %d" % (
                E, L.shape[0], c1['bound'], c1['t'], c2['bound'], c2['t'], same, c1['rows_refined'], c2['rows_refined']))
            assert same
    elif which == 'arb':
        import flint; flint.ctx.prec = 160
        L, P, w = synth_chain(3, 5, 12, pe=0.6); n = L.shape[0]
        La = flint.arb_mat(L.toarray().tolist()).inv()
        ex = max(float(sum((abs(La[i, j])*flint.arb(w[j]) for j in range(n)), flint.arb(0)).mid())/w[i] for i in range(n))
        for d in (0, 99):
            c = certify2(L, P, w, near=d)
            print("arb n=%d exact ||L^-1||_w = %.12f   certinv2(d=%d) %.12f  ratio-1 = %.2e  RIGOROUS %s"
                  % (n, ex, d, c['bound'], c['bound']/ex - 1, c['bound'] >= ex*(1 + 1e-14)), flush=True)
            assert c['bound'] >= ex*(1 + 1e-14)
    elif which == 'se':
        for k in (0, 1, 2):
            t = time.time(); L, R, P, S = se_block(k); n = L.shape[0]; te = time.time() - t
            rng = np.random.default_rng(5)
            for wn, w in (('w=1', np.ones(n)), ('w=rand', None)):
                if w is None:   # random weights constant on (field, radial node): P-invariant by construction
                    w = 10**rng.uniform(-1, 1, n)
                mono = _mono(L, w, R); s = "SE k=%d n=%d (Fix(S), realified; E=%d, nG=%d) %s  certinv %.6e |" % (
                    k, n, len(P['elems']), sum(len(g) for g in P['iface']), wn, mono['inv_bound'] or np.nan)
                for d in (0, 1, 99):
                    try:
                        c = certify2(L, P, w, Lrad=R, near=d); s += " d=%d %.6e (x%.4f, %.1fs)" % (
                            d, c['bound'], c['bound']/mono['inv_bound'], c['t'])
                    except Fail as ex: s += " d=%d FAIL(%s)" % (d, ex)
                print(s, "[extract %.0fs, certinv %.1fs]" % (te, mono['t_factor'] + mono['t_cert']), flush=True)
    elif which == 'fixs':
        k = 1; L, R, P, S = se_block(k, Ne=(6,)*4, Np=17, fix=True); Lf, _, Pf, _ = se_block(k, Ne=(6,)*4, Np=17, fix=False)
        n, nf = L.shape[0], Lf.shape[0]
        print("Fix(S): full n=%d  reduced n=%d" % (nf, n))
        # (a) on Fix(S) vectors the reduced inverse is the restriction: solve on random Fix vectors
        tr_red = _true(L, np.ones(n)); tr_full = _true(Lf, np.ones(nf))
        c = certify2(L, P, np.ones(n), Lrad=R, near=99)
        print("  ||(B|Fix)^-1||_inf (float) %.6e <= ||B^-1||_inf (float) %.6e ; certinv2 on reduced %.6e (x%.5f)"
              % (tr_red, tr_full, c['bound'], c['bound']/tr_red), flush=True)
    elif which == 'scale':
        print("E  n  nG  ne | certinv2 t/s peakGB bound | certinv(dense) t/s | ratio")
        for E in (4, 8, 16, 32):
            import subprocess
            o = subprocess.run([sys.executable, __file__, '_one', str(E)], capture_output=True, text=True)
            print(o.stdout.strip(), o.stderr.strip()[-300:], flush=True)
    elif which == 'border':    # v3 (90): T-vectors, --rhs, --transpose, --border against float and arb truth
        import flint; flint.ctx.prec = 200
        def arbinv(A):
            return flint.arb_mat(A.tolist()).inv()
        def arb_absw(Ai, w):
            n = Ai.nrows(); return [sum((abs(Ai[i, j])*flint.arb(w[j]) for j in range(Ai.ncols())), flint.arb(0)) for i in range(n)]
        # (a) small chain, arb-exact
        L, P, w = synth_chain(3, 5, 12, pe=0.6); n = L.shape[0]; La = arbinv(L.toarray())
        o = certify2(L, P, w, near=0, tvec=True); ex = arb_absw(La, w)
        ok = all(flint.arb(float(o['T'][i])) >= ex[i] for i in range(n))
        print("border(a) n=%d  T >= exact |L^-1|w componentwise (arb): %s   max T/exact = %.6f" % (
            n, ok, max(o['T'][i]/float(ex[i].mid()) for i in range(n))), flush=True); assert ok
        rng = np.random.default_rng(3); B = rng.standard_normal((n, 3))
        for tr in (False, True):
            X, dX, info = solve_enclose(L, P, B, w0=w, transpose=tr, near=0)
            Lx = arbinv(L.toarray().T) if tr else La
            okr = all(abs(sum((Lx[i, j]*flint.arb(B[j, c]) for j in range(n)), flint.arb(0)) - flint.arb(X[i, c]))
                      <= flint.arb(float(dX[i, c])) for i in range(n) for c in range(3))
            print("border(a) rhs transpose=%s: |L^-1 B - X~| <= dX (arb) %s  max dX %.2e  max|X| %.2e" % (
                tr, okr, dX.max(), np.abs(X).max()), flush=True); assert okr
        b = 2; UB = np.zeros((n, b)); UB[-12:, 0] = rng.standard_normal(12); UB[:, 1] = rng.standard_normal(n)
        VB = np.zeros((b, n)); VB[0, :12] = rng.standard_normal(12); VB[1] = rng.standard_normal(n)/n
        CB = np.array([[1.0, 0.0], [0.3, 0.0]]); wb = np.array([1.0, 2.0])
        ob = border_certify(L, P, UB, VB, CB, w, wb, near=0)
        M = np.block([[L.toarray(), UB], [VB, CB]]); Ma = arbinv(M); wf = np.concatenate([w, wb])
        exM = max(float(v.mid())/wf[i] for i, v in enumerate(arb_absw(Ma, wf)))
        sx = flint.arb_mat(CB.tolist()) - flint.arb_mat(VB.tolist())*(La*flint.arb_mat(UB.tolist()))
        oks = all(flint.arb(ob['s_mid'][i][j], ob['s_rad'][i][j]).contains(sx[i, j]) for i in range(b) for j in range(b))
        print("border(a) arrowhead n+b=%d: exact ||M^-1||_w %.10f  certified %.10f (x%.6f)  s-ball contains exact s: %s"
              % (n + b, exM, ob['bound'], ob['bound']/exM, oks), flush=True)
        assert ob['bound'] >= exM and oks
        # (b) larger chain with Lrad, float truth
        L, P, w = synth_chain(6, 8, 30); n = L.shape[0]; Lr = abs(L)*1e-10
        o = certify2(L, P, w, Lrad=Lr, near=1, tvec=True); Li = np.linalg.inv(L.toarray())
        tv = (np.abs(Li) @ w); print("border(b) n=%d Lrad=1e-10|L|: min T/true %.6f  max T/true %.6f  bound %.6f (true %.6f)" % (
            n, (o['T']/tv).min(), (o['T']/tv).max(), o['bound'], (tv/w).max()), flush=True)
        assert np.all(o['T'] >= tv*(1 - 1e-12))
        ot = certify2(L.T.tocsr(), P, w, Lrad=Lr.T.tocsr(), near=1)
        trT = float(((np.abs(Li.T)*w[None, :]).sum(1)/w).max())
        print("border(b) transpose: certified %.6f  true %.6f (x%.5f)" % (ot['bound'], trT, ot['bound']/trT), flush=True)
        assert ot['bound'] >= trT*(1 - 1e-12)
        UB = np.zeros((n, 1)); UB[-30:, 0] = 1.0; VB = np.zeros((1, n)); VB[0, :30] = 1.0/30; VB[0, -30:] = -5.0; CB = np.array([[1.0]])
        ob = border_certify(L, P, UB, VB, CB, w, None, Lrad=Lr, near=1)
        M = np.block([[L.toarray(), UB], [VB, CB]]); Mi = np.linalg.inv(M); wf = np.concatenate([w, [1.0]])
        trM = float(((np.abs(Mi)*wf[None, :]).sum(1)/wf).max()); sf = float(CB[0, 0] - (VB @ Li @ UB[:, 0])[0])
        print("border(b) D-type arrowhead: s = %s (float %.12f)  bound %.6f  true %.6f (x%.5f)  %.1fs" % (
            ob['s_arb'][0][0], sf, ob['bound'], trM, ob['bound']/trM, ob['t']), flush=True)
        assert ob['bound'] >= trM*(1 - 1e-12)
    elif which == 'borderrad':  # v22 (90 Thm B-rad): border-data radii + scalar fallback, arb truth on sampled data
        import flint; flint.ctx.prec = 200
        L, P, w = synth_chain(3, 5, 12, pe=0.6); n = L.shape[0]; Ld = L.toarray(); La = flint.arb_mat(Ld.tolist()).inv()
        rng = np.random.default_rng(11); b = 2
        UB = rng.standard_normal((n, b)); VB = rng.standard_normal((b, n))/n; CB = np.array([[1.0, 0.2], [0.0, 1.5]])
        Ur, Vr, Cr = 1e-6*np.abs(UB), 1e-6*np.abs(VB), 1e-6*np.ones((b, b)); wb = np.array([1.0, 3.0])
        ob = border_certify(L, P, UB, VB, CB, w, wb, Urad=Ur, Vrad=Vr, Crad=Cr, near=0)
        o0 = border_certify(L, P, UB, VB, CB, w, wb, near=0)
        wf = np.concatenate([w, wb]); worst = 0.0; ok = True
        for t in range(6):                   # corners/random points of the data box, exact arb check
            sg = (lambda sh: rng.choice([-1.0, 1.0], sh)) if t < 3 else (lambda sh: rng.uniform(-1, 1, sh))
            U_, V_, C_ = UB + sg(UB.shape)*Ur, VB + sg(VB.shape)*Vr, CB + sg(CB.shape)*Cr
            sx = flint.arb_mat(C_.tolist()) - flint.arb_mat(V_.tolist())*(La*flint.arb_mat(U_.tolist()))
            ok &= all(flint.arb(ob['s_mid'][i][j], ob['s_rad'][i][j]).contains(sx[i, j]) for i in range(b) for j in range(b))
            Mi = flint.arb_mat(np.block([[Ld, U_], [V_, C_]]).tolist()).inv()
            ex = max(float(sum((abs(Mi[i, j])*flint.arb(wf[j]) for j in range(n + b)), flint.arb(0)).mid())/wf[i] for i in range(n + b))
            ok &= ob['bound'] >= ex; worst = max(worst, ex)
        print("borderrad(a) radii 1e-6: s-balls contain s* at 6 sampled data points, bound %.8f >= max exact %.8f (x%.6f); "
              "no-radius bound %.8f; s_rad %.2e vs %.2e: %s" % (ob['bound'], worst, ob['bound']/worst, o0['bound'],
              max(max(r) for r in ob['s_rad']), max(max(r) for r in o0['s_rad']), ok), flush=True)
        assert ok and ob['bound'] >= o0['bound']
        T0 = certify2(L, P, w, near=0, tvec=True)['T']; B = rng.standard_normal((n, 3))
        X, dX, inf = solve_enclose(L, P, B, w0=w, T0=T0, scalar=True, near=0)
        okr = all(abs(sum((La[i, j]*flint.arb(B[j, c]) for j in range(n)), flint.arb(0)) - flint.arb(X[i, c]))
                  <= flint.arb(float(dX[i, c])) for i in range(n) for c in range(3))
        print("borderrad(b) scalar fallback (lam*T0): |L^-1 B - X~| <= dX (arb) %s  mode %s  max dX %.2e" % (okr, inf['mode'], dX.max()),
              flush=True); assert okr and inf['mode'] == 'scalar'
    elif which == 'drag0':     # v22 (90 Sec.3b): s_D on the Galerkin k = 0 block, drag border, base flow (+ seed if present)
        sd = os.environ.get('B8_SEED')
        for seed, size in [(None, (4, 8, 6))] + ([(sd, tuple(int(v) for v in os.environ.get('B8_SIZE', '4,8,6').split(',')))] if sd else []):
            r = drag_k0_galerkin(seed, size)
            print("drag0 size=%s seed=%s Re=%.3f: n=%d  ||L0^-1||_inf <= %.4e  s_D in %s + i%s (float %.12f%+.3ei)  |s_D| >= %.8f  0 excluded %s  "
                  "||M_D^-1|| <= %.4e  elim %.1e  smin(L0) %.3e / %.3e  smin(L0^D) %.3e  modes %s  [%.1fs]" % (
                      size, seed, r['Re'], r['n'], r['bound_L'], r['sD_re'], r['sD_im'], r['sD_float'][0], r['sD_float'][1], r['sD_abs_low'],
                      r['excl0'], r['bound'], r['elim_check'], r['smin_L0'], r['smin2_L0'], r['smin_L0D'], r['enclose_modes'], r['t']), flush=True)
            assert r['excl0'] and r['realify_consistent'] and r['elim_check'] < 1e-13
    elif which == 'gamma':     # 90 Sec.3: gamma = 1 + phi_1^T L_1^{-1} u_1 on the Galerkin k = 1 block (gal_jac)
        for (K, M, E_, p_, seed, Om) in [(2, 4, 4, 10, 0, 0.8), (2, 6, 4, 12, 1, 0.8), (3, 6, 5, 10, 2, 0.45)]:
            r = gamma_galerkin(K, M, E_, p_, seed, Om)
            print("gamma K=%d M=%d E=%d p=%d seed=%d Om=%.2f: n=%d  ||L1^-1||_inf <= %.4e | gamma in %s  (float %.12f)  "
                  "0 excluded: %s  |gamma|_low = %.6e  ||[[L1,u1],[-phi1,1]]^-1|| <= %.4e  [%.1fs]" % (
                      K, M, E_, p_, seed, Om, r['n'], r['bound_L'], r['s_arb'][0][0], r['gamma_float'], r['excl0'],
                      r['gamma_low'], r['bound'], r['t']), flush=True)
            assert r['excl0']
    else:
        raise ValueError(which)


def _one(E, q=10, ma=40, mono=True):
    L, P, w = synth_chain(E, q, ma)
    c = certify2(L, P, w, near=1)
    s = "%3d %6d %5d %5d | %7.1f %.3f %.6f" % (E, L.shape[0], c['nG'], c['ne_max'], c['t'], c['peak_GB'], c['bound'])
    if mono and L.shape[0] <= 8000:
        m_ = _mono(L, w); s += " | %7.1f | x%.5f" % (m_['t_factor'] + m_['t_cert'], c['bound']/m_['inv_bound'])
    print(s)


# ============================================================ cost model
def model(n, s, E, near=1, rho=0.5, rate=0.13e12, rad=True):
    """Flop/memory model of certify2 on a radial chain (counts follow the implementation; 56 Sec.5).
    n = real DOF of the (Fix(S)-reduced, realified) block, s = real DOF per radial node, E elements,
    b = 2s (both interface copies; C^1 interface), m = E - 1, nG = m b, n_e = n/E - b, g = 2b per element,
    rho = fraction of element rows needing the exact far-pair refinement (measured 0.2-0.65 in the sandbox)."""
    b = 2*s; m = E - 1; nG = m*b; ne = n/E - b; g = 2*b
    if ne <= 0: return None
    sp_ = 4 if SPLIT else 0                                                  # v2 split residuals: +1 GEMM each for rhoW, rhoQ
    f_el = 6.7*ne**3 + ((16 if rad else 12) + sp_)*ne**2*g + (4 + (2 if SPLIT else 0))*ne*g**2
    f_elem = 2*E*f_el                                                         # pass 1 + pass 2 (recomputed)
    f_iface = 12*m*b**3 + 12*m**2*b**3 + (18 if SPLIT else 6)*m**2*b**3      # sweeps, ~3m row builds, m right-residual rows
    f_iface += (2*m*b*g*n if UF else 0)                                       # optional signed uF pass
    f_z = 2*m*b*g*n                                                           # G-row pass: G~_i[:,G_f] Q~_f for all f
    f_rows = E*(2*ne*g*nG + (2*near + 1)*2*ne**2*g + 2*ne*g*(2*near + 2)*b)   # |W G~|w_G, F + near pairs, K
    f_ref = rho*2*g*n*n + (2*g*g*n if rho > 0 else 0)                         # exact far pairs on refined rows
    flop = f_elem + f_iface + f_z + f_rows + f_ref
    GB = 8*((10 if SPLIT else 7)*ne**2 + 8*m*b**2 + 9*b*nG + 2*ne*(2*near + 2)*b + 2*ne*4096)/1e9
    return dict(n=n, s=s, E=E, ne=int(ne), b=b, nG=nG, flop=flop, hours=flop/rate/3600, ram_GB=GB, disk_GB=16*g*n/1e9,
                share=dict(elem=f_elem/flop, iface=f_iface/flop, z=f_z/flop, rows=f_rows/flop, refine=f_ref/flop))


def model_best(n, s, N, cap=55.0, **kw):
    """best element count E (N radial nodes, >= 3 nodes per element) under the RAM cap."""
    best = None
    for E in range(2, N//3 + 1):
        r = model(n, s, E, **kw)
        if r and r['ram_GB'] <= cap and (best is None or r['hours'] < best['hours']): best = r
    return best


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('args', nargs='*')
    ap.add_argument('--parts'); ap.add_argument('--rad'); ap.add_argument('--w'); ap.add_argument('--near', type=int, default=1)
    ap.add_argument('--store'); ap.add_argument('--out'); ap.add_argument('--perm'); ap.add_argument('--sign')
    ap.add_argument('--rad-mode', dest='rad_mode', default=None); ap.add_argument('--workers', type=int, default=1); ap.add_argument('--blas', type=int); ap.add_argument('--mem', type=float)
    ap.add_argument('--n', type=float); ap.add_argument('--s', type=float); ap.add_argument('--E', type=int)
    ap.add_argument('--transpose', action='store_true'); ap.add_argument('--wlist'); ap.add_argument('--rhs')
    ap.add_argument('--rhs-out', dest='rhs_out'); ap.add_argument('--border', nargs=3); ap.add_argument('--wb'); ap.add_argument('--border-rad', dest='border_rad', nargs=3)
    a = ap.parse_args()
    if a.cmd == 'selftest': return selftest(a.args[0] if a.args else 'synth')
    if a.cmd == '_one': return _one(int(a.args[0]))
    if a.cmd == 'model':
        if a.E: print(json.dumps(model(a.n, a.s, a.E, a.near), indent=1))
        else: print(json.dumps(model_best(a.n, a.s, int(round(a.n/a.s)), near=a.near), indent=1))
        return
    if a.cmd == 'sebuild':   # sebuild OUTPREFIX k Ne(comma list) Np [orbit.npy N,Np,K]
        pre, k, Ne, Np = a.args[0], int(a.args[1]), [int(v) for v in a.args[2].split(',')], int(a.args[3])
        orb = a.args[4] if len(a.args) > 4 else None
        N0 = tuple(int(v) for v in a.args[5].split(',')) if len(a.args) > 5 else (24, 25, 2)
        L, R, P, S = se_block(k, Ne, Np, True, orb, N0)
        sp.save_npz(pre + '_L.npz', L); sp.save_npz(pre + '_R.npz', R)
        np.savez(pre + '_P.npz', **{'e%d' % i: v for i, v in enumerate(P['elems'])}, **{'g%d' % i: v for i, v in enumerate(P['iface'])})
        print(json.dumps(dict(n=L.shape[0], E=len(P['elems']), nG=int(sum(len(g) for g in P['iface'])))))
        return
    if a.cmd == 'fixs':
        L = sp.load_npz(a.args[0]); R = sp.load_npz(a.rad) if a.rad else None
        Lp, Rp, _, reps = fixs_reduce(L, np.load(a.perm), np.load(a.sign), R)
        sp.save_npz(a.out, Lp); sp.save_npz(a.out.replace('.npz', '_rad.npz'), Rp); np.save(a.out.replace('.npz', '_reps.npy'), reps)
        return
    if a.cmd == 'cert':
        L = sp.load_npz(a.args[0]).tocsr(); Z = np.load(a.parts)
        P = dict(elems=[Z['e%d' % i] for i in range(sum(k.startswith('e') for k in Z.files))],
                 iface=[Z['g%d' % i] for i in range(sum(k.startswith('g') for k in Z.files))])
        R = sp.load_npz(a.rad) if a.rad else None; w = np.load(a.w) if a.w else None
        if a.store: os.makedirs(a.store, exist_ok=True)
        kw = dict(near=a.near, store=a.store, workers=a.workers, blas=a.blas, mem_GB=a.mem)
        if a.border:                                               # v3 (90 Theorem B); ignores --transpose
            UB, VB, CB = (np.load(f) for f in a.border); wb = np.load(a.wb) if a.wb else None
            Urd, Vrd, Crd = (np.load(f) for f in a.border_rad) if a.border_rad else (None, None, None)
            o = border_certify(L, P, UB, VB, CB, w, wb, R, Urad=Urd, Vrad=Vrd, Crad=Crd, **kw)
            if a.rhs_out: np.savez(a.rhs_out, TB=o['TB'], W=o['W'], dW=o['dW'], Lam=o['Lam'], dLam=o['dLam'])
            out = {k: v for k, v in o.items() if k not in ('TB', 'W', 'dW', 'Lam', 'dLam')}
        elif a.rhs:
            X, dX, info = solve_enclose(L, P, np.load(a.rhs), R, w0=w, transpose=a.transpose, **kw)
            if a.rhs_out: np.savez(a.rhs_out, W=X, dW=dX)
            out = dict(transpose=a.transpose, rhs=[dict(max_dW=u_, max_W=v_) for u_, v_ in zip(info['max_dX'], info['max_X'])],
                       bound=[r_['bound'] for r_ in info['runs']])
        elif a.wlist:
            Lx, Rx = (L.T.tocsr(), None if R is None else R.T.tocsr()) if a.transpose else (L, R)
            T, info = tvectors(Lx, P, np.load(a.wlist), Rx, **kw)
            if a.rhs_out: np.save(a.rhs_out, T)
            out = dict(transpose=a.transpose, bounds=[r_['bound'] for r_ in info], runs=info)
        else:
            if a.transpose: L, R = L.T.tocsr(), (None if R is None else R.T.tocsr())
            out = certify2(L, P, w, R, a.near, a.store, workers=a.workers, blas=a.blas, mem_GB=a.mem, rad_mode=a.rad_mode)
        s = json.dumps(out, indent=1, default=float); print(s)
        if a.out: open(a.out, 'w').write(s)
        return
    raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
