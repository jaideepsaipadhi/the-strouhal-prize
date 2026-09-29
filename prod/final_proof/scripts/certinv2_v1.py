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
        P.npz: e0,e1,...  (element interior index arrays), g0,g1,...  (interface blocks, chain order)
  python3 certinv2.py fixs L.npz --perm perm.npy --sign sign.npy [--rad R.npz] --out Lred.npz   (Fix(S) reduction)
  python3 certinv2.py sebuild PREFIX k Ne1,Ne2,.. Np [orbit.npy N,Np,K]   real SE harmonic block (Fix(S), realified)
        -> PREFIX_L.npz, PREFIX_R.npz (rounding radius of the reduction only), PREFIX_P.npz
  python3 certinv2.py selftest {synth|se|fixs|scale|arb}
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
        rW = np.abs(C - D @ W) + (2*gam(ne))*(Da @ Wa)
        if Cr is not None: rW = rW + Cr + Dr @ Wa
        rW = up(rW, ne + 4)
        a = nnmv(rW, wG_e)                                   # |rhoW| w_G
        self.beta = float(up((a/we).max(), 2))               # |Delta W| u <= max(u/w_G) * beta * y   (crude)
        self.yA, _ = lemma_v(nnmv(Za, a), lambda g: nnmv(self.Eb, g))   # yA >= |D*^{-1}| |rhoW| w_G  => |Delta W| u <= max(u/w_G) yA
        # Q~ = R Z ;  rhoQ >= |R* - Q~ D*|
        Q = R @ Z; Qa = np.abs(Q)
        rQ = np.abs(R - Q @ D) + (2*gam(ne))*(Qa @ Da)
        if Rr is not None: rQ = rQ + Rr + Qa @ Dr
        rQ = up(rQ, ne + 4)
        self.dq = nnmv(rQ, self.y)                           # >= |Q* - Q~| w_e
        self.q = nnmv(Qa, we)                                # >= |Q~| w_e
        # Schur piece P = fl(R W~) and its radius (except the Delta W part, kept as beta * r)
        Ra = np.abs(R)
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
def certify2(L, parts, w=None, Lrad=None, near=1, store=None, verbose=False):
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
    # touched blocks per element
    Tb = []
    for e, I in enumerate(elems):
        sub = L[I]; cols = np.unique(sub.indices[sub.data != 0]); rows = L[:, I].tocsc()
        rws = np.unique(rows.indices[rows.data != 0])
        tb = sorted(set(blk_of[cols][blk_of[cols] >= 0]) | set(blk_of[rws][blk_of[rws] >= 0]))
        if Lrad is not None:
            s2 = Lrad[I]; tb = sorted(set(tb) | set(blk_of[s2.indices][blk_of[s2.indices] >= 0]))
        assert len(tb) == 0 or tb[-1] - tb[0] <= 1, "element %d touches non-adjacent interface blocks %s" % (e, tb)
        Tb.append(tb)
    wG = w[Gall]
    Gi_of = [np.concatenate([gblk[i] for i in Tb[e]]) if Tb[e] else np.zeros(0, int) for e in range(E)]
    Gp_of = [pos[g] for g in Gi_of]
    ch = Chain([len(g) for g in gblk]); o = ch.off
    # ---- Gamma blocks
    for i in range(m):
        for j in (i - 1, i, i + 1):
            if 0 <= j < m:
                B = L[gblk[i]][:, gblk[j]]
                if B.nnz or i == j:
                    Am, Ar = ch.blk(i, j); Am += B.toarray()
                    if Lrad is not None: Ar += Lrad[gblk[i]][:, gblk[j]].toarray()
    # ---- PASS 1: elements -> S~, Srad, v, dq, q store
    Qstore = {}; rWstore = {}; qv = []; dqv = []; betar = []; aS = []; stats = dict(deltaD=0.0)
    v = wG.copy(); dq = np.zeros(nG)
    for e in range(E):
        el = Elem(L, Lrad, w, elems[e], Gi_of[e], w[Gi_of[e]])
        stats['deltaD'] = max(stats['deltaD'], el.deltaD)
        gp = Gp_of[e]
        v[gp] += up(el.q + el.dq, 2); dq[gp] += el.dq
        # Schur assembly
        loc = np.concatenate([[0], np.cumsum([ch.b[i] for i in Tb[e]])]).astype(int)
        for a_, i in enumerate(Tb[e]):
            for b_, j in enumerate(Tb[e]):
                Am, Ar = ch.blk(i, j)
                Am -= el.P[loc[a_]:loc[a_ + 1], loc[b_]:loc[b_ + 1]]
                Ar += el.Mrad[loc[a_]:loc[a_ + 1], loc[b_]:loc[b_ + 1]] + U*np.abs(Am)
        Q = el.Q; rWs = el.rW
        if store:
            fn = os.path.join(store, 'Q%d.npy' % e); np.save(fn, Q); Q = np.load(fn, mmap_mode='r')
            fn = os.path.join(store, 'rW%d.npy' % e); np.save(fn, rWs); rWs = np.load(fn, mmap_mode='r')
        Qstore[e] = Q; rWstore[e] = rWs; qv.append(el.q); dqv.append(el.dq); betar.append((1.0, el.r)); aS.append((el.a, el.rQyA, el.qa))
        del el
    for k in ch.Ar: ch.Ar[k] = up(ch.Ar[k], 3*E + 4)
    v = up(v, 2*E + 4); dq = up(dq, 2*E + 4)
    t1 = time.time()
    # ---- interface: Lemma R (right residual) with u = v.  F_S = I - S* G~,  Fv >= |F_S| v,  c_F = max Fv/v < 1  =>
    #      S* invertible,  |S*^{-1}| v <= |G~| v / (1 - c_F) =: x,  and  |S*^{-1} - G~| u <= |G~| Fv/(1-c_F)  for u = v.
    # Rows of G~ are recomputed in later passes; each row's SHA1 is recorded and re-checked (G~ must be ONE matrix).
    import hashlib
    (ch.factor_lu if ROWS == 'lu' else ch.factor)(); hashes = {}

    def mkrow(j):
        r = ch.row(j); hsh = hashlib.sha1(r.tobytes()).hexdigest()
        if hashes.setdefault(j, hsh) != hsh: raise Fail("interface row %d not reproducible (BLAS non-determinism)" % j)
        return r
    gv = np.zeros(nG); Fv = np.zeros(nG); win = {}
    touch = [[e for e in range(E) if i in Tb[e]] for i in range(m)]
    for i in range(m):
        for j in (i - 1, i, i + 1):
            if 0 <= j < m and j not in win:
                win[j] = mkrow(j); gv[o[j]:o[j + 1]] = nnmv(np.abs(win[j]), v)
        for j in list(win):
            if j < i - 1: del win[j]
        kk = 3*max(ch.b) + 2
        SG = sum(ch.A[(i, j)] @ win[j] for j in (i - 1, i, i + 1) if (i, j) in ch.A)
        Res = -SG; Res[:, o[i]:o[i + 1]] += np.eye(ch.b[i]); del SG
        Fi = nnmv(np.abs(Res), v); del Res
        for j in (i - 1, i, i + 1):
            if (i, j) in ch.A:
                Fi += (2*gam(kk))*nnmv(np.abs(ch.A[(i, j)]), gv[o[j]:o[j + 1]]) + nnmv(ch.Ar[(i, j)], gv[o[j]:o[j + 1]])
        for e in touch[i]:     # |Q* rho_W G~_{e.}| v <= |Q*| t,  t = |rhoW| gv_{G_e};  |Q*| t <= |Q~| t + max(t/w_e) dq_e
            gp = Gp_of[e]; t_ = nnmv(np.asarray(rWstore[e]), gv[gp]); Qa_ = np.abs(np.asarray(Qstore[e]))
            loc = np.concatenate([[0], np.cumsum([ch.b[t] for t in Tb[e]])]).astype(int); a_ = Tb[e].index(i)
            sl = slice(loc[a_], loc[a_ + 1])
            Fi += up(nnmv(Qa_[sl], t_) + float(up((t_/w[elems[e]]).max(), 2))*dqv[e][sl], 4)
        if DEBUG:
            f1 = nnmv(np.abs(-sum(ch.A[(i, j)] @ win[j] for j in (i - 1, i, i + 1) if (i, j) in ch.A) + np.eye(ch.b[i], nG, o[i])), v)
            f2 = sum(nnmv(ch.Ar[(i, j)], gv[o[j]:o[j + 1]]) for j in (i - 1, i, i + 1) if (i, j) in ch.A)
            print('Fv row %d: res %.2e  Srad %.2e  total %.2e  (v %.2e)' % (i, (f1/v[o[i]:o[i+1]]).max(), (f2/v[o[i]:o[i+1]]).max(),
                  (Fi/v[o[i]:o[i+1]]).max(), v.max()))
        Fv[o[i]:o[i + 1]] = up(Fi, 3*E + 12)
    del win
    cF = float(up((Fv/v).max(), 2))
    if not cF < 1: raise Fail("Lemma R on S: c_F = %.3e >= 1" % cF)
    x = up(gv/(1 - cF), 4)                                      # x >= |S*^{-1}| v
    t2 = time.time()
    # ---- PASS 2: rows
    best = 0.0; arg = None; rowcache = {}; nref = [0, 0]; icF = float(up(1/(1 - cF), 4))

    def getrow(i):
        if i not in rowcache:
            if len(rowcache) >= 3: rowcache.pop(min(rowcache))
            rowcache[i] = mkrow(i)
        return rowcache[i]

    # G rows:  sum_f |G~_i Q~_(f)| w_f (exact at this level, z) + |G~_i|(w_G + dq) + |G~_i| Fv/(1-c_F)
    z = {}
    for i in range(m):
        Gr = getrow(i); Ga = np.abs(Gr)
        z[i] = {}
        for f in range(E):
            if not Tb[f]: continue
            gp = Gp_of[f]; Gf = Gr[:, gp]; Qf = np.asarray(Qstore[f])
            z[i][f] = up(nnmv(np.abs(Gf @ Qf), w[elems[f]]) + (2*gam(len(gp) + 2))*nnmv(np.abs(Gf), qv[f]), 4)
        T = nnmv(Ga, wG + dq) + icF*nnmv(Ga, Fv) + sum(z[i].values())
        T = up(T, 3*E + 8)
        rr = T/wG[o[i]:o[i + 1]]; k = int(rr.argmax())
        if rr[k] > best: best, arg = float(rr[k]), ('G', i, k)

    # element rows: cheap bound (pairs within `near` exact, farther pairs via |W| z), then EXACT far pairs for every
    # row whose cheap bound exceeds the running best (the others are below the final bound: best only grows).
    VW = np.stack([wG, dq, Fv], 1)
    for e in range(E):
        el = Elem(L, Lrad, w, elems[e], Gi_of[e], w[Gi_of[e]]); we = el.we; Wa = np.abs(el.W)
        if not Tb[e]:
            T = up(nnmv(np.abs(el.Z), we) + nnmv(el.Eb, el.y), 4)
        else:
            Grow = np.vstack([getrow(i) for i in Tb[e]]); Ga = np.abs(Grow)
            ge = Grow.shape[0]; kW = ge + 2
            nearf = [f for f in range(E) if Tb[f] and f != e and _hdist(Tb[e], Tb[f]) <= near]
            far = [f for f in range(E) if Tb[f] and f != e and f not in nearf]
            need = np.concatenate([Gp_of[f] for f in [e] + nearf]); cpos = np.full(nG, -1); cpos[need] = np.arange(len(need))
            K = el.W @ Grow[:, need]; Ka = np.abs(K)                      # fl(W~ G~[G_e, near])
            KV = np.zeros((len(we), 3))                                   # |fl(W~ G~[G_e,:])| [w_G, dq, Fv], chunked
            for c0 in range(0, nG, CHUNK):
                KV += np.abs(el.W @ Grow[:, c0:c0 + CHUNK]) @ VW[c0:c0 + CHUNK]
            KV = up(KV, nG + 4) + (2*gam(kW))*nnmv(Wa, nnmv(Ga, VW))     # >= |X~| [w_G, dq, Fv],  X~ = W~ G~[G_e,:]
            # (1) diagonal block F = Z + K[:, G_e] Q_e
            ce = cpos[Gp_of[e]]; F = el.Z + K[:, ce] @ np.asarray(Qstore[e])
            T = nnmv(np.abs(F), we) + (2*gam(len(ce) + 2))*nnmv(Ka[:, ce], qv[e]) \
                + (2*gam(kW))*nnmv(Wa, nnmv(Ga[:, Gp_of[e]], qv[e])); del F
            # (2) near pairs, exact
            for f in nearf:
                cf = cpos[Gp_of[f]]; Qf = np.asarray(Qstore[f])
                T += nnmv(np.abs(K[:, cf] @ Qf), w[elems[f]]) + (2*gam(len(cf) + 2))*nnmv(Ka[:, cf], qv[f]) \
                     + (2*gam(kW))*nnmv(Wa, nnmv(Ga[:, Gp_of[f]], qv[f]))
            # (3) G columns |X~| w_G ; (6) radius: |X~| dq + |dZ| w_e + |dW| x + |X~| Fv/(1-c_F)
            cx = float(up((x[Gp_of[e]]/wG[Gp_of[e]]).max(), 2))
            rad = nnmv(el.Eb, el.y) + up(cx*el.yA, 4) + KV[:, 1] + icF*KV[:, 2]
            if DEBUG:
                print('   e %d: main %.3e  Eb*y %.3e  cx*yA %.3e  X*dq %.3e  X*Fv %.3e' % (e, ((T + KV[:, 0])/we).max(),
                      (nnmv(el.Eb, el.y)/we).max(), (cx*el.yA/we).max(), (KV[:, 1]/we).max(), (icF*KV[:, 2]/we).max()))
            T += KV[:, 0] + rad
            # (5) far pairs: cheap
            zf = np.concatenate([up(sum((z[i][f] for f in far), np.zeros(ch.b[i])), len(far) + 4) for i in Tb[e]])
            Tc = up(T + nnmv(Wa, zf), 3*E + 12)
            ref = np.where(Tc/we > best)[0] if far else np.zeros(0, int)
            if len(ref):                                               # exact far pairs on the rows that matter
                nref[0] += len(ref); nref[1] += len(we)
                Tr = T[ref].copy(); Wr = el.W[ref]; Wra = Wa[ref]
                for f in far:
                    Yf = Grow[:, Gp_of[f]] @ np.asarray(Qstore[f])     # fl(G~[G_e,G_f] Q~_f)   (g_e x n_f)
                    Tr += nnmv(np.abs(Wr @ Yf), w[elems[f]]) + (2*gam(kW))*nnmv(Wra, nnmv(np.abs(Yf), w[elems[f]])) \
                          + (2*gam(len(Gp_of[f]) + 2))*nnmv(Wra, nnmv(Ga[:, Gp_of[f]], qv[f]))
                Tc[ref] = up(Tr, 3*E + 12)
            T = Tc
            if DEBUG: print('e', e, 'rows refined %d/%d  max %.4e' % (len(ref), len(we), (T/we).max()), flush=True)
        rr = T/we; k = int(rr.argmax())
        if rr[k] > best: best, arg = float(rr[k]), ('I', e, k)
        del el
    bound = float(up(best, 4))
    out = dict(n=n, E=E, m=m, nG=nG, ne_max=max(len(I) for I in elems), near=near, bound=bound, argmax=str(arg),
               rows_refined=nref[0], rows_elem=nref[1],
               deltaD_max=stats['deltaD'], cF=cF, t_pass1=t1 - t0, t_iface=t2 - t1, t_pass2=time.time() - t2,
               t=time.time() - t0, peak_GB=rss_gb())
    if verbose: print(json.dumps(out), flush=True)
    return out


def _bdist(A, B): return min(abs(a - b) for a in A for b in B)


def _hdist(A, B): return max(min(abs(a - b) for a in A) for b in B)   # every block of B within this of A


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
    f_el = 6.7*ne**3 + (16 if rad else 12)*ne**2*g + 4*ne*g**2               # LU, inverse, ZD, |Z|(..), W, Q, residuals
    f_elem = 2*E*f_el                                                         # pass 1 + pass 2 (recomputed)
    f_iface = 12*m*b**3 + 12*m**2*b**3 + 6*m**2*b**3                          # sweeps, ~3m row builds, m right-residual rows
    f_z = 2*m*b*g*n                                                           # G-row pass: G~_i[:,G_f] Q~_f for all f
    f_rows = E*(2*ne*g*nG + (2*near + 1)*2*ne**2*g + 2*ne*g*(2*near + 2)*b)   # |W G~|w_G, F + near pairs, K
    f_ref = rho*2*g*n*n + (2*g*g*n if rho > 0 else 0)                         # exact far pairs on refined rows
    flop = f_elem + f_iface + f_z + f_rows + f_ref
    GB = 8*(7*ne**2 + 8*m*b**2 + 9*b*nG + 2*ne*(2*near + 2)*b + 2*ne*4096)/1e9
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
    ap.add_argument('--n', type=float); ap.add_argument('--s', type=float); ap.add_argument('--E', type=int)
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
        out = certify2(L, P, w, R, a.near, a.store)
        s = json.dumps(out, indent=1); print(s)
        if a.out: open(a.out, 'w').write(s)
        return
    raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
