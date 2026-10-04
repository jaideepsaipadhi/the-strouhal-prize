"""trr_core.py (140) -- core inverse norm ||C|| about the real Re=65 orbit pol_k16.

Norms (defined in 140 sec.1):
  X  : ||psi||_X^2 = sum_k sum_m int |zeta_{k,m}(r)|^2 w_X(r) r dr 2pi      (zeta = -Lap psi; = ||grad u||_{L2} when w_X = 1)
  Y  : ||f||_Y     = L2(w_Y) norm of the momentum residual, restricted to the Galerkin test space
                     (Riesz representer of the rows <f, A phi_i>, A phi = Stokes test velocity incl. 72 pressure);
                     trace (r=100 edge) rows carry homogeneous data (C = core solver with its own edge condition).
  k = 0 weighted:  w_X = r^{-2a}, w_Y = r^{+2a}  (a = 0, 1/2, 1);  k != 0: w = 1.
||C_k|| = || L_X^H J_k^{-1} P L_Y ||_2 , G = L L^H the Gram matrices.
Modes:  diag  -> per-k diagonal block dR_k/dc_k of DF(xbar) (includes the k=0 mean + orbit harmonic q=0 only)
        coupled -> k in {-2..2} full coupled block, bordered with (Omega column, phase row <d_tau xbar, .>).
Usage: python3 trr_core.py diag M K ks a_list      e.g. diag 16 16 0,1,2,4,8,16 0,0.5,1
       python3 trr_core.py coupled M
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "gal"))
import numpy as np, scipy.linalg as sla, scipy.sparse.linalg as spla

def psd_chol(g, rel=1e-13):
    """Cholesky with eigen-floor fallback (Gram may be numerically semidefinite). Reports clipped count."""
    import numpy as _np
    g = 0.5 * (g + g.conj().T)
    try:
        return _np.linalg.cholesky(g)
    except _np.linalg.LinAlgError:
        w, V = _np.linalg.eigh(g); fl = rel * max(w.max(), 1e-300); nclip = int((w < fl).sum())
        print(f"[psd_chol] clipped {nclip}/{len(w)} eigenvalues (min {w.min():.3e}, floor {fl:.3e})", flush=True)
        L = V * _np.sqrt(_np.maximum(w, fl))
        q, r = _np.linalg.qr(L.conj().T); d = _np.sign(_np.diag(r).real); d[d == 0] = 1
        return (r * d[:, None]).conj().T
import gal_core as gc, gal_fourier as gf, gal_jac as gj

ORB = "/root/cyl/dnsval/pol_k16.npz"
TWO_PI = 2 * np.pi


def load(M, K):
    d = np.load(ORB, allow_pickle=True)
    size0 = "16,10,48,16"
    c, Om = gc.unpack_x(d["x"], size0)
    size = "16,10,%d,%d" % (M, K)
    core = gc._core_for(size)
    c2 = gf.resize(c, K, M)
    core.Omega_current = Om
    return core, c2, Om, c


def block(core, c, Om, k, kp):
    """Dense copy of gal_jac.block (field rows only, same formulas; einsum -> matmul for speed).
    Edge = Dirichlet: trace dofs (psi, psi_r, psi_rr at r=100) are removed by the caller."""
    K, M, n = core.K, core.M, core.n
    q = k - kp
    nm = 2 * M + 1
    mv = core.mv
    b = core.basis
    diag = (q == 0)
    Bk = np.zeros((nm, n, nm, n), complex)
    if abs(q) > K:
        return Bk.reshape(nm * n, nm * n)
    for s in range(0, len(core.rq), core.chunk):
        r, w = core.rq[s:s + core.chunk], core.wq[s:s + core.chunk]
        ri = 1 / r
        Ur, Ut, Z = gj._modes_of(core, c, q, r, base=diag and core.base)
        Ar, At = core.test_fields(r)
        ArW = Ar.conj() * (TWO_PI * w * r)[None, :, None]
        AtW = At.conj() * (TWO_PI * w * r)[None, :, None]
        P0, P1, P2, P3 = (b.eval(r, dd) for dd in range(4))
        m_ = mv[:, None, None]
        dur = 1j * m_ * P0[None] * ri[None, :, None]
        dut = -P1[None].repeat(nm, 0)
        dz = -(P2[None] + P1[None] * ri[None, :, None] - m_ ** 2 * P0[None] * ri[None, :, None] ** 2)
        dz1 = -(P3[None] + P2[None] * ri[None, :, None] - P1[None] * ri[None, :, None] ** 2
                - m_ ** 2 * P1[None] * ri[None, :, None] ** 2 + 2 * m_ ** 2 * P0[None] * ri[None, :, None] ** 3)
        ArT = ArW.transpose(0, 2, 1); AtT = AtW.transpose(0, 2, 1)
        for d in range(-2 * M, 2 * M + 1):
            lo, hi = max(-M, -M + d), min(M, M + d)
            if lo > hi:
                continue
            mo = np.arange(lo, hi + 1) + M
            mi = mo - d
            a = d + M
            if not (0 <= a < nm):
                continue
            zd, Urd, Utd = Z[a][None, :, None], Ur[a][None, :, None], Ut[a][None, :, None]
            gr = -(zd * dut[mi] + dz[mi] * Utd)
            gt = zd * dur[mi] + dz[mi] * Urd
            if diag and d == 0:
                kk = 1j * k * Om
                gr = gr + kk * dur[mi] + core.nu * 1j * mv[mo][:, None, None] * dz[mi] * ri[None, :, None]
                gt = gt + kk * dut[mi] - core.nu * dz1[mi]
            Bk[mo, :, mi, :] += np.matmul(ArT[mo], gr) + np.matmul(AtT[mo], gt)
    return Bk.reshape(nm * n, nm * n)


def grams(core, a, ay=None):
    """per-m Gram matrices (nm, n, n): GX (vorticity, weight r^{-2a}), GY (test velocity, weight r^{2a})."""
    b, r, w = core.basis, core.rq, core.wq
    P0, P1, P2 = (b.eval(r, d) for d in range(3))
    m = core.mv[:, None, None]
    ri = (1 / r)[None, :, None]
    z = -(P2[None] + P1[None] * ri - m ** 2 * P0[None] * ri ** 2)
    Ar, At = core.test_fields(r)
    wx = (TWO_PI * w * r * r ** (-2 * a))[None, :, None]
    ay = a if ay is None else ay
    wy = (TWO_PI * w * r * r ** (2 * ay))[None, :, None]   # Gram weight r^{2ay} <=> data norm ||r^{-ay} f||_{L2}
    GX = np.einsum("mqi,mqj->mij", (z * wx).conj(), z)
    GY = np.einsum("mqi,mqj->mij", (Ar * wy).conj(), Ar) + np.einsum("mqi,mqj->mij", (At * wy).conj(), At)
    return GX, GY


def chol_blocks(G, keep=None):
    """block-diag Cholesky factor (lower) over m; keep = index subset per block (non-trace rows)."""
    Ls = []
    for g in G:
        g = g if keep is None else g[np.ix_(keep, keep)]
        g = 0.5 * (g + g.conj().T)
        Ls.append(psd_chol(g))
    return Ls


def bdiag_apply(Ls, v, n, herm=False, keep=None):
    out = np.zeros(len(Ls) * n, complex) if keep is None else None
    res = []
    nk = n if keep is None else len(keep)
    for i, L in enumerate(Ls):
        seg = v[i * nk:(i + 1) * nk]
        res.append((L.conj().T if herm else L) @ seg)
    return np.concatenate(res)


def norm_inv(J, GX, GY, core, nblk, extra=0):
    """sigma_max(L_X^H J_D^{-1} L_Y), J_D = J restricted to non-trace dofs (Dirichlet edge at r = 100:
    psi = psi_r = psi_rr = 0 there), rows = Galerkin rows of the kept test functions.  `extra` border dofs
    (last rows/cols of J) carry weight 1 in both X and Y."""
    n, nm = core.n, 2 * core.M + 1
    ti = np.asarray(core.basis.trace_idx)
    keep = np.setdiff1d(np.arange(n), ti)
    nk = len(keep)
    idx = np.concatenate([b * n + keep for b in range(nblk * nm)])
    NF0 = nblk * nm * n
    if extra:
        idx = np.concatenate([idx, NF0 + np.arange(extra)])
    JD = J[np.ix_(idx, idx)]
    LX = chol_blocks(GX, keep)
    LY = chol_blocks(GY, keep)
    t0 = time.time()
    lu = sla.lu_factor(JD, check_finite=False)
    tlu = time.time() - t0
    NF = nblk * nm * nk
    N = NF + extra
    nb = nblk * nm

    def app(Ls, v, herm):
        v = np.ravel(v)
        o = np.empty(N, complex)
        for i in range(nb):
            L = Ls[i % nm]
            o[i * nk:(i + 1) * nk] = (L.conj().T if herm else L) @ v[i * nk:(i + 1) * nk]
        o[NF:] = v[NF:]
        return o

    mv = lambda v: app(LX, sla.lu_solve(lu, app(LY, v, False), check_finite=False), True)
    rmv = lambda u: app(LY, sla.lu_solve(lu, app(LX, u, False), trans=2, check_finite=False), True)
    op = spla.LinearOperator((N, N), matvec=mv, rmatvec=rmv, dtype=complex)
    s = spla.svds(op, k=1, which="LM", tol=1e-5, return_singular_vectors=False)
    return float(s[0]), tlu


def diag_mode(M, K, ks, alist):
    core, c, Om, _ = load(M, K)
    out = []
    for k in ks:
        t0 = time.time()
        J = block(core, c, Om, k, k)
        tb = time.time() - t0
        for a, ay in ([(a, a) for a in alist] + [(a, -a) for a in alist if a > 0] if k == 0 else [(0.0, 0.0)]):
            GX, GY = grams(core, a, ay)
            s, tlu = norm_inv(J, GX, GY, core, 1)
            rec = dict(mode="diag", M=M, K=K, k=k, a=a, data_weight="r^%g" % (-ay), N=J.shape[0], normC=s, t_blk=round(tb, 1), t_lu=round(tlu, 1))
            print(json.dumps(rec), flush=True)
            out.append(rec)
    return out


def coupled_mode(M, K=16, kmax=2):
    """Memory-lean: J assembled directly on the Dirichlet (non-trace) dofs; bordered and unbordered in turn."""
    core, c, Om, _ = load(M, K)
    n, nm = core.n, 2 * core.M + 1
    ti = np.asarray(core.basis.trace_idx)
    keep = np.setdiff1d(np.arange(n), ti)
    nk = len(keep)
    sel = np.concatenate([b * n + keep for b in range(nm)])
    ks = list(range(-kmax, kmax + 1))
    nb = nm * nk
    NB = len(ks) * nb
    if 16.0 * (NB + 1) ** 2 * 1.2 > float(os.environ.get("TRR_MEMCAP", "1.45e9")):
        print(json.dumps(dict(mode="coupled", M=M, skipped="memory", N=NB)), flush=True)
        return []
    dom = gj._domega(core, c, Om=Om)
    u = np.concatenate([dom[core.K + k].reshape(nm, n)[:, keep].ravel() for k in ks])
    t = np.concatenate([(1j * k * c[core.K + k])[:, keep].ravel() for k in ks])
    t = t / np.linalg.norm(t)
    GX, GY = grams(core, 0.0)
    res = []
    for bord in (True, False):
        t0 = time.time()
        Nt = NB + (1 if bord else 0)
        J = np.zeros((Nt, Nt), complex)
        for i, k in enumerate(ks):
            for j, kp in enumerate(ks):
                J[i * nb:(i + 1) * nb, j * nb:(j + 1) * nb] = block(core, c, Om, k, kp)[np.ix_(sel, sel)]
        if bord:
            J[:NB, NB] = u; J[NB, :NB] = t.conj()
        tb = time.time() - t0
        s, tlu = norm_inv_reduced(J, GX, GY, core, len(ks), keep, extra=1 if bord else 0)
        del J
        rec = dict(mode="coupled", M=M, kmax=kmax, bordered=bord, N=Nt, normC=s, t_blk=round(tb, 1), t_lu=round(tlu, 1))
        print(json.dumps(rec), flush=True)
        res.append(rec)
    return res


def norm_inv_reduced(JD, GX, GY, core, nblk, keep, extra=0):
    nm = 2 * core.M + 1
    nk = len(keep)
    LX = chol_blocks(GX, keep)
    LY = chol_blocks(GY, keep)
    t0 = time.time()
    lu = sla.lu_factor(JD, overwrite_a=True, check_finite=False)
    tlu = time.time() - t0
    NF = nblk * nm * nk
    N = NF + extra
    nb = nblk * nm

    def app(Ls, v, herm):
        v = np.ravel(v)
        o = np.empty(N, complex)
        for i in range(nb):
            L = Ls[i % nm]
            o[i * nk:(i + 1) * nk] = (L.conj().T if herm else L) @ v[i * nk:(i + 1) * nk]
        o[NF:] = v[NF:]
        return o

    mv = lambda v: app(LX, sla.lu_solve(lu, app(LY, v, False), check_finite=False), True)
    rmv = lambda w: app(LY, sla.lu_solve(lu, app(LX, w, False), trans=2, check_finite=False), True)
    op = spla.LinearOperator((N, N), matvec=mv, rmatvec=rmv, dtype=complex)
    s = spla.svds(op, k=1, which="LM", tol=1e-5, return_singular_vectors=False)
    return float(s[0]), tlu


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "diag":
        M, K = int(sys.argv[2]), int(sys.argv[3])
        ks = [int(x) for x in sys.argv[4].split(",")]
        al = [float(x) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else [0.0]
        diag_mode(M, K, ks, al)
    else:
        coupled_mode(int(sys.argv[2]))
