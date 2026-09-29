"""tr_common.py -- shared machinery for 129_TARGET_REAL (round v22/v23).

Core inverse norms about the REAL Re=65 orbit /root/cyl/dnsval/pol_k16.npz (16,10,48,16, |R| = 4.8e-11).

  * load(M, K)            orbit truncated (gf.resize) to (K, M) on the orbit's own radial basis 16,10 (lift L0)
  * fast_block(core,c,Om,k,kp)  = gal_jac.block(core,c,Om,k,kp,bm=None) (dense), BLAS-batched re-implementation
                          (gal_jac.block is ~100-400 s per block from einsum bmm; this is ~10-40 s).  Validated
                          against gal_jac.block in tr_validate.py (max rel. entry diff logged).
  * grams(core)           per-m Gram matrices:  Gu (velocity L2 of the solution, u = curl psi, 2 pi r dr),
                          GA (L2 Gram of the Galerkin TEST velocities A phi_i: the residual row is
                          R_i = <f, A phi_i>, so the L2-dual data norm is |R|_* = (R^H GA^+ R)^{1/2} = min |f|_L2)
  * pde_rows(core)        rows that are Galerkin rows (trace rows q = 0, 1 at r = R of every m excluded)
  * flux operators P, S   for the weighted-sup norm (12/07):  data f = div G (flux), |G|_Y = sup W^2 |G|,
                          solution |u|_X = sup W |u|, W^2 = (1+r)(1+r-x1).  Discrete: G nodal at the core
                          quadrature radii x theta_l = 2 pi l / (2M+1); R_{m,j} = -2 pi sum_q w_q r_q G_m(q):conj(grad v_mj)(q).
"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "gal"))
import gal_core as gc, gal_fourier as gf, gal_jac as gj   # noqa: E402

ORBIT = "/root/cyl/dnsval/pol_k16.npz"
ORBIT_SIZE = "16,10,48,16"
TWO_PI = 2 * np.pi


def load(M, K):
    x = np.load(ORBIT)["x"]
    c, Om = gc.unpack_x(x, ORBIT_SIZE)
    c = gf.resize(c, K, M)
    size = "16,10,%d,%d" % (M, K)
    core = gc._core_for(size)
    core.Omega_current = Om
    return core, c, Om, size


def _basis_q(core):
    b, r = core.basis, core.rq
    return r, core.wq, [b.eval(r, d) for d in range(4)]


def fast_block(core, c, Om, k, kp, _cache={}):
    """Dense ((2M+1)n)^2 complex block dR_k/dc_kp, identical to gal_jac.block(..., bm=None)."""
    K, M, n = core.K, core.M, core.n
    nm = 2 * M + 1
    q = k - kp
    diag = (q == 0)
    mv = core.mv
    r, w, (P0, P1, P2, P3) = _basis_q(core)
    ri = 1 / r
    key = id(core)
    if key not in _cache:
        Ar, At = core.test_fields(r)                                  # (nm, nq, n)
        W = (TWO_PI * w * r)[None, :, None]
        _cache[key] = ((Ar.conj() * W).transpose(0, 2, 1).copy(), (At.conj() * W).transpose(0, 2, 1).copy())
    ArT, AtT = _cache[key]                                            # (nm, n, nq)
    B4 = np.zeros((nm, nm, n, n), complex)                            # [mo, mi, i, j]

    def rg(A, X):                                                     # complex (..., nq) @ real (nq, n) via flat GEMM
        sh = A.shape[:-1]
        Af = A.reshape(-1, A.shape[-1])
        return (Af.real @ X + 1j * (Af.imag @ X)).reshape(sh + (X.shape[1],))
    X1, X2, X00, X0 = P1, P2 + P1 * ri[:, None], P0 * ri[:, None] ** 2, P0 * ri[:, None]
    if abs(q) <= K:
        Ur, Ut, Z = gj._modes_of(core, c, q, r, base=diag and core.base)   # (nm, nq)
        for mo in range(nm):
            mis = np.arange(nm)
            a = mo - mis + M
            ok = (a >= 0) & (a < nm)
            mis, a = mis[ok], a[ok]
            m_in = mv[mis][:, None, None]
            A1 = ArT[mo][None] * Z[a][:, None, :]
            A2 = ArT[mo][None] * Ut[a][:, None, :] - AtT[mo][None] * Ur[a][:, None, :]
            A3 = AtT[mo][None] * Z[a][:, None, :]
            B4[mo, mis] = rg(A1, X1) + rg(A2, X2) - m_in ** 2 * rg(A2, X00) + (1j * m_in) * rg(A3, X0)
        if diag:
            kk = 1j * k * Om
            for mo in range(nm):
                m = mv[mo]
                dur = 1j * m * X0
                dut = -P1
                dz = -(X2 - m ** 2 * X00)
                dz1 = -(P3 + P2 * ri[:, None] - P1 * ri[:, None] ** 2 - m ** 2 * P1 * ri[:, None] ** 2
                        + 2 * m ** 2 * P0 * ri[:, None] ** 3)
                gr = kk * dur + core.nu * 1j * m * dz * ri[:, None]
                gt = kk * dut - core.nu * dz1
                B4[mo, mo] += rg(ArT[mo], gr.real) + 1j * rg(ArT[mo], gr.imag) + rg(AtT[mo], gt.real) + 1j * rg(AtT[mo], gt.imag)
    B = np.ascontiguousarray(B4.transpose(0, 2, 1, 3))                # [mo, i, mi, j]
    del B4
    if core.use_bc_rows:
        if ("TR", key) not in _cache:
            _cache[("TR", key)] = gj._probe_R(core, Om)
        ti, TR = _cache[("TR", key)]
        Tc = gj._trace_rows_c(core, Om, k, kp, 2 * M)
        for mo in range(nm):
            B[mo, ti, :, :] = np.einsum("tj,jab->tab", TR[mo], B[mo])
        for (mo, mi), T in Tc.items():
            B[mo, ti, mi, :] += T
    return B.reshape(nm * n, nm * n)


def pde_rows(core):
    n, nm = core.n, 2 * core.M + 1
    ti = np.asarray(core.basis.trace_idx)
    mask = np.ones((nm, n), bool)
    mask[:, ti[0]] = False
    mask[:, ti[1]] = False
    return np.nonzero(mask.ravel())[0]


def psd_sqrt(G, rel=1e-14):
    lam, V = np.linalg.eigh(0.5 * (G + G.conj().T))
    lam = np.clip(lam, 0, None)
    lam[lam < rel * lam.max()] = 0
    return (V * np.sqrt(lam)) @ V.conj().T


def grams(core):
    """Block-diagonal (in m) square roots: Su (Gu^{1/2}, all dofs), SA (GA^{1/2}, restricted to pde rows)."""
    n, nm, M = core.n, 2 * core.M + 1, core.M
    r, w, (P0, P1, _, _) = _basis_q(core)
    W = TWO_PI * w * r
    Ar, At = core.test_fields(r)
    ti = np.asarray(core.basis.trace_idx)
    keep = np.setdiff1d(np.arange(n), ti[:2])
    Su, SA = [], []
    for mi, m in enumerate(core.mv):
        ur = 1j * m * P0 / r[:, None]
        ut = -P1
        Gu = (ur.conj().T * W) @ ur + (ut.conj().T * W) @ ut
        Su.append(psd_sqrt(Gu))
        a_r, a_t = Ar[mi][:, keep], At[mi][:, keep]
        GA = (a_r.conj().T * W) @ a_r + (a_t.conj().T * W) @ a_t
        SA.append(psd_sqrt(GA))
    return Su, SA


def blockdiag(mats):
    import scipy.sparse as sp
    return sp.block_diag(mats, format="csr")


# ------------------------------------------------------------------ weighted sup (flux data) operators
class FluxOps:
    """Nodal <-> Galerkin maps at one harmonic.  Nodes: core quadrature radii x theta_l (Nth = 2M+1)."""

    def __init__(self, core, weighted=True, h=1e-6):
        n, M = core.n, core.M
        self.core, self.n, self.M = core, n, M
        self.nm = 2 * M + 1
        self.Nth = self.nm
        r, w, (P0, P1, _, _) = _basis_q(core)
        self.r, self.w = r, w
        th = TWO_PI * np.arange(self.Nth) / self.Nth
        self.th = th
        x1 = r[:, None] * np.cos(th)[None]
        W = np.sqrt((1 + r[:, None]) * (1 + r[:, None] - x1)) if weighted else np.ones_like(x1)
        self.W = W                                                   # (nq, Nth)
        self.E = np.exp(1j * np.outer(core.mv, th))                  # (nm, Nth)
        # solution velocity per m: ur = i m P0/r, ut = -P1   -> (nm, nq, n)
        self.Ur = 1j * core.mv[:, None, None] * (P0 / r[:, None])[None]
        self.Ut = -P1[None].repeat(self.nm, 0)
        # grad of test velocity: FD in r of test_fields (Gauss points are element-interior)
        Ar, At = core.test_fields(r)
        Arp, Atp = core.test_fields(r * (1 + h))
        Arm, Atm = core.test_fields(r * (1 - h))
        dAr = (Arp - Arm) / (2 * h * r)[None, :, None]
        dAt = (Atp - Atm) / (2 * h * r)[None, :, None]
        m = core.mv[:, None, None]
        rr = r[None, :, None]
        # polar-frame components of grad v:  [rr, r th, th r, th th]
        self.Dv = np.stack([dAr, (1j * m * Ar - At) / rr, dAt, (1j * m * At + Ar) / rr], 0)  # (4, nm, nq, n)
        self.qw = TWO_PI * w * r                                      # includes the 2 pi of the theta integral

    # S: coefficients (nm*n) -> nodal velocity (2, nq, Nth), weighted by W
    def S(self, cvec):
        cm = cvec.reshape(self.nm, self.n)
        ur = np.einsum("mqj,mj->mq", self.Ur, cm)
        ut = np.einsum("mqj,mj->mq", self.Ut, cm)
        out = np.stack([ur.T @ self.E, ut.T @ self.E], 0)             # (2, nq, Nth)
        return (out * self.W[None]).ravel()

    def SH(self, y):
        y = y.reshape(2, len(self.r), self.Nth) * self.W[None]
        a = y[0] @ self.E.conj().T                                    # (nq, nm)
        b = y[1] @ self.E.conj().T
        cm = np.einsum("mqj,qm->mj", self.Ur.conj(), a) + np.einsum("mqj,qm->mj", self.Ut.conj(), b)
        return cm.ravel()

    # P: nodal flux G (4, nq, Nth) scaled by W^-2 -> Galerkin rows (nm*n)
    def P(self, g):
        G = g.reshape(4, len(self.r), self.Nth) / self.W[None] ** 2
        Gm = np.einsum("cql,ml->cmq", G, self.E.conj()) / self.Nth     # Fourier coefficients
        R = -np.einsum("cmq,cmqj->mj", Gm * self.qw[None, None], self.Dv.conj())
        return R.ravel()

    def PH(self, R):
        Rm = R.reshape(self.nm, self.n)
        Gm = -np.einsum("mj,cmqj->cmq", Rm, self.Dv) * self.qw[None, None]
        G = np.einsum("cmq,ml->cql", Gm, self.E) / self.Nth
        return (G / self.W[None] ** 2).ravel()
