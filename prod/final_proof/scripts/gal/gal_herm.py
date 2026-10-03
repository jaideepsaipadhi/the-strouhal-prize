"""gal_herm.py -- v97 Hermite OUTER ZONE for the Galerkin polar solver (opt-in: env GAL_HERM="r_d,n,s,m0[,Nth]").

Design (docs a370/370_CONFINEMENT.md, a372/372_PROTOTYPE.md, ledger v95-v96; HERM_RUNBOOK.md):
  inner zone  (dofs NOT supported in [r_d, R])  : psi = sum c[k,m,j] e^{ik tau} e^{im th} phi_j(r),   |m| <= M_in (= size M)
  outer zone  (dofs supported in [r_d, R])      : psi = sum c[k,m,j] e^{im th} phi_j      (|m| <= m0)
                                                  + sum d[k,a,j] g_a(r, th) phi_j(r),   a in parity class of k
     g_a = h_a(z) (orthonormal Hermite function He_a(z) e^{-z^2/4}/sqrt(sqrt(2 pi) a!)),  a < n
     g_n = th - pi erf(z/2)                                   (psi closure column, doc 372)
     z = sigma/(s sqrt(nu)),  sigma = 2 sqrt(r) sin(th/2),  th in (-pi, pi]
  Fix(S): harmonic k keeps parity (-1)^{k+1} in th: k even -> odd a + erf column, k odd -> even a.
INTERFACE (the simplest correct option, documented): SHARED OVERLAP ELEMENT.  The 3 C^2 vertex functions at the node
  r_d belong to the inner zone (Fourier |m| <= M_in) and extend over the first outer element; the outer functions
  (Hermite and |m| <= m0) live on dofs with support in [r_d, R] and vanish with phi, phi', phi'' at r_d.  The trial
  space is therefore globally C^2 (H^3, as the Stokes pairing needs) BY CONSTRUCTION -- no projection, no penalty, no
  least-squares interface rows.  Exactly the ZONE_SPEC sec.2 mechanism with the outer angular space swapped.
ASSEMBLY: inner quadrature points: the existing Core at band M_in (alias-free products, unchanged code).  Outer
  quadrature points: (r, th) quadrature -- per radial Gauss node a mapped trapezoid rule th = t - a sin t (spectral for
  smooth periodic integrands, clustered on the wake th = 0); tau stays spectral (direct convolution in k, truncated
  at K).  Rows: Fourier tests via the th-quadrature Fourier coefficients of F fed to Core._accum (incl. the pressure
  harmonics of the r=1/R dofs); Hermite tests via A y = curl(zeta_y z^) + grad pi_y; pi_y only for the q=2 trace dof
  (its q=0/q=1 rows are boundary rows) = sum_m beta_{a,m}(R) pi_{m}.
BOUNDARY (r = R): total trace psi^(d)(R, th) -> Fourier coefficients |m| <= Mb (th-quadrature) -> gal_bc Closure(Mb).rows
  per k (existing DtN symbol/tables) -> Fourier trace rows (|m| <= m0) take the row coefficients, Hermite trace rows take
  the L2 projection sum_m row_m conj(beta_{a,m}(R)) (row A without its m = 0 entry, as in gal_bc).
JACOBIAN: matrix-free.  The residual is exactly quadratic in the field coefficients (products, linear boundary rows,
  linear drag/phase), so J v_f = [F(x + h v_f) - F(x - h v_f)] / 2h is EXACT for any h (polarisation, roundoff only);
  the Omega column dF/dOmega is a cached 4th-order difference (momentum is affine in Omega; DtN rows symbol/Taylor).
PC: dense LU of J(x) per harmonic-block structure is NOT exploited: small sizes only (see HERM_RUNBOOK.md).
GAL_HERM unset: nothing in gal_core/gal_newton/gal_pc/gal_bc changes (this module is never imported).
"""
import os, sys, math, time, json
import numpy as np
from scipy.special import erf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_core as gc
import gal_fourier as gf
import gal_bc as gbc
from gal_zone import zone_bounds, _dof_elems

TWO_PI = 2 * np.pi


# ------------------------------------------------------------------------------------------------ env
def env_herm(val=None):
    """GAL_HERM="r_d,n,s,m0[,Nth[,Mb]]" -> dict or None (unset/''/'0').  r_d may be '~x' (nearest node)."""
    v = os.environ.get("GAL_HERM", "") if val is None else val
    v = v.strip()
    if v in ("", "0"):
        return None
    p = v.split(",")
    if len(p) < 4:
        raise ValueError("GAL_HERM=%r: want r_d,n,s,m0[,Nth[,Mb]]" % v)
    out = dict(r_d=p[0], n=int(p[1]), s=float(p[2]), m0=int(p[3]))
    out["Nth"] = int(p[4]) if len(p) > 4 and p[4] else 1024
    out["Mb"] = int(p[5]) if len(p) > 5 and p[5] else None
    return out


def _resolve_rd(basis, r_d):
    if isinstance(r_d, str) and r_d.startswith("~"):
        nodes = np.asarray(basis.nodes)
        return float(nodes[int(np.argmin(abs(nodes - float(r_d[1:]))))])
    return float(r_d)


# ------------------------------------------------------------------------------------------------ Hermite functions
def herm_z(z, n, nder=3):
    """(nder+1, n, *z.shape): z-derivatives 0..nder of orthonormal Hermite functions h_j(z), j < n."""
    H = np.zeros((nder + 1, max(n, 1)) + z.shape)
    with np.errstate(under="ignore"):
        H[0, 0] = np.exp(-z * z / 4) / (2 * np.pi) ** 0.25
    if n > 1:
        H[0, 1] = z * H[0, 0]
    for j in range(1, n - 1):
        H[0, j + 1] = (z * H[0, j] - math.sqrt(j) * H[0, j - 1]) / math.sqrt(j + 1)
    for q in range(1, nder + 1):
        for j in range(n):
            t = -0.5 * z * H[q - 1, j]
            if j:
                t = t + math.sqrt(j) * H[q - 1, j - 1]
            if q >= 2:
                t = t - 0.5 * (q - 1) * H[q - 2, j]
            H[q, j] = t
    return H[:, :n]


def ang_derivs(r, th, n, sc, erfcol=True):
    """Angular functions g_a(r, th) and their (r, th) derivatives.  r: (nq,), th: (nq, Nt).
    Returns dict {(al, be): (na, nq, Nt)} for al + be <= 3.  na = n + erfcol."""
    rr = r[:, None]
    sr = np.sqrt(rr)
    S = 2 * np.sin(th / 2) / sc
    S1 = np.cos(th / 2) / sc
    S2, S3 = -S / 4, -S1 / 4
    z = sr * S
    zr, zrr, zrrr = S / (2 * sr), -S / (4 * rr * sr), 3 * S / (8 * rr * rr * sr)
    zt, zrt, zrrt = sr * S1, S1 / (2 * sr), -S1 / (4 * rr * sr)
    ztt, zrtt, zttt = sr * S2, S2 / (2 * sr), sr * S3
    H = herm_z(z, n, 3) if n else np.zeros((4, 0) + z.shape)
    if erfcol:
        c0 = -math.sqrt(math.pi) * (2 * math.pi) ** 0.25
        h0 = herm_z(z, 1, 2)[:, 0]
        Q = np.stack([-math.pi * erf(z / 2), c0 * h0[0], c0 * h0[1], c0 * h0[2]])
        H = np.concatenate([H, Q[:, None]], axis=1)
    h0, h1, h2, h3 = H
    g = {}
    g[(0, 0)] = h0.copy()
    g[(1, 0)] = h1 * zr
    g[(0, 1)] = h1 * zt
    g[(2, 0)] = h2 * zr ** 2 + h1 * zrr
    g[(1, 1)] = h2 * zr * zt + h1 * zrt
    g[(0, 2)] = h2 * zt ** 2 + h1 * ztt
    g[(3, 0)] = h3 * zr ** 3 + 3 * h2 * zr * zrr + h1 * zrrr
    g[(2, 1)] = h3 * zr ** 2 * zt + h2 * (2 * zr * zrt + zrr * zt) + h1 * zrrt
    g[(1, 2)] = h3 * zr * zt ** 2 + h2 * (zr * ztt + 2 * zt * zrt) + h1 * zrtt
    g[(0, 3)] = h3 * zt ** 3 + 3 * h2 * zt * ztt + h1 * zttt
    if erfcol:                                  # the th term of th - pi erf(z/2)
        g[(0, 0)][-1] += th
        g[(0, 1)][-1] += 1.0
    return g


def coef_arrays(g, r):
    """Coefficient arrays of the fields of psi = g phi(r): X = sum_d Coef[X][:, d] phi^(d).  Each (na, 4, nq, Nt)."""
    ri = (1.0 / r)[None, :, None]
    G = lambda a, b: g[(a, b)]
    Z = np.zeros_like(g[(0, 0)])
    out = {}
    out["ur"] = np.stack([G(0, 1) * ri, Z, Z, Z], 1)
    out["ut"] = np.stack([-G(1, 0), -G(0, 0), Z, Z], 1)
    out["z"] = np.stack([-(G(2, 0) + G(1, 0) * ri + G(0, 2) * ri ** 2), -(2 * G(1, 0) + G(0, 0) * ri), -G(0, 0), Z], 1)
    out["zr"] = np.stack([-(G(3, 0) + G(2, 0) * ri - G(1, 0) * ri ** 2 + G(1, 2) * ri ** 2 - 2 * G(0, 2) * ri ** 3),
                          -(3 * G(2, 0) + 2 * G(1, 0) * ri - G(0, 0) * ri ** 2 + G(0, 2) * ri ** 2),
                          -(3 * G(1, 0) + G(0, 0) * ri), -G(0, 0)], 1)
    out["zt"] = np.stack([-(G(2, 1) + G(1, 1) * ri + G(0, 3) * ri ** 2), -(2 * G(1, 1) + G(0, 1) * ri), -G(0, 1), Z], 1)
    return out


def th_grid(N, a):
    """mapped trapezoid th = t - a sin t on t in [-pi, pi): nodes and weights (sum = 2 pi)."""
    t = -np.pi + TWO_PI * np.arange(N) / N
    return t - a * np.sin(t), (TWO_PI / N) * (1 - a * np.cos(t))


def conv_k(A, B, K):
    """tau product of coefficient arrays (2K+1, ...) truncated to |k| <= K (exact, direct)."""
    out = np.zeros(np.broadcast_shapes(A.shape, B.shape), complex)
    for k1 in range(-K, K + 1):
        lo, hi = max(-K, -K + k1), min(K, K + k1)      # k = k1 + k2, |k2| <= K
        if lo > hi:
            continue
        out[K + lo:K + hi + 1] += A[K + k1] * B[K + lo - k1:K + hi - k1 + 1]
    return out


class TSQR:
    """incremental least squares min |W^(1/2)(A x - y)| by streamed QR (no normal equations: cond is not squared)."""

    def __init__(self, ncol):
        self.R = np.zeros((0, ncol), complex)
        self.qy = np.zeros(0, complex)

    def add(self, A, y, w):
        sw = np.sqrt(w)
        M = np.concatenate([self.R, A * sw[:, None]])
        z = np.concatenate([self.qy, y * sw])
        Q, self.R = np.linalg.qr(M, mode="reduced")
        self.qy = Q.conj().T @ z

    def solve(self, rcond=1e-14):
        sc = np.maximum(np.linalg.norm(self.R, axis=0), 1e-300)
        return np.linalg.lstsq(self.R / sc, self.qy, rcond=rcond)[0] / sc


# ------------------------------------------------------------------------------------------------ the space
class HermSpace:
    def __init__(self, size, r_d, n, s, m0, Nth=1024, Mb=None, erfcol=True, map_a=None, cache=True, nu=None):
        self.size = gc.size_str(size)
        C = self.C = gc._core_for(self.size)
        if getattr(C, "zone", None) is not None or C.enriched:
            raise ValueError("GAL_HERM: refuses Z/X sizes (single-zone Fourier inner core only)")
        b = self.b = C.basis
        self.K, self.Mi, self.n_b = C.K, C.M, C.n
        self.nu = C.nu if nu is None else nu
        self.n, self.s, self.m0, self.Nth, self.erfcol = int(n), float(s), int(m0), int(Nth), bool(erfcol)
        if not (0 <= self.m0 <= self.Mi):
            raise ValueError("GAL_HERM: need 0 <= m0 <= M_in")
        self.sc = self.s * math.sqrt(self.nu)
        self.i_d, self.r_d = zone_bounds(b, _resolve_rd(b, r_d))
        sup = _dof_elems(b)
        outer = np.array([len(q) > 0 and min(q) >= self.i_d for q in sup])
        self.outer = outer
        self.out_idx = np.flatnonzero(outer)
        self.no = len(self.out_idx)
        self.R = float(b.nodes[-1])
        self.ti = np.asarray(b.trace_idx)
        self.tio = np.searchsorted(self.out_idx, self.ti)
        assert np.all(self.out_idx[self.tio] == self.ti)
        mv = np.abs(gf.mvec(self.Mi))
        self.actc = (mv <= self.m0)[:, None] | ~outer[None, :]               # (2Mi+1, n)
        self.na = self.n + int(self.erfcol)
        par = np.array([(-1) ** a for a in range(self.n)] + ([-1] if self.erfcol else []))
        self.par = par
        self.actd = np.array([par == (-1) ** (abs(k) + 1) for k in range(-self.K, self.K + 1)]).reshape(2 * self.K + 1, self.na)
        # packing layout
        self.mrows = gf.fixS_mrows(self.K, self.Mi)
        self._rowmask = self.actc[self.Mi + self.mrows]
        self.Lc = int(self._rowmask.sum())
        self.ak = [np.flatnonzero(self.actd[self.K + k]) for k in range(self.K + 1)]
        self.Ld = len(self.ak[0]) * self.no + sum(2 * len(self.ak[k]) * self.no for k in range(1, self.K + 1))
        self.x_len = self.Lc + self.Ld + 1
        # quadrature split
        rq, wq = C.rq, C.wq
        nin = int(np.sum(rq < self.r_d))
        assert np.all(rq[nin:] > self.r_d)
        ch = C.chunk
        self.in_chunks = [(s_, min(nin, s_ + ch)) for s_ in range(0, nin, ch)]
        self.out_chunks = [(s_, min(len(rq), s_ + ch)) for s_ in range(nin, len(rq), ch)]
        self.map_a = 0.9 if (map_a is None and self.na) else (0.0 if map_a is None else float(map_a))
        self._cache = {} if cache else None
        # boundary band and beta(R)
        self.Mb = int(Mb) if Mb else self._auto_Mb()
        self._beta()
        self._pressure_setup()

    # ---------------------------------------------------------------- per-chunk data
    def _chunk(self, s_, e_):
        key = (s_, e_)
        if self._cache is not None and key in self._cache:
            return self._cache[key]
        C = self.C
        r, w = C.rq[s_:e_], C.wq[s_:e_]
        t, wt = th_grid(self.Nth, self.map_a)
        th = np.broadcast_to(t, (len(r), self.Nth)).copy()
        wth = np.broadcast_to(wt, (len(r), self.Nth)).copy()
        E = np.exp(1j * gf.mvec(self.Mi)[None, :, None] * th[:, None, :])        # (nq, 2Mi+1, Nt)
        phi = np.stack([self.b.eval(r, d)[:, self.out_idx] for d in range(4)])   # (4, nq, no)
        d = dict(r=r, w=w, th=th, wth=wth, E=E, phi=phi)
        if self.na:
            g = ang_derivs(r, th, self.n, self.sc, self.erfcol)
            d["coef"] = coef_arrays(g, r)
            d["P"] = self._pressure_grid(r, th)                                    # (Pr, Pt) (na, nq, Nt)
        if self._cache is not None:
            self._cache[key] = d
        return d

    # ---------------------------------------------------------------- boundary data
    def _auto_Mb(self):
        if not self.na:
            return self.Mi
        t, wt = th_grid(8192, 0.5)
        g = ang_derivs(np.array([self.R]), t[None, :], self.n, self.sc, self.erfcol)[(0, 0)][:, 0]
        Mt = 2048
        m = np.arange(-Mt, Mt + 1)
        B = (g * wt) @ np.exp(-1j * np.outer(t, m)) / TWO_PI
        tail = np.max(abs(B), axis=0)
        big = np.flatnonzero(tail > 1e-13 * tail.max())
        return int(max(self.Mi, np.max(abs(m[big]))))

    def _beta(self):
        """beta[al][a, m] = Fourier coefficient of d^al/dr^al g_a(R, th), |m| <= Mb (th-quadrature)."""
        Mb = self.Mb
        self.beta = np.zeros((4, self.na, 2 * Mb + 1), complex)
        if not self.na:
            return
        t, wt = th_grid(max(8192, 8 * Mb), 0.5)
        g = ang_derivs(np.array([self.R]), t[None, :], self.n, self.sc, self.erfcol)
        Em = np.exp(-1j * np.outer(t, np.arange(-Mb, Mb + 1))) * wt[:, None] / TWO_PI
        for al in range(4):
            self.beta[al] = g[(al, 0)][:, 0] @ Em

    def _pressure_setup(self):
        """pi of the Fourier function e^{im th} phi_j, j = q=2 trace dof (phi = phi' = 0 at R and r = 1): pa_m, pb_m."""
        Mp = self.Mb
        j2 = self.ti[2]
        R = self.R
        p2 = float(self.b.eval(np.array([R]), 2)[0, j2])
        for d in range(2):
            assert abs(self.b.eval(np.array([R]), d)[0, j2]) < 1e-12 and abs(self.b.eval(np.array([1.0]), d)[0, j2]) < 1e-12
        m = np.arange(-Mp, Mp + 1).astype(float)
        mu = np.abs(m)
        zR = -p2 * np.ones_like(m)
        gR = -1j * m * zR / R
        with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
            eps = R ** (-mu)
            det = mu ** 2 / R * (1 - eps ** 2)
            a = (mu * gR) / det
            bb = (mu * eps * gR) / det
        a[mu == 0] = 0
        bb[mu == 0] = 0
        self.pa2, self.pb2, self.mp = a, bb, m

    def _pi_m(self, r):
        """pi_m(r), dpi_m(r) for |m| <= Mp: (nr, 2Mp+1)."""
        mu = np.abs(self.mp)[None, :]
        rr = r[:, None]
        with np.errstate(under="ignore", over="ignore", invalid="ignore"):
            q1 = (rr / self.R) ** mu
            q2 = np.where(self.pb2[None, :] != 0, rr ** (-mu), 0.0)
        pi = self.pa2 * q1 + self.pb2 * q2
        dpi = mu * (self.pa2 * q1 - self.pb2 * q2) / rr
        return pi, dpi

    def _pressure_grid(self, r, th):
        pi, dpi = self._pi_m(r)
        B = self.beta[0]                                                     # (na, 2Mp+1)
        Pr = np.zeros((self.na, len(r), th.shape[1]), complex)
        Pt = np.zeros_like(Pr)
        for q in range(len(r)):
            E = np.exp(1j * np.outer(self.mp, th[q]))                         # (2Mp+1, Nt)
            Pr[:, q] = (B * dpi[q]) @ E
            Pt[:, q] = (B * (1j * self.mp / r[q]) * pi[q]) @ E
        return Pr, Pt

    # ---------------------------------------------------------------- pack / unpack
    def unpack(self, x):
        x = np.asarray(x, float)
        if len(x) != self.x_len:
            raise ValueError("herm unpack: len %d != x_len %d" % (len(x), self.x_len))
        P = np.zeros(self._rowmask.shape)
        P[self._rowmask] = x[:self.Lc]
        c = gf.unpack(P, self.K, self.Mi, -1)
        d = np.zeros((2 * self.K + 1, self.na, self.no), complex)
        p = self.Lc
        K, no = self.K, self.no
        a0 = self.ak[0]
        d[K, a0] = x[p:p + len(a0) * no].reshape(len(a0), no); p += len(a0) * no
        for k in range(1, K + 1):
            ak = self.ak[k]; L = len(ak) * no
            d[K + k, ak] = (x[p:p + L] + 1j * x[p + L:p + 2 * L]).reshape(len(ak), no); p += 2 * L
            d[K - k] = np.conj(d[K + k])
        return c, d, float(x[-1])

    def pack(self, c, d, Om):
        K = self.K
        parts = [gf.pack(c, -1)[self._rowmask]]
        parts.append(d[K, self.ak[0]].real.ravel())
        for k in range(1, K + 1):
            v = d[K + k, self.ak[k]].ravel()
            parts += [v.real, v.imag]
        return np.concatenate(parts + [[Om]])

    def symmetrize(self, c, d):
        c = gf.P_S(gf.make_real(c), -1) * self.actc[None]
        d = d * self.actd[:, :, None]
        K = self.K
        d[K] = d[K].real
        for k in range(1, K + 1):
            d[K - k] = np.conj(d[K + k])
        return c, d

    # ---------------------------------------------------------------- fields at outer points
    def outer_fields(self, c, d, ch):
        """grid fields (2K+1, nq, Nt): ur, ut, z, zr, zt of the PERTURBATION (Fourier c + Hermite d)."""
        C = self.C
        r = ch["r"]
        ur, ut, z, z1 = C.fields(c, r)
        mv = gf.mvec(self.Mi)[None, :, None]
        E = ch["E"]
        tog = lambda X: np.einsum("kmq,qmt->kqt", X, E, optimize=True)
        F = dict(ur=tog(ur), ut=tog(ut), z=tog(z), zr=tog(z1), zt=tog(1j * mv * z))
        if self.na and np.any(d):
            D = np.einsum("kaj,dqj->dkaq", d, ch["phi"], optimize=True)          # (4, 2K+1, na, nq)
            for X, A in ch["coef"].items():
                F[X] = F[X] + np.einsum("dkaq,adqt->kqt", D, A, optimize=True)
        return F

    def base_grid(self, ch):
        C = self.C
        br, bt, bz, bz1 = C.base_fields(ch["r"])
        mv = gf.mvec(self.Mi)[None, :, None]
        E = ch["E"]
        tog = lambda X: np.einsum("mq,qmt->qt", X[self.K], E, optimize=True)
        return dict(ur=tog(br), ut=tog(bt), z=tog(bz), zr=tog(bz1), zt=tog(1j * mv * bz))

    def momentum_grid(self, Fd, ch, Om, mode="ns"):
        """velocity-form F_r, F_th on the grid (2K+1, nq, Nt).  mode 'ns' = gal_core; 'oseen' = linear Oseen about
        the uniform stream U = e_x (manufactured test: no base cylinder flow, no self-interaction)."""
        K = self.K
        r = ch["r"][None, :, None]
        kk = 1j * Om * gf.kvec(K)[:, None, None]
        if mode == "ns":
            B = self.base_grid(ch)
            Z, Ur, Ut = Fd["z"].copy(), Fd["ur"].copy(), Fd["ut"].copy()
            Zr, Zt = Fd["zr"].copy(), Fd["zt"].copy()
            Z[K] += B["z"]; Ur[K] += B["ur"]; Ut[K] += B["ut"]; Zr[K] += B["zr"]; Zt[K] += B["zt"]
            Nr = -conv_k(Z, Ut, K)
            Nt = conv_k(Z, Ur, K)
        else:
            th = ch["th"][None]
            Z, Zr, Zt = Fd["z"], Fd["zr"], Fd["zt"]
            Nr = -Z * (-np.sin(th))
            Nt = Z * np.cos(th)
        Fr = kk * Fd["ur"] + self.nu * Zt / r + Nr
        Ft = kk * Fd["ut"] - self.nu * Zr + Nt
        return Fr, Ft

    def test_outer(self, Rc, Rd, Fr, Ft, ch, fourier=True):
        """Rc += Fourier rows, Rd += Hermite rows from grid F on one outer chunk."""
        r, w, wth = ch["r"], ch["w"], ch["wth"]
        if fourier:
            Ec = np.conj(ch["E"]) / TWO_PI
            fh = lambda X: np.einsum("kqt,qmt->kmq", X * wth[None], Ec, optimize=True)
            self.C._accum(Rc, fh(Fr), fh(Ft), r, w)
        if self.na:
            A = ch["coef"]
            W = (w * r)
            Pr_ = np.einsum("kqt,adqt->kadq", Fr * wth[None], A["zt"], optimize=True) / r[None, None, None, :]
            Pt_ = np.einsum("kqt,adqt->kadq", Ft * wth[None], A["zr"], optimize=True)
            Rd += np.einsum("kadq,dqj->kaj", (Pr_ - Pt_) * W, ch["phi"], optimize=True)
            # pressure of the q=2 trace dof (Hermite angular), rows q=2 only
            Pr, Pt = ch["P"]
            j2 = self.tio[2]
            phi2 = ch["phi"][0][:, j2]                       # (nq,) value of phi_j2 is irrelevant: pi is GLOBAL
            Rd[:, :, j2] += np.einsum("kqt,aqt,q->ka", Fr * wth[None], np.conj(Pr), W, optimize=True) + \
                np.einsum("kqt,aqt,q->ka", Ft * wth[None], np.conj(Pt), W, optimize=True)
        return Rc, Rd

    def _inner_pressure(self, Rd, Fr, Ft, r, w):
        """Hermite q=2 trace rows at INNER points: sum_{|m| <= M_in} conj(beta_{a,m}) <F_m, grad pi_m>."""
        if not self.na:
            return
        Mi, Mp = self.Mi, self.Mb
        pi, dpi = self._pi_m(r)
        sl = slice(Mp - Mi, Mp + Mi + 1)
        m = self.mp[sl]
        Ar = dpi[:, sl]                                   # (nq, 2Mi+1)
        At = 1j * m[None, :] * pi[:, sl] / r[:, None]
        W = TWO_PI * w * r
        G = np.einsum("kmq,qm,q->km", Fr, np.conj(Ar), W) + np.einsum("kmq,qm,q->km", Ft, np.conj(At), W)
        Rd[:, :, self.tio[2]] += G @ np.conj(self.beta[0][:, sl]).T

    def inner_neglect(self):
        """bound of the dropped |m| > M_in pressure content at inner points: max_a sum_{|m|>Mi} |beta| (r_d/R)^|m|."""
        if not self.na:
            return 0.0
        mu = np.abs(self.mp)
        sel = mu > self.Mi
        return float(np.max(np.sum(abs(self.beta[0][:, sel]) * (self.r_d / self.R) ** mu[sel], axis=1)))

    # ---------------------------------------------------------------- boundary rows
    def boundary(self, Rc, Rd, c, d, Om):
        K, Mi, Mb, no = self.K, self.Mi, self.Mb, self.no
        b = self.b
        Re = 2.0 / self.nu
        cl = gbc.closure_for(Mb, self.R, Re)
        Tf = gbc.trace_coeffs(b, c, self.R)                                    # (2K+1, 2Mi+1, 4)
        T = np.zeros((2 * K + 1, 2 * Mb + 1, 4), complex)
        T[:, Mb - Mi:Mb + Mi + 1] = Tf
        if self.na:
            ph = np.stack([b.eval(np.array([self.R]), dd)[0, self.out_idx] for dd in range(4)])   # (4, no)
            Dv = np.einsum("kaj,dj->dka", d, ph)                               # (4, 2K+1, na)
            for dd in range(4):
                for al in range(dd + 1):
                    T[:, :, dd] += math.comb(dd, al) * (Dv[dd - al] @ self.beta[al])
        D = float(np.real(gbc.drag_functional(b, c, self.nu)[0][K]))
        T0 = gbc._base_trace(self.R, Mb)
        ti, tio = self.ti, self.tio
        nz = np.arange(2 * Mb + 1) != Mb
        bc0 = np.conj(self.beta[0])                                            # (na, 2Mb+1)
        fs = slice(Mb - Mi, Mb + Mi + 1)
        nzi = np.arange(2 * Mi + 1) != Mi
        for kk in range(-K, K + 1):
            Tk = T[K + kk].T.copy()
            if kk == 0:
                Tk = Tk + T0
            A, Bw = cl.rows(kk, Om, Tk, D)
            Rc[K + kk, nzi, ti[0]] = A[fs][nzi]
            Rc[K + kk, :, ti[1]] = Bw[fs]
            if self.na:
                Rd[K + kk, :, tio[0]] = bc0[:, nz] @ A[nz]
                Rd[K + kk, :, tio[1]] = bc0 @ Bw
        return Rc, Rd

    # ---------------------------------------------------------------- residual
    def residual_arrays(self, c, d, Om, bc=True):
        C, K = self.C, self.K
        Rc = np.zeros((2 * K + 1, 2 * self.Mi + 1, self.n_b), complex)
        Rd = np.zeros((2 * K + 1, self.na, self.no), complex)
        for s_, e_ in self.in_chunks:
            r, w = C.rq[s_:e_], C.wq[s_:e_]
            Fr, Ft = C.momentum(c, Om, r)
            C._accum(Rc, Fr, Ft, r, w)
            self._inner_pressure(Rd, Fr, Ft, r, w)
        for s_, e_ in self.out_chunks:
            ch = self._chunk(s_, e_)
            Fd = self.outer_fields(c, d, ch)
            Fr, Ft = self.momentum_grid(Fd, ch, Om)
            self.test_outer(Rc, Rd, Fr, Ft, ch)
        if bc:
            self.boundary(Rc, Rd, c, d, Om)
        Rc[:, ~self.actc] = 0
        Rd *= self.actd[:, :, None]
        return Rc, Rd

    def residual(self, x):
        c, d, Om = self.unpack(x)
        Rc, Rd = self.residual_arrays(c, d, Om)
        ref = gc.PHASE_REF.get(self.size)
        ph = gc.phase_row(c, ref, self.K) if ref is not None else 0.0
        return self.pack(Rc, Rd, ph)

    # ---------------------------------------------------------------- Jacobian (exact polarisation)
    def make_jac(self):
        st = {}
        def dFdOm(x):
            key = x.tobytes()
            if st.get("key") != key:
                h = 1e-3 * max(1.0, abs(x[-1]))
                e = np.zeros_like(x); e[-1] = h
                F = lambda t: self.residual(x + t * e)
                st["v"] = (-F(2) + 8 * F(1) - 8 * F(-1) + F(-2)) / (12 * h)
                st["key"] = key
            return st["v"]
        def jac(x, v):
            v = np.asarray(v, float)
            vf = v.copy(); vf[-1] = 0.0
            nv = np.linalg.norm(vf)
            out = np.zeros(self.x_len)
            if nv > 0:
                h = max(np.linalg.norm(x[:-1]), 1.0) / nv
                out = (self.residual(x + h * vf) - self.residual(x - h * vf)) / (2 * h)
            if v[-1] != 0:
                out = out + v[-1] * dFdOm(x)
            return out
        return jac

    def dense_jac(self, x, jac=None, log=None):
        jac = jac or self.make_jac()
        n = self.x_len
        J = np.zeros((n, n))
        t0 = time.time()
        for i in range(n):
            e = np.zeros(n); e[i] = 1.0
            J[:, i] = jac(x, e)
            if log and i and i % 500 == 0:
                log("  dense J col %d/%d %.0fs" % (i, n, time.time() - t0))
        return J

    # ---------------------------------------------------------------- batched linearisation -> dense J (small sizes)
    def _x_totals_inner(self, c, Om, r):
        C = self.C
        ur, ut, z, z1 = C.fields(c, r)
        br, bt, bz, bz1 = C.base_fields(r)
        return z + bz, ur + br, ut + bt

    def _lin_inner(self, ich, c0, Om, cb):
        """linearised rows of inner chunk ich for batch cb (B, 2K+1, 2Mi+1, n): (Rc (B,..), Rd (B,..))."""
        C, K = self.C, self.K
        s_, e_ = ich
        r, w = C.rq[s_:e_], C.wq[s_:e_]
        B = cb.shape[0]
        ph = [self.b.eval(r, d) for d in range(4)]
        ps = [np.einsum("bkmj,qj->kmqb", cb, ph[d], optimize=True) for d in range(4)]
        m = C.mv[None, :, None, None]
        ri = (1 / r)[None, None, :, None]
        p0, p1, p2, p3 = ps
        ur, ut = 1j * m * p0 * ri, -p1
        z = -(p2 + p1 * ri - m ** 2 * p0 * ri ** 2)
        z1 = -(p3 + p2 * ri - p1 * ri ** 2 - m ** 2 * p1 * ri ** 2 + 2 * m ** 2 * p0 * ri ** 3)
        Z0, Ur0, Ut0 = (np.ascontiguousarray(np.broadcast_to(a[..., None], a.shape + (B,))) for a in self._x_totals_inner(c0, Om, r))
        P = lambda a, b_: gf.product(a, b_, K, self.Mi)
        kk = 1j * Om * gf.kvec(K)[:, None, None, None]
        Fr = kk * ur + self.nu * 1j * m * z * ri - P(Z0, ut) - P(z, Ut0)
        Ft = kk * ut - self.nu * z1 + P(Z0, ur) + P(z, Ur0)
        W = (TWO_PI * w * r)[None, None, :, None]
        Ar, At = C.test_fields(r)
        Rc = np.einsum("kmqb,mqj->bkmj", Fr * W, Ar.conj(), optimize=True) + \
            np.einsum("kmqb,mqj->bkmj", Ft * W, At.conj(), optimize=True)
        Rd = np.zeros((B, 2 * K + 1, self.na, self.no), complex)
        if self.na:
            Mi, Mp = self.Mi, self.Mb
            pi, dpi = self._pi_m(r)
            sl = slice(Mp - Mi, Mp + Mi + 1)
            mm = self.mp[sl]
            Apr, Apt = dpi[:, sl], 1j * mm[None, :] * pi[:, sl] / r[:, None]
            G = np.einsum("kmqb,qm->bkm", Fr * W, np.conj(Apr), optimize=True) + \
                np.einsum("kmqb,qm->bkm", Ft * W, np.conj(Apt), optimize=True)
            Rd[:, :, :, self.tio[2]] = G @ np.conj(self.beta[0][:, sl]).T
        return Rc, Rd

    def _chunk_lin(self, ch):
        """batched-layout chunk data (cached): Fourier grid matrices and (q, a*4+d, t) coefficient layout."""
        if "L" in ch:
            return ch["L"]
        L = {}
        L["Ec"] = np.conj(ch["E"]).transpose(0, 2, 1) / TWO_PI * ch["wth"][:, :, None]       # (q, t, m)
        if self.na:
            nq, Nt = ch["th"].shape
            for X, A in ch["coef"].items():
                L[X] = np.ascontiguousarray(A.transpose(2, 0, 1, 3).reshape(nq, self.na * 4, Nt))
            L["zt_T"] = np.ascontiguousarray((L["zt"] * ch["wth"][:, None, :]).transpose(0, 2, 1))
            L["zr_T"] = np.ascontiguousarray((L["zr"] * ch["wth"][:, None, :]).transpose(0, 2, 1))
            Pr, Pt = ch["P"]
            L["Pr_T"] = np.ascontiguousarray((np.conj(Pr) * ch["wth"][None]).transpose(1, 2, 0))   # (q, t, a)
            L["Pt_T"] = np.ascontiguousarray((np.conj(Pt) * ch["wth"][None]).transpose(1, 2, 0))
        if self._cache is not None:
            ch["L"] = L
        return L

    def _lin_outer(self, ch, tot, Om, cb, db):
        """linearised rows of an outer chunk for batch (cb, db); tot = x totals on the grid (k, q, t)."""
        C, K, K2 = self.C, self.K, 2 * self.K + 1
        L = self._chunk_lin(ch)
        r, w = ch["r"], ch["w"]
        nq, Nt = ch["th"].shape
        B = cb.shape[0]
        M2 = 2 * self.Mi + 1
        ph = [self.b.eval(r, d) for d in range(4)]
        ps = [np.einsum("bkmj,qj->qbkm", cb, ph[d], optimize=True) for d in range(4)]
        m = C.mv[None, None, None, :]
        ri = (1 / r)[:, None, None, None]
        p0, p1, p2, p3 = ps
        co = dict(ur=1j * m * p0 * ri, ut=-p1, z=-(p2 + p1 * ri - m ** 2 * p0 * ri ** 2),
                  zr=-(p3 + p2 * ri - p1 * ri ** 2 - m ** 2 * p1 * ri ** 2 + 2 * m ** 2 * p0 * ri ** 3))
        co["zt"] = 1j * m * co["z"]
        F = {X: np.matmul(V.reshape(nq, B * K2, M2), ch["E"]).reshape(nq, B, K2, Nt) for X, V in co.items()}
        if self.na and np.any(db):
            D = np.stack([np.einsum("bkaj,qj->qbka", db, ch["phi"][d], optimize=True) for d in range(4)], -1)
            D = D.reshape(nq, B * K2, self.na * 4)
            for X in F:
                F[X] = F[X] + np.matmul(D, L[X]).reshape(nq, B, K2, Nt)
        Z0, Ur0, Ut0 = (np.transpose(tot[X], (1, 0, 2))[:, None] for X in ("z", "ur", "ut"))   # (q,1,k,t)
        def cv(A, Bm):        # tau convolution along axis 2, truncated
            out = np.zeros(np.broadcast_shapes(A.shape, Bm.shape), complex)
            for k1 in range(-K, K + 1):
                lo, hi = max(-K, -K + k1), min(K, K + k1)
                out[:, :, K + lo:K + hi + 1] += A[:, :, K + k1:K + k1 + 1] * Bm[:, :, K + lo - k1:K + hi - k1 + 1]
            return out
        kk = 1j * Om * gf.kvec(K)[None, None, :, None]
        rr = r[:, None, None, None]
        Fr = kk * F["ur"] + self.nu * F["zt"] / rr - cv(Z0, F["ut"]) - cv(F["z"], Ut0)
        Ft = kk * F["ut"] - self.nu * F["zr"] + cv(Z0, F["ur"]) + cv(F["z"], Ur0)
        Frf, Ftf = Fr.reshape(nq, B * K2, Nt), Ft.reshape(nq, B * K2, Nt)
        fr = np.matmul(Frf, L["Ec"]).reshape(nq, B, K2, M2)
        ft = np.matmul(Ftf, L["Ec"]).reshape(nq, B, K2, M2)
        W = (TWO_PI * w * r)[:, None, None, None]
        Ar, At = C.test_fields(r)
        Rc = np.einsum("qbkm,mqj->bkmj", fr * W, Ar.conj(), optimize=True) + \
            np.einsum("qbkm,mqj->bkmj", ft * W, At.conj(), optimize=True)
        Rd = np.zeros((B, K2, self.na, self.no), complex)
        if self.na:
            Wq = (w * r)
            Pr_ = np.matmul(Frf, L["zt_T"]).reshape(nq, B, K2, self.na, 4) / r[:, None, None, None, None]
            Pt_ = np.matmul(Ftf, L["zr_T"]).reshape(nq, B, K2, self.na, 4)
            Rd += np.einsum("qbkad,dqj,q->bkaj", Pr_ - Pt_, ch["phi"], Wq, optimize=True)
            G = np.matmul(Frf, L["Pr_T"]) + np.matmul(Ftf, L["Pt_T"])                 # (q, B*K2, a)
            Rd[:, :, :, self.tio[2]] += np.einsum("qba,q->ba", G, Wq).reshape(B, K2, self.na)
        return Rc, Rd

    def _bc_rows_mask(self):
        K2 = 2 * self.K + 1
        mc = np.zeros((K2, 2 * self.Mi + 1, self.n_b), bool)
        nzi = np.arange(2 * self.Mi + 1) != self.Mi
        mc[:, nzi, self.ti[0]] = True
        mc[:, :, self.ti[1]] = True
        md = np.zeros((K2, self.na, self.no), bool)
        md[:, :, self.tio[0]] = True
        md[:, :, self.tio[1]] = True
        return mc, md

    def dense_jac_fast(self, x, B=128, log=None, dFdOm=None):
        """exact dense Jacobian by batched linearisation, chunk-local (columns only where their dofs live)."""
        t0 = time.time()
        c0, d0, Om = self.unpack(x)
        n, Lf = self.x_len, self.x_len - 1
        J = np.zeros((n, n))
        sup = _dof_elems(self.b)
        npts = self.C.npts
        nel = len(self.b.elems)
        # column -> unit (c, d) and touched elements
        cols_c, cols_d, elems = [], [], []
        for i in range(Lf):
            e = np.zeros(n); e[i] = 1.0
            c, d, _ = self.unpack(e)
            js = set(np.flatnonzero(np.any(c != 0, axis=(0, 1))).tolist()) | \
                set(self.out_idx[np.flatnonzero(np.any(d != 0, axis=(0, 1)))].tolist())
            cols_c.append(c); cols_d.append(d)
            elems.append(sorted({el for j in js for el in sup[j]}))
        bcm_c, bcm_d = self._bc_rows_mask()
        r1 = np.flatnonzero(np.any(abs(np.stack([self.b.eval(np.array([1.0]), dd)[0] for dd in range(4)])) > 0, axis=0))
        tot = {}
        for s_, e_ in self.out_chunks:
            ch = self._chunk(s_, e_)
            tot[s_] = self.outer_fields(c0, d0, ch)
            B0 = self.base_grid(ch)
            for X in tot[s_]:
                tot[s_][X] = tot[s_][X].copy(); tot[s_][X][self.K] += B0[X]
        Rcol = {}
        for el in range(nel):
            s_, e_ = el * npts, (el + 1) * npts
            idx = [i for i in range(Lf) if el in elems[i]]
            for b0 in range(0, len(idx), B):
                ii = idx[b0:b0 + B]
                cb = np.stack([cols_c[i] for i in ii]); db = np.stack([cols_d[i] for i in ii])
                if s_ < len(self.in_chunks) * npts and (s_, e_) in self.in_chunks:
                    Rc, Rd = self._lin_inner((s_, e_), c0, Om, cb)
                else:
                    Rc, Rd = self._lin_outer(self._chunk(s_, e_), tot[s_], Om, cb, db)
                for t, i in enumerate(ii):
                    if i in Rcol:
                        Rcol[i][0] += Rc[t]; Rcol[i][1] += Rd[t]
                    else:
                        Rcol[i] = [Rc[t], Rd[t]]
        ref = gc.PHASE_REF.get(self.size)
        bcset = set(self.ti.tolist()) | set(r1.tolist())
        for i in range(Lf):
            Rc, Rd = Rcol.get(i, [np.zeros_like(cols_c[i]), np.zeros((2 * self.K + 1, self.na, self.no), complex)])
            Rc[bcm_c] = 0; Rd[bcm_d] = 0
            js = set(np.flatnonzero(np.any(cols_c[i] != 0, axis=(0, 1))).tolist()) | \
                set(self.out_idx[np.flatnonzero(np.any(cols_d[i] != 0, axis=(0, 1)))].tolist())
            if js & bcset:
                h = max(np.linalg.norm(x[:-1]), 1.0)
                bp = [np.zeros_like(Rc), np.zeros_like(Rd)]; bm = [np.zeros_like(Rc), np.zeros_like(Rd)]
                self.boundary(bp[0], bp[1], c0 + h * cols_c[i], d0 + h * cols_d[i], Om)
                self.boundary(bm[0], bm[1], c0 - h * cols_c[i], d0 - h * cols_d[i], Om)
                Rc = Rc + (bp[0] - bm[0]) / (2 * h); Rd = Rd + (bp[1] - bm[1]) / (2 * h)
            Rc[:, ~self.actc] = 0
            Rd = Rd * self.actd[:, :, None]
            ph = gc.phase_row(cols_c[i], ref, self.K) if ref is not None else 0.0
            J[:, i] = self.pack(Rc, Rd, ph)
        J[:, -1] = dFdOm if dFdOm is not None else self.make_jac()(x, np.eye(1, n, n - 1)[0])
        if log:
            log("[herm] dense J (batched linearisation) n=%d  %.1fs" % (n, time.time() - t0))
        return J

    # ---------------------------------------------------------------- seed: Fourier orbit -> Hermite space
    def from_fourier(self, cF, Om, Nfit=None):
        """Project a single-zone Fourier c (any band, same radial basis) into the space: inner dofs keep their
        Fourier coefficients (truncated to M_in); outer dofs (|m| <= m0 Fourier + Hermite) are a least-squares fit of
        the velocity (u_r, u_th) of the outer residue on the outer quadrature points (per k, parity class)."""
        K, Mi, no = self.K, self.Mi, self.no
        MF = (cF.shape[1] - 1) // 2
        c = gf.resize(cF, K, Mi)
        c[:, :, self.out_idx] *= (np.abs(gf.mvec(Mi)) <= self.m0)[None, :, None]
        d = np.zeros((2 * K + 1, self.na, no), complex)
        if not self.na:
            return self.symmetrize(c, d) + (Om,)
        CF = gc.Core(self.b, K, MF, nu=self.nu, use_bc_rows=False)
        nf = (2 * self.m0 + 1) * no
        for k in range(0, K + 1):
            ak = self.ak[k]
            ncol = nf + len(ak) * no
            ls = TSQR(ncol)
            for s_, e_ in self.out_chunks:
                ch = self._chunk(s_, e_)
                r = ch["r"]
                # target: Fourier orbit velocity minus inner-dof (incl. r_d node) contribution
                cin = np.zeros_like(cF); cin[:, :, ~self.outer] = cF[:, :, ~self.outer]
                tr = CF.fields(cF[K + k:K + k + 1] - cin[K + k:K + k + 1], r)        # k-slice
                th = ch["th"]
                mF = gf.mvec(MF)
                for q in range(len(r)):
                    Eq = np.exp(1j * np.outer(mF, th[q]))
                    ur_t = tr[0][0, :, q] @ Eq; ut_t = tr[1][0, :, q] @ Eq
                    # columns: Fourier |m|<=m0 on outer dofs; Hermite a in ak on outer dofs
                    m0v = np.arange(-self.m0, self.m0 + 1)
                    e0 = np.exp(1j * np.outer(th[q], m0v))                           # (Nt, 2m0+1)
                    ph = ch["phi"][:, q]                                              # (4, no)
                    Ar_ = (1j * m0v / r[q])[None, :, None] * e0[:, :, None] * ph[0][None, None, :]
                    At_ = -e0[:, :, None] * ph[1][None, None, :]
                    Ac = ch["coef"]
                    Hr = np.einsum("adt,dj->taj", Ac["ur"][ak][:, :, q], ph)
                    Ht = np.einsum("adt,dj->taj", Ac["ut"][ak][:, :, q], ph)
                    A = np.concatenate([np.concatenate([Ar_.reshape(len(th[q]), -1), Hr.reshape(len(th[q]), -1)], 1),
                                        np.concatenate([At_.reshape(len(th[q]), -1), Ht.reshape(len(th[q]), -1)], 1)], 0)
                    y = np.concatenate([ur_t, ut_t])
                    wv = np.concatenate([ch["wth"][q], ch["wth"][q]]) * ch["w"][q] * r[q]
                    ls.add(A, y, wv)
            sol = ls.solve()
            cf = sol[:nf].reshape(2 * self.m0 + 1, no)
            c[K + k][np.ix_(Mi + np.arange(-self.m0, self.m0 + 1), self.out_idx)] = cf
            d[K + k, ak] = sol[nf:].reshape(len(ak), no)
            if k:
                c[K - k] = 0.0
        # rebuild k<0 by reality, then symmetrize
        for k in range(1, K + 1):
            c[K - k] = np.conj(c[K + k][::-1])
        c[K] = 0.5 * (c[K] + np.conj(c[K][::-1]))
        c, d = self.symmetrize(c, d)
        return c, d, Om

    # ---------------------------------------------------------------- defect (common yardstick)
    def defect_rows(self, c, d, Om, Mbig=200, Nth=None):
        """Galerkin rows of the orbit against a RICH Fourier test space |m| <= Mbig on the strictly-outer, non-trace
        dofs (rows computed by th-quadrature at Nth points).  For a converged Fourier orbit the rows |m| <= M vanish
        and the rest is the band-edge defect (def350 'B_edge' analogue); for the Hermite orbit everything outside its
        own test space shows up.  Returns per outer element the norm and the global norm."""
        K = self.K
        Cb = gc.Core(self.b, K, Mbig, nu=self.nu, use_bc_rows=False)
        R = np.zeros((2 * K + 1, 2 * Mbig + 1, self.n_b), complex)
        Nth = Nth or self.Nth
        t, wt = th_grid(Nth, self.map_a)
        mb = gf.mvec(Mbig)
        for s_, e_ in self.out_chunks:
            ch = dict(self._chunk(s_, e_))
            Fd = self.outer_fields(c, d, ch)
            Fr, Ft = self.momentum_grid(Fd, ch, Om)
            Eb = np.exp(-1j * mb[None, :, None] * ch["th"][:, None, :]) / TWO_PI
            fh = lambda X: np.einsum("kqt,qmt->kmq", X * ch["wth"][None], Eb, optimize=True)
            Cb._accum(R, fh(Fr), fh(Ft), ch["r"], ch["w"])
        js = [j for j in self.out_idx if j not in set(self.ti.tolist())]
        own = np.argmax(abs(self.b.eval(0.5 * (np.asarray(self.b.nodes[:-1]) + np.asarray(self.b.nodes[1:])), 0)) > 0, axis=0)
        per = {}
        for e in range(self.i_d, len(self.b.elems)):
            je = [j for j in js if own[j] == e]
            if je:
                per[e] = float(np.linalg.norm(R[:, :, je]))
        return per, float(np.linalg.norm(R[:, :, js])), R


# ------------------------------------------------------------------------------------------------ problem / PC
class DensePC:
    """Dense LU of the full Jacobian (small sizes ONLY; production needs the structured per-k PC, HERM_RUNBOOK)."""
    name = "herm-denseLU"

    def __init__(self, H, jac, log=print):
        self.H, self.jac, self.log = H, jac, log
        self.lu = None

    def refresh(self, x):
        import scipy.linalg as sl
        t0 = time.time()
        J = self.H.dense_jac_fast(x, log=self.log)
        self.lu = sl.lu_factor(J)
        self.log("[herm] dense PC built: n=%d  %.1fs  cond~%.1e" % (J.shape[0], time.time() - t0,
                 np.linalg.cond(J) if J.shape[0] <= 4000 else float("nan")))

    def apply(self, v):
        import scipy.linalg as sl
        return sl.lu_solve(self.lu, v)


def make_problem(H, log=print):
    import gal_newton as gn
    jac = H.make_jac()
    def mk(x):
        P = DensePC(H, jac, log); P.refresh(x); return P
    def diag(r):
        return {"k=0": float(np.linalg.norm(r[:-1]))}
    return gn.Problem(H.residual, jac, mk, None, None)


# ------------------------------------------------------------------------------------------------ CLI
def _space_from_env(size, **kw):
    cfg = env_herm()
    if cfg is None:
        raise SystemExit("gal_herm: GAL_HERM is not set (opt-in; e.g. GAL_HERM='~31.7,20,0.8,8')")
    return HermSpace(size, cfg["r_d"], cfg["n"], cfg["s"], cfg["m0"], Nth=cfg["Nth"], Mb=cfg["Mb"], **kw)


def main(argv=None):
    import argparse, gal_newton as gn
    ap = argparse.ArgumentParser(description="Hermite outer zone (GAL_HERM) Newton")
    ap.add_argument("cmd", choices=["newton", "info", "jcheck", "defect"])
    ap.add_argument("--size", required=True)
    ap.add_argument("--seed", help="single-zone Fourier checkpoint (any M; radial layout of --size or prolongable)")
    ap.add_argument("--x", help="Hermite checkpoint (jcheck/defect)")
    ap.add_argument("--out")
    ap.add_argument("--tol", type=float, default=1e-10)
    ap.add_argument("--maxit", type=int, default=20)
    ap.add_argument("--mbig", type=int, default=200)
    a = ap.parse_args(argv)
    gn.set_re(float(os.environ.get("GAL_RE", "65")))
    H = _space_from_env(a.size)
    log = lambda s: print(s, flush=True)
    log("[herm] size %s r_d %.6g (node %d) n %d s %g m0 %d Nth %d Mb %d  x_len %d (Fourier %d, Hermite %d)  "
        "inner-pressure neglect %.1e" % (H.size, H.r_d, H.i_d, H.n, H.s, H.m0, H.Nth, H.Mb, H.x_len, H.Lc, H.Ld,
                                         H.inner_neglect()))
    if a.cmd == "info":
        return 0
    if a.cmd in ("jcheck", "defect"):
        x, meta, arr = gn.load_checkpoint(a.x, arrays=True)
        c, d, Om = H.unpack(x)
        gc.set_phase_ref(H.size, arr["cref"] if "cref" in arr else c)
        if a.cmd == "jcheck":
            return jcheck(H, x, log)
        per, tot, _ = H.defect_rows(c, d, Om, a.mbig)
        log("[herm] defect |m|<=%d outer rows: total %.3e  per element %s" % (a.mbig, tot, {e: "%.2e" % v for e, v in per.items()}))
        return 0
    # newton
    xs, meta = gn.load_checkpoint(a.seed)
    ss = gc.size_str(meta.get("size_spec") or meta["size"]["spec"])
    dst = ",".join(a.size.split(",")[:2] + ss.split(",")[2:])        # seed band, target radial layout
    if gc.size_str(dst) != ss:
        xs = gn.prolong_gal(xs, ss, dst)
        ss = gc.size_str(dst)
    cF, Om = gc.unpack_x(xs, ss)
    cF = gf.resize(cF, H.K, (cF.shape[1] - 1) // 2)
    t0 = time.time()
    c, d, Om = H.from_fourier(cF, Om)
    log("[herm] seed projected (%.1fs)" % (time.time() - t0))
    gc.set_phase_ref(H.size, c)
    x0 = H.pack(c, d, Om)
    prob = make_problem(H, log)
    x, info = gn.newton_krylov(prob, x0, tol=a.tol, maxit=a.maxit, gmres_restart=60, gmres_maxiter=600, defl_k=0,
                               log=log, tag="herm ")
    log("[herm] done converged=%s |R|=%.3e hist %s" % (info["converged"], info["res"], ["%.1e" % h for h in info["hist"]]))
    if a.out:
        ref = gc.PHASE_REF[H.size]
        gn.save_checkpoint(a.out, x, dict(herm=os.environ.get("GAL_HERM"), size_spec=H.size, res=info["res"],
                                          hist=info["hist"], x_len=H.x_len), cref=c)
    return 0 if info["converged"] else 3


def jcheck(H, x, log=print):
    """jcheck.py analogue: J v vs central FD of the residual (h = 1e-4, 1e-6 rel), directions: Omega, random, -R,
    and random restricted to the Hermite block of k = 0, 1, K."""
    jac = H.make_jac()
    F = H.residual
    R0 = F(x); nx = np.linalg.norm(x[:-1])
    rng = np.random.default_rng(0)
    worst = 0.0
    def test(name, v):
        nonlocal worst
        v = v / np.linalg.norm(v); Jv = jac(x, v); out = []
        for h in (1e-4, 1e-6):
            hh = h * max(nx, 1.0)
            fd = (F(x + hh * v) - F(x - hh * v)) / (2 * hh)
            out.append(np.linalg.norm(Jv - fd) / max(np.linalg.norm(fd), 1e-300))
        worst = max(worst, min(out))
        log(f"  {name:26s} rel err h=1e-4 {out[0]:.2e}  1e-6 {out[1]:.2e}  |Jv| {np.linalg.norm(Jv):.3e}")
    v = np.zeros_like(x); v[-1] = 1; test("Omega", v)
    for i in range(2):
        v = rng.standard_normal(x.size); v[-1] = 0; test(f"random {i}", v)
    test("residual dir", -np.concatenate([R0[:-1], [0.0]]))
    for k in sorted({0, 1, H.K}):
        c0 = np.zeros((2 * H.K + 1, 2 * H.Mi + 1, H.n_b), complex)
        dd = np.zeros((2 * H.K + 1, H.na, H.no), complex)
        dd[H.K + k] = rng.standard_normal(dd[H.K + k].shape) + 1j * rng.standard_normal(dd[H.K + k].shape)
        if k:
            dd[H.K - k] = np.conj(dd[H.K + k])
        c0, dd = H.symmetrize(c0, dd)
        v = H.pack(c0, dd, 0.0)
        if np.linalg.norm(v):
            test(f"Hermite block k={k}", v)
    log(f"[herm] jcheck worst (best h) {worst:.2e}")
    return 0 if worst <= 1e-8 else 4


if __name__ == "__main__":
    sys.exit(main())
