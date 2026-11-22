"""gal_core.py -- Galerkin residual of the time-periodic 2D NS problem past the unit
cylinder, in the Stokes pairing of 72_PAIRING.md.

Unknown  psi(tau,theta,r) = sum c[k,m,j] e^{ik tau} e^{im theta} phi_j(r),  tau = Omega t,
total stream function psi_tot = psi_base + psi (psi_base from gal_bc hook; stand-in:
potential flow U(r - 1/r) sin(theta)).  Velocity u = (psi_y, -psi_x):
    u_r = (1/r) psi_theta,  u_theta = -psi_r,  zeta = curl u = -Delta psi  (contract: omega = -Delta psi).

Residual rows (72 sec.1.1, b(x,y) = <Lx, A y>, A = -P Delta, Stokes operator):
    R[k,m,j] = < F(psi), A y_{k,m,j} >,   y_{k,m,j} = velocity of e^{ik tau}e^{im theta}phi_j(r)
    F = Omega d_tau u + zeta_tot z^ x u_tot + nu curl(zeta z^) - f            (velocity form)
          [(u.grad)u = grad|u|^2/2 + zeta z^ x u; -Delta u = curl(zeta z^) for div-free u;
           every gradient (pressure, |u|^2/2) is annihilated exactly because A y in H.]
    <F, G> = 2 pi * sum over (k,m) coefficient,  int_1^R (F_r conj G_r + F_th conj G_th) r dr
             (i.e. (1/2pi) int dtau int int ... r dr dtheta per Fourier coefficient).
    A y  = -Delta u_y + grad pi_y,  pi_y harmonic, pi_m = a (r/R)^|m| + b r^-|m| with
           d_r pi = (Delta u_y)_r = -(im/r) zeta_y at r = 1 and r = R  (72 P0), pi_0 = 0.
    Components per mode m:  (A y)_r = (im/r) zeta_j + pi',  (A y)_th = -zeta_j' + (im/r) pi.
No integration by parts is performed: all terms are volume integrals needing psi in
H^3 elementwise (C^2 basis, gal_basis) -- hence NO boundary terms at r=1 or r=R arise
from the pairing itself; the viscous term equals nu<Ax, Ay> exactly (<grad pi_x, Ay> = 0).
The r = R trace rows (dofs basis.trace_idx) are replaced by gal_bc.boundary_rows if
available (R-100: traces belong to the lift L); stand-in below.

Quadrature: Gauss-Legendre per element with npts (default 2p+6), exact for the
polynomial part (degree <= 4p); 1/r factors are over-integrated (spectral).
Products in (tau, theta): gal_fourier.product (exact, alias-free, truncated to K, M).
Radial points processed in chunks (memory ~ (2K+1)(2M+1)(chunk)(n) complex for tests).
"""
import numpy as np
import gal_fourier as gf
from gal_basis import RadialBasis, uniform_geometric

import os
from gal_zone import ZoneLayout                        # P1 (v93 integration: real layout, no stub)
RE = float(os.environ.get("GAL_RE", "65"))   # integration: Re selectable (GAL_RE env) for continuation
NU = 2.0 / RE
TWO_PI = 2 * np.pi
LIFT_DELTA = 1.0 / 128.0                      # BASIS_SPEC sec.1: thin lift element [100 - 1/128, 100], p = 5
LIFT = os.environ.get("GAL_LIFT", "0") != "0"   # OFF by default: with delta = 1/128 the Jacobian has cond ~1e20 (77 sec.2.6)

try:  # boundary / base-flow hooks (other agent)
    import gal_bc as _bc
except Exception:  # pragma: no cover
    _bc = None


# ---------------------------------------------------------------- STAND-INS (gal_bc)
def _standin_base_modes(r, U=1.0):
    """STAND-IN for gal_bc: psi_base = U (r - 1/r) sin(theta), k = 0.
    Returns {m: array (4, nr) of d^0..3/dr^0..3 of the complex coefficient of e^{im theta}}."""
    g = np.array([r - 1 / r, 1 + r ** -2, -2 * r ** -3, 6 * r ** -4]) * U
    return {1: g / 2j, -1: -g / 2j}


def base_modes(r):
    if _bc is not None and hasattr(_bc, "base_modes"):
        return _bc.base_modes(r)
    return _standin_base_modes(r)


def _standin_boundary_rows(core, c, R):
    """STAND-IN (clearly not physics): trace rows := trace dof values (psi, psi', psi''
    at R pinned to 0), except m = 0 psi(R) (flux dof, 72 P3) keeps its Galerkin row."""
    K, M = core.K, core.M
    ti = core.basis.trace_idx
    for q, j in enumerate(ti):
        if q == 0:
            keep = R[:, M, j].copy()
            R[:, :, j] = c[:, :, j]
            R[:, M, j] = keep
        else:
            R[:, :, j] = c[:, :, j]
    return R


# ---------------------------------------------------------------- core
LIVE = os.environ.get('GAL_LIVE', '1') == '1'          # v115: local-support fast path for fields/_accum

# ---- 442 wake lift (env GAL_WAKELIFT = npz from a412/liftbuild.py); None => pre-442 path, bit-identical ----
_LIFT = None
def _lift():
    global _LIFT
    if _LIFT is None and os.environ.get("GAL_WAKELIFT"):
        z = np.load(os.environ["GAL_WAKELIFT"])
        _LIFT = dict(P=z["P"], PT=z["PT"], rq=np.asarray(z["rq"], float), ML=int(z["ML"]), K=int(z["K"]))
    return _LIFT


class Core:
    """Galerkin core.  v90 enrichment (ENRICH_SPEC sec.2/3, P4): when basis.n_enr > 0 the radial functions are
    k-dependent (slot j >= n_poly is W_{k,e,n}); every radial evaluation goes through basis.eval_all(r, d)
    (k = 0..K, k = 0 enr cols zero) with harmonic -k = conj(harmonic k).  Rows (k,m,i) are tested with
    conj(A y_{k,m,i}).  k = 0 enrichment slots are inactive: R[K,:,enr] := c[K,:,enr].  With n_enr == 0 the
    code path (and every floating-point operation) is the pre-v90 one."""

    def __init__(self, basis, K, M, nu=NU, npts=None, chunk=None, base=True, use_bc_rows=True, zone=None):
        self.basis, self.K, self.M, self.nu = basis, K, M, nu
        self.zone = zone                    # ZONE_SPEC (P3): ZoneLayout or None (None => pre-v93 path, bit-identical)
        self.n = basis.n
        self.R = basis.nodes[-1]
        self.npts = npts or (2 * basis.deg + 6)
        self.rq, self.wq = basis.quad(self.npts)
        self.chunk = chunk or max(8, self.npts)
        self.base = base
        self.use_bc_rows = use_bc_rows
        self.mv = gf.mvec(M).astype(float)
        self.n_enr = int(getattr(basis, "n_enr", 0) or 0)
        self.enriched = self.n_enr > 0
        if self.enriched:
            sl = basis.enr_slice
            self.enr_slice = sl if isinstance(sl, slice) else slice(int(sl[0]), int(sl[-1]) + 1)
            self.n_poly = int(basis.n_poly)
            assert self.enr_slice == slice(self.n_poly, self.n_poly + self.n_enr) and self.n == self.n_poly + self.n_enr
        else:
            self.enr_slice, self.n_poly = slice(self.n, self.n), self.n
        self._pi_coef()
        if zone is not None:
            # v97: zone + X enrichment allowed; enrichment slots of element e inherit e's band (ZoneLayout via enr_local)
            assert zone.M_out == M and zone.K == K and zone.n == self.n, "zone layout does not match Core"
            # inner-zone sub-core: band M_in (pressure harmonics pa/pb of |m| <= M_in are the same rows)
            self._zsub = Core(basis, K, zone.M_in, nu=nu, npts=self.npts, chunk=self.chunk, base=base,
                              use_bc_rows=False)
            assert np.array_equal(self._zsub.pa, self.pa[M - zone.M_in:M + zone.M_in + 1])
            self._zsl = slice(M - zone.M_in, M + zone.M_in + 1)
            # pressure harmonics make A y GLOBAL for columns with pa/pb != 0 (trace dofs): those rows with
            # M_in < |m| <= M_x = min(2 M_in, M) also collect inner-point products (fields <= M_in -> product <= 2M_in)
            self._zMx = min(2 * zone.M_in, M)
            mo = np.abs(self.mv) > zone.M_in
            pcol = np.flatnonzero(np.any((self.pa[mo] != 0) | (self.pb[mo] != 0), axis=0))
            pcol = pcol[np.all(zone.act[np.ix_(mo, pcol)], axis=0)]   # inactive ones (r=1 dofs) are zeroed rows
            self._zpcol = pcol
            # quadrature chunks never straddle r_d (sec.3): inner = rq < r_d (Gauss points are element-interior)
            nin = int(np.sum(self.rq < zone.r_d))
            assert np.all(self.rq[:nin] < zone.r_d) and np.all(self.rq[nin:] > zone.r_d)
            self._zchunks = [(s, min(nin, s + self.chunk), 0) for s in range(0, nin, self.chunk)] + \
                            [(s, min(len(self.rq), s + self.chunk), 1) for s in range(nin, len(self.rq), self.chunk)]

    def zone_grid(self, z):
        """theta/tau product grid of zone z (0 inner, 1 outer): gf.dealias_sizes at band M_z (3/2 rule)."""
        Mz = self.M if (self.zone is None or z == 1) else self.zone.M_in
        return gf.dealias_sizes(self.K, Mz, self.K, Mz, self.K, Mz)

    def inact_slots(self, k):
        """v97: enrichment slot indices whose rows at harmonic k are the identity (k = 0: all; else basis.kinact)."""
        if not self.enriched:
            return np.zeros(0, int)
        if int(k) == 0:
            return np.arange(self.n)[self.enr_slice]
        f = getattr(self.basis, 'kinact', None)
        return np.array(sorted(f(abs(int(k)))), int) if f is not None else np.zeros(0, int)

    def _identity_rows(self, R, c, act=None):
        for k in range(-self.K, self.K + 1):
            j = self.inact_slots(k)
            if len(j):
                R[self.K + k][:, j] = c[self.K + k][:, j] * (1 if act is None else act[:, j])
        return R

    @property
    def enr_mask(self):
        """(K+1, n) bool: True on the enrichment slots j in enr_slice, row k = harmonic |k| (all rows equal; the
        k = 0 row marks the INACTIVE slots, whose residual rows are the identity c[K, :, enr])."""
        mk = np.zeros((self.K + 1, self.n), bool)
        mk[:, self.enr_slice] = True
        return mk

    def eval_all(self, r, d):
        """(2K+1, nr, n) complex: radial functions of harmonic k = -K..K (index K+k), d-th derivative."""
        E = np.asarray(self.basis.eval_all(r, d))          # (K+1, nr, n), k = 0..K
        assert E.shape == (self.K + 1, len(r), self.n), E.shape
        return np.concatenate([E[:0:-1].conj(), E], axis=0)

    # pressure harmonic of each test function (72 P0), per (m, j)
    def _pi_coef(self):
        b, R, m = self.basis, self.R, self.mv
        if self.enriched:   # enrichment slots: phi, phi', phi'' = 0 at r = 1, R (all k) -> pa = pb = 0 (assert only)
            rb = np.array([1.0, R])
            for kk in range(1, self.K + 1):
                for d in range(3):
                    v = b.eval(rb, d, kk)[:, self.enr_slice]
                    assert np.all(np.abs(v) <= 1e-12), "enrichment slot nonzero at r=1/R"
            E = tuple(np.asarray(b.eval(rb, d, 0)) for d in range(3))   # k=0: enr cols are 0 -> pa = pb = 0 there
        else:
            E = b.eval(np.array([1.0, R]), 0), b.eval(np.array([1.0, R]), 1), b.eval(np.array([1.0, R]), 2)
        rr = np.array([1.0, R])[:, None]
        # zeta_j at r=1,R for each m: -(phi'' + phi'/r - m^2 phi/r^2)
        z = -(E[2][None] + E[1][None] / rr[None] - (m ** 2)[:, None, None] * E[0][None] / rr[None] ** 2)
        g1 = -1j * m[:, None] * z[:, 0, :]                  # d_r pi at r=1
        gR = -1j * m[:, None] * z[:, 1, :] / R              # d_r pi at r=R
        mu = np.abs(m)[:, None]
        with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
            eps = R ** (-mu)                                # R^-|m|
            det = mu ** 2 / R * (1 - eps ** 2)
            # [[mu eps, -mu],[mu/R, -mu eps/R]] (a,b) = (g1, gR)
            a = (g1 * (-mu * eps / R) + mu * gR) / det
            bb = (mu * eps * gR - mu / R * g1) / det
        a[mu[:, 0] == 0] = 0
        bb[mu[:, 0] == 0] = 0
        if self.enriched:
            a[:, self.enr_slice] = 0
            bb[:, self.enr_slice] = 0
        self.pa, self.pb = a, bb                            # (2M+1, n)

    def _live(self, r):                                  # v115: radial basis is local -> only columns alive on this chunk
        key = (float(r[0]), float(r[-1]), len(r))
        L = self.__dict__.setdefault('_live_cache', {})
        if key not in L:
            E = [np.asarray(self.basis.eval(r, d)) for d in range(4)]
            alive = np.zeros(E[0].shape[1], bool)
            for e in E: alive |= np.any(e != 0, axis=0)
            alive |= np.any(self.pa != 0, axis=0) | np.any(self.pb != 0, axis=0)
            J = np.nonzero(alive)[0]
            L[key] = (J, [e[:, J] for e in E])
        return L[key]

    def _tests_live_enr(self, r, cache=True):                         # v97: enriched analogue: live columns x all harmonics, cached
        """(J, Arc, Atc): conj test fields (2K+1, 2M+1, nr, |J|) on the columns alive on this chunk; harmonic -k from
        +k by Ar(-k)[m] = conj(Ar(k)[-m]).  Cached per chunk (GAL_TEST_C64=1 stores complex64)."""
        key = (float(r[0]), float(r[-1]), len(r))
        T = self.__dict__.setdefault('_tle_cache', {})
        if cache and key in T:
            return T[key]
        K = self.K
        E = [np.asarray(self.basis.eval_all(r, d, K)) for d in range(4)]          # (K+1, nr, n)
        alive = np.zeros(self.n, bool)
        for e in E: alive |= np.any(e != 0, axis=(0, 1))
        alive |= np.any(self.pa != 0, axis=0) | np.any(self.pb != 0, axis=0)
        J = np.nonzero(alive)[0]
        dt = np.complex64 if (cache and os.environ.get('GAL_TEST_C64', '1') == '1') else complex   # cached = Jacobian only
        nm = 2 * self.M + 1
        Arc = np.empty((2 * K + 1, nm, len(r), len(J)), dt); Atc = np.empty_like(Arc)
        for k in range(K + 1):
            Ar, At = self._test_from([E[d][k][:, J] for d in range(4)], r, cols=J)
            Arc[K + k] = Ar.conj(); Atc[K + k] = At.conj()
            if k:
                Arc[K - k] = Ar[::-1]; Atc[K - k] = At[::-1]          # conj(conj(Ar(k)[-m])) = Ar(k)[-m]
        v = (J, Arc, Atc)
        if cache and os.environ.get('TEST_CACHE', '1') == '1':
            T[key] = v
        return v

    def _tests_live(self, r):                             # v118: conj test fields on live columns, cached per chunk (~2 GB total)
        key = (float(r[0]), float(r[-1]), len(r))
        T = self.__dict__.setdefault('_tl_cache', {})
        if key not in T:
            J, Es = self._live(r); Ar, At = self._test_from(Es, r, cols=J)
            v = (J, np.ascontiguousarray(Ar.conj()), np.ascontiguousarray(At.conj()))
            if os.environ.get('TEST_CACHE', '1') != '1': return v
            T[key] = v
        return T[key]

    def _test_from(self, P, r, cols=None):
        """(A y)_r, (A y)_th from radial derivative arrays P = (P0..P3), each (nr, n)."""
        m = self.mv[:, None, None]
        P0, P1, P2, P3 = (p[None] for p in P)
        ri = (1 / r)[None, :, None]
        z = -(P2 + P1 * ri - m ** 2 * P0 * ri ** 2)
        z1 = -(P3 + P2 * ri - P1 * ri ** 2 - m ** 2 * P1 * ri ** 2 + 2 * m ** 2 * P0 * ri ** 3)
        mu = np.abs(m)
        with np.errstate(under="ignore"):
            q1 = (r[None, :, None] / self.R) ** mu
            q2 = r[None, :, None] ** (-mu)
        pa, pb = (self.pa, self.pb) if cols is None else (self.pa[:, cols], self.pb[:, cols])
        pa, pb = pa[:, None, :], pb[:, None, :]
        pi = pa * q1 + pb * q2
        dpi = mu * (pa * q1 - pb * q2) * ri
        Ar = 1j * m * z * ri + dpi
        At = -z1 + 1j * m * ri * pi
        return Ar, At

    def test_fields(self, r, k=None):
        """(A y)_r, (A y)_th for all (m, j) of harmonic k at radii r: arrays (2M+1, nr, n).
        k is ignored without enrichment; with enrichment k=None means k=0 (enr cols zero)."""
        b = self.basis
        if not self.enriched:
            return self._test_from([b.eval(r, d) for d in range(4)], r)
        kk = 0 if k is None else int(k)
        return self._test_from([np.asarray(b.eval(r, d, kk)) for d in range(4)], r)

    def fields(self, c, r, E=None):
        """Spectral coefficient fields at radii r: u_r, u_th, zeta, zeta' (perturbation only).
        Enriched: psi_d[k,m,q] = sum_j c[k,m,j] phi^{(d)}_{k,j}(r_q) (per-k evaluation; E = [eval_all...] reusable)."""
        b = self.basis
        if not self.enriched and LIVE:
            J, Es = self._live(r)
            cJ = c[:, :, J]
            ps = [np.tensordot(cJ, Es[d], axes=([2], [1])) for d in range(4)]
        elif not self.enriched:
            ps = [np.tensordot(c, b.eval(r, d), axes=([2], [1])) for d in range(4)]
        else:
            E = E if E is not None else [self.eval_all(r, d) for d in range(4)]
            ps = [np.einsum("kmj,kqj->kmq", c, E[d], optimize=True) for d in range(4)]
        return self._derive(ps, r)

    def _derive(self, ps, r):
        p0, p1, p2, p3 = ps
        m = self.mv[None, :, None]
        ri = (1 / r)[None, None, :]
        ur = 1j * m * p0 * ri
        ut = -p1
        z = -(p2 + p1 * ri - m ** 2 * p0 * ri ** 2)
        z1 = -(p3 + p2 * ri - p1 * ri ** 2 - m ** 2 * p1 * ri ** 2 + 2 * m ** 2 * p0 * ri ** 3)
        return ur, ut, z, z1

    def lift_fields(self, r):
        """442: (ur, ut, z, z1) of the wake lift at quadrature radii r, band (K, ML); None if no lift."""
        L = _lift()
        if L is None:
            return None
        i = np.searchsorted(L["rq"], r)
        i = np.clip(i, 0, len(L["rq"]) - 1)
        assert np.allclose(L["rq"][i], r, rtol=0, atol=1e-12), "lift radii must be gal quadrature radii"
        K, KL, ML = self.K, L["K"], L["ML"]
        ps = []
        for d in range(4):
            a = L["P"][d][:, :, i]
            ps.append(gf.resize(a, K, ML) if KL != K else a)
        m = gf.mvec(ML)[None, :, None].astype(float)
        ri = (1 / r)[None, None, :]
        p0, p1, p2, p3 = ps
        ur = 1j * m * p0 * ri
        ut = -p1
        z = -(p2 + p1 * ri - m ** 2 * p0 * ri ** 2)
        z1 = -(p3 + p2 * ri - p1 * ri ** 2 - m ** 2 * p1 * ri ** 2 + 2 * m ** 2 * p0 * ri ** 3)
        return ur, ut, z, z1, ML

    def bg_fields(self, r):
        """base + lift truncated to this core's band (Jacobian background; 442)."""
        br, bt, bz, bz1 = self.base_fields(r)
        Lf = self.lift_fields(r)
        if Lf is None:
            return br, bt, bz, bz1
        lr, lt, lz, lz1, ML = Lf
        tr = lambda a: gf.resize(a, self.K, self.M)
        return br + tr(lr), bt + tr(lt), bz + tr(lz), bz1 + tr(lz1)

    def base_fields(self, r):
        K, M = self.K, self.M
        ps = [np.zeros((2 * K + 1, 2 * M + 1, len(r)), complex) for _ in range(4)]
        if self.base:
            for mm, g in base_modes(r).items():
                if abs(mm) <= M:
                    for d in range(4):
                        ps[d][K, M + mm] += g[d]
        return self._derive(ps, r)

    def forcing_coeffs(self, f, r, grid=None):
        """f(tau, theta, r) -> (f_r, f_th) physical (broadcast arrays); returns coeffs (2K+1,2M+1,nr)."""
        Nt, Nth = grid or (4 * self.K + 4, 4 * self.M + 4)
        tau = TWO_PI * np.arange(Nt) / Nt
        th = TWO_PI * np.arange(Nth) / Nth
        T, TH, RR = np.meshgrid(tau, th, r, indexing="ij")
        fr, ft = f(T, TH, RR)
        return gf.from_grid(np.asarray(fr, float), self.K, self.M), gf.from_grid(np.asarray(ft, float), self.K, self.M)

    def momentum(self, c, Omega, r, f=None, fgrid=None, parts=False, E=None, zone=None):
        """Velocity-form coefficients F_r, F_th at radii r (gradients dropped).  Enriched: per-k fields (E optional
        precomputed [eval_all(r, d) for d < 4]).
        ZONE (P3): zone=0 (all r < r_d) -> band M_in: c truncated to |m| <= M_in, products on the M_in grid, output
        (2K+1, 2M_in+1, nr); zone=1 or None -> band M (= M_out).  fgrid may be a dict {0: grid, 1: grid}."""
        if zone is not None and isinstance(fgrid, dict):
            fgrid = fgrid.get(zone)
        if zone == 0 and self.zone is not None:
            assert np.all(np.asarray(r) < self.zone.r_d)
            return self._zsub.momentum(c[:, self._zsl], Omega, r, f, fgrid, parts=parts)
        if zone == 2 and self.zone is not None:     # inner points, modes M_in < |m| <= M_x (products only, no forcing)
            S = self._zsub
            ur, ut, z, z1 = S.fields(c[:, self._zsl], r)
            br, bt, bz, bz1 = S.base_fields(r)
            Z, Ur, Ut = z + bz, ur + br, ut + bt
            Mx = self._zMx
            Lf = self.lift_fields(r)
            if Lf is None:
                return -gf.product(Z, Ut, self.K, Mx), gf.product(Z, Ur, self.K, Mx)
            lr, lt, lz, lz1, ML = Lf; K = self.K
            up = lambda a: gf.resize(a, K, ML); tr = lambda a: gf.resize(a, K, Mx)
            ZL, UrL, UtL = up(Z) + lz, up(Ur) + lr, up(Ut) + lt
            kk = 1j * Omega * gf.kvec(K)[:, None, None]; mL = gf.mvec(ML)[None, :, None].astype(float); ri = (1 / r)[None, None, :]
            return (-gf.product(ZL, UtL, K, Mx) + tr(kk * lr + self.nu * 1j * mL * lz * ri),
                    gf.product(ZL, UrL, K, Mx) + tr(kk * lt - self.nu * lz1))
        K = self.K
        ur, ut, z, z1 = self.fields(c, r, E) if self.enriched else self.fields(c, r)
        kk = 1j * Omega * gf.kvec(K)[:, None, None]
        m = self.mv[None, :, None]
        ri = (1 / r)[None, None, :]
        br, bt, bz, bz1 = self.base_fields(r)
        Ur, Ut = ur + br, ut + bt
        Z, Z1 = z + bz, z1 + bz1            # INTEGRATION FIX: TOTAL vorticity (psi_base = (r-2+1/r) sin th
        Lf = self.lift_fields(r)            # 442 wake lift: products on the lift band, rows truncated to M
        if Lf is None:
            Nr = -gf.product(Z, Ut, K, self.M)  # has zeta_base = -2 sin th / r^2 != 0, and it is not viscous-
            Nt = gf.product(Z, Ur, K, self.M)   # stationary: nu curl(zeta_base z^) != 0 -> both terms kept)
        else:
            lr, lt, lz, lz1, ML = Lf
            up = lambda a: gf.resize(a, K, ML)
            ZL, UrL, UtL = up(Z) + lz, up(Ur) + lr, up(Ut) + lt
            Nr = -gf.product(ZL, UtL, K, self.M)
            Nt = gf.product(ZL, UrL, K, self.M)
            mL = gf.mvec(ML)[None, :, None].astype(float)
            tr = lambda a: gf.resize(a, K, self.M)
            Nr = Nr + tr(kk * lr + self.nu * 1j * mL * lz * ri)
            Nt = Nt + tr(kk * lt - self.nu * lz1)
        Fr = kk * ur + self.nu * 1j * m * Z * ri + Nr
        Ft = kk * ut - self.nu * Z1 + Nt
        if f is not None:
            fr, ft = self.forcing_coeffs(f, r, fgrid)
            Fr = Fr - fr
            Ft = Ft - ft
        return Fr, Ft

    def _accum(self, R, Fr, Ft, r, w, E=None):
        """R += <F, A y> on one quadrature chunk (per-k test functions when enriched)."""
        W = (TWO_PI * w * r)[None, None, :]
        if not self.enriched and LIVE:
            J, Arc, Atc = self._tests_live(r)
            R[:, :, J] += (np.einsum("kmq,mqj->kmj", Fr * W, Arc, optimize=True)
                           + np.einsum("kmq,mqj->kmj", Ft * W, Atc, optimize=True))
            return R
        if not self.enriched:
            Ar, At = self.test_fields(r)
            R += np.einsum("kmq,mqj->kmj", Fr * W, Ar.conj(), optimize=True)
            R += np.einsum("kmq,mqj->kmj", Ft * W, At.conj(), optimize=True)
            return R
        if os.environ.get('GAL_ENR_LIVE', '1') == '1':          # v97: live columns + cached per-k tests
            J, Arc, Atc = self._tests_live_enr(r, cache=False)    # residual: exact complex128, not cached
            R[:, :, J] += (np.einsum("kmq,kmqj->kmj", Fr * W, Arc, optimize=True)
                           + np.einsum("kmq,kmqj->kmj", Ft * W, Atc, optimize=True))
            return R
        E = E if E is not None else [self.eval_all(r, d) for d in range(4)]
        for i in range(2 * self.K + 1):
            Ar, At = self._test_from([E[d][i] for d in range(4)], r)
            R[i] += np.einsum("mq,mqj->mj", Fr[i] * W[0], Ar.conj(), optimize=True)
            R[i] += np.einsum("mq,mqj->mj", Ft[i] * W[0], At.conj(), optimize=True)
        return R

    def residual(self, c, Omega, f=None, fgrid=None, bc_rows=None):
        """Galerkin residual array (2K+1, 2M+1, n).  Enriched: k = 0 enrichment rows := c[K, :, enr] (identity)."""
        K, M, n = self.K, self.M, self.n
        R = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
        rq, wq = self.rq, self.wq
        if self.zone is not None:
            return self._residual_zone(c, Omega, f, fgrid, bc_rows)
        for s in range(0, len(rq), self.chunk):
            r, w = rq[s:s + self.chunk], wq[s:s + self.chunk]
            E = [self.eval_all(r, d) for d in range(4)] if self.enriched else None
            Fr, Ft = self.momentum(c, Omega, r, f, fgrid, E=E)
            R = self._accum(R, Fr, Ft, r, w, E)
        use = self.use_bc_rows if bc_rows is None else bc_rows
        if use:
            hook = getattr(_bc, "boundary_rows", None) if _bc is not None else None
            self.Omega_current = Omega      # INTEGRATION FIX: far-field rows use the unknown Omega
            if hook is not None:
                R = hook(self, c, R, Omega=Omega)
            else:
                R = _standin_boundary_rows(self, c, R)
        if self.enriched:
            R = self._identity_rows(R, c)
        return R

    def _residual_zone(self, c, Omega, f=None, fgrid=None, bc_rows=None):
        """ZONE_SPEC sec.3: inner chunks at band M_in (rows |m| <= M_in only -- outer-only test functions vanish
        there), outer chunks at M_out; boundary rows as single-zone; inactive rows := 0."""
        K, M, n = self.K, self.M, self.n
        R = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
        for s, e, z in self._zchunks:
            r, w = self.rq[s:e], self.wq[s:e]
            Fr, Ft = self.momentum(c, Omega, r, f, fgrid, zone=z)
            if z == 0:
                Rs = R[:, self._zsl]
                self._zsub._accum(Rs, Fr, Ft, r, w)
                if len(self._zpcol) and self._zMx > self.zone.M_in:
                    self._accum_pressure_tail(R, c, Omega, r, w, f, fgrid)
            else:
                R = self._accum(R, Fr, Ft, r, w)
        use = self.use_bc_rows if bc_rows is None else bc_rows
        if use:
            hook = getattr(_bc, "boundary_rows", None) if _bc is not None else None
            self.Omega_current = Omega
            R = hook(self, c, R, Omega=Omega) if hook is not None else _standin_boundary_rows(self, c, R)
        R[:, ~self.zone.act] = 0
        if self.enriched:                           # v97: k = 0 enrichment slots stay the identity rows (ENRICH_SPEC sec.2)
            R = self._identity_rows(R, c, self.zone.act)
        return R

    def _accum_pressure_tail(self, R, c, Omega, r, w, f=None, fgrid=None):
        """Inner points: rows (k, M_in<|m|<=M_x, j in pressure columns).  phi_j = 0 there, so A y = grad pi_j only."""
        M, Mi, Mx = self.M, self.zone.M_in, self._zMx
        Nr, Nt = self.momentum(c, Omega, r, zone=2)          # (2K+1, 2Mx+1, nr)
        if f is not None:                                     # forcing: all of M_in < |m| <= M on the outer grid
            g = fgrid.get(1) if isinstance(fgrid, dict) else fgrid
            fr, ft = self.forcing_coeffs(f, r, g)
            pad = [(0, 0), (M - Mx, M - Mx), (0, 0)]
            Nr, Nt, Mx = np.pad(Nr, pad) - fr, np.pad(Nt, pad) - ft, M
        W = (TWO_PI * w * r)[None, None, :]
        ms = np.concatenate([np.arange(-Mx, -Mi), np.arange(Mi + 1, Mx + 1)])
        m = ms.astype(float)[:, None, None]
        mu = np.abs(m)
        ri = (1 / r)[None, :, None]
        pc = self._zpcol
        pa, pb = self.pa[M + ms][:, None, pc], self.pb[M + ms][:, None, pc]
        with np.errstate(under="ignore"):
            q1 = (r[None, :, None] / self.R) ** mu
            q2 = r[None, :, None] ** (-mu)
        pi = pa * q1 + pb * q2
        Ar = mu * (pa * q1 - pb * q2) * ri
        At = 1j * m * ri * pi
        Fr, Ft = Nr[:, Mx + ms] * W, Nt[:, Mx + ms] * W
        R[:, (M + ms)[:, None], pc[None, :]] += (np.einsum("kmq,mqj->kmj", Fr, Ar.conj(), optimize=True)
                                                  + np.einsum("kmq,mqj->kmj", Ft, At.conj(), optimize=True))
        return R

    def pairing(self, Fr_fun, Ft_fun):
        """<G, A y> for a given velocity field in coefficient form: Fr_fun(r), Ft_fun(r) -> (2K+1,2M+1,nr).
        (Enriched: k = 0 enrichment rows are 0 -- inactive test functions.)"""
        K, M, n = self.K, self.M, self.n
        R = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
        for s in range(0, len(self.rq), self.chunk):
            r, w = self.rq[s:s + self.chunk], self.wq[s:s + self.chunk]
            R = self._accum(R, Fr_fun(r), Ft_fun(r), r, w)
        return R


# ---------------------------------------------------------------- border rows
def phase_row(c, ref, K):
    """Im <ref, c> on the k = 1 harmonic (70 sec.1).  Recommended ref: Riesz dual of
    t = d_tau c_ref, i.e. phase_ref(c_ref) (l2 stand-in for the X-norm dual)."""
    return float(np.imag(np.vdot(ref[K + 1], c[K + 1])))


def phase_ref(c_ref, K):
    t = gf.d_tau(c_ref)
    return t / max(np.vdot(t, t).real, 1e-300)


def drag(x, size):  # hook for gal_newton; drag needs the pressure -> gal_bc
    if _bc is not None and hasattr(_bc, "drag"):
        return _bc.drag(x, size)
    return float("nan")


# ---------------------------------------------------------------- gal_newton wrapper
_CACHE = {}
PHASE_REF = {}   # size string -> ref array; set via set_phase_ref


# ---------------------------------------------------------------- SIZE SPEC (canonical, shared by all modules)
LAYOUTS = ("doc80", "doc80_small")


def _env_lift():
    return os.environ.get("GAL_LIFT", "0") != "0"


def _env_grade():
    """GAL_GRADE='r_switch,h' (v86) or multi-stage 'r1,h1,r2,h2[,...]' (v92: width<=h_i on [r_i,r_{i+1}], last to Rend): graded layout = E geometric elements on [1, r_switch], then
    ceil((Rend - r_switch)/h) equal elements (width <= h) out to Rend = RDOM [- delta, then the lift element]."""
    g = os.environ.get("GAL_GRADE", "").strip()
    if not g:
        return None
    v = tuple(float(t) for t in g.replace(":", ",").split(",") if t)
    if len(v) < 2 or len(v) % 2:          # v92: multi-stage 'r1,h1,r2,h2[,...]'
        raise ValueError("GAL_GRADE %r: want 'r1,h1[,r2,h2,...]'" % g)
    return v


def _grade_tok(g):
    return "G" + ":".join("%g" % float(x) for x in g)   # 2-field form unchanged: 'G40:11' 


def _fk(k):
    """canonical repr of a (complex) kappa: real -> repr(float); complex -> 're+imj' with repr floats."""
    k = complex(k)
    if k.imag == 0:
        return "%r" % k.real
    return "%r%s%rj" % (k.real, "+" if k.imag >= 0 else "-", abs(k.imag))


def _env_enrich():
    """GAL_ENRICH='r_e,kappa1[,k:kappa_k ...][,w=minw]' (v90, ENRICH_SPEC.md); unset/'0' = off.  Returns the canonical
    size token 'Xr_e:k1[:k@kappa...][:wminw]' or None."""
    g = os.environ.get("GAL_ENRICH", "").strip()
    if not g or g == "0":
        return None
    return _enrich_tok(g.split(","))


def _enrich_tok(parts):
    """Canonical 'X' token from parts [r_e, kappa1, 'k:kappa_k' | 'k@kappa_k' ..., 'w=minw' | 'wminw'].
    Entries k:kappa equal to the default k*kappa1 are dropped (one token per enrichment); k sorted ascending."""
    parts = [t.strip().replace(" ", "") for t in parts if t.strip()]
    isw = lambda t: t[:1] in "wW"                                          # noqa: E731
    isb = lambda t: t[:1] in "bB"                                          # noqa: E731  v91 bubble cap b=N|all
    w = [t for t in parts if isw(t)]
    bb = [t for t in parts if isb(t)]
    rest = [t for t in parts[1:] if not isw(t) and not isb(t)]
    if len(parts) < 2 or not rest or ":" in rest[0] or "@" in rest[0]:
        raise ValueError("GAL_ENRICH needs r_e,kappa1[,k:kappa_k][,w=minw]: %r" % (parts,))
    r_e = float(parts[0]); k1 = complex(rest[0])
    minw = float(w[-1][1:].lstrip("=")) if w else 1.0
    if not (r_e > 0 and k1.real != 0 and minw > 0):   # v91 (c): Re kappa < 0 is the street sign (e^{ik tau})
        raise ValueError("GAL_ENRICH: need r_e > 0, Re kappa1 != 0, minw > 0: %r" % (parts,))
    kk = {}
    for t in rest[1:]:
        k, _, v = t.replace("@", ":").partition(":")
        if not v or int(k) < 2:
            raise ValueError("GAL_ENRICH entry %r: want k:kappa_k with k >= 2" % t)
        kk[int(k)] = complex(v)
    s = "X%r:%s" % (r_e, _fk(k1))
    for k in sorted(kk):
        if kk[k] != k * k1:
            s += ":%d@%s" % (k, _fk(kk[k]))
    s += "" if minw == 1.0 else ":w%r" % minw
    if bb:
        v = bb[-1][1:].lstrip("=").lower()
        nb = None if v == "all" else int(v)
        if nb is not None and nb < 0:
            raise ValueError("GAL_ENRICH b=%r: need N >= 0 or all" % v)
        from gal_basis import ENRICH_NB_DEFAULT
        if nb != ENRICH_NB_DEFAULT:
            s += ":ball" if nb is None else ":b%d" % nb
    return s


def enrich_nb(tok):
    """v91: bubble cap of an 'X' token (':bN' / ':ball'; omitted = gal_basis.ENRICH_NB_DEFAULT)."""
    from gal_basis import ENRICH_NB_DEFAULT
    for x in tok[1:].split(":")[2:]:
        if x[:1] == "b":
            return None if x[1:] == "all" else int(x[1:])
    return ENRICH_NB_DEFAULT


def enrich_env(tok):
    """v91: GAL_ENRICH string that reproduces the canonical 'X' token tok (def350 adopts checkpoint meta with it)."""
    r_e, kd, minw = enrich_args(tok)
    out = [repr(r_e), _fk(kd[1])] + ["%d:%s" % (k, _fk(v)) for k, v in sorted(kd.items()) if k >= 2] + ["w=%r" % minw]
    nb = enrich_nb(tok)
    out.append("b=%s" % ("all" if nb is None else nb))
    assert _enrich_tok(out) == tok, (out, tok)
    return ",".join(out)


def _legacy_w_tok(body):
    """v89 'W' token body (frozen, readable for old caches) -> canonical 'W...' string."""
    t = body.split(":")
    ks = [complex(x) for x in t[1:] if x[:1] != "w"]
    w = [x for x in t[1:] if x[:1] == "w"]
    minw = float(w[0][1:]) if w else 1.0
    return "W%r:" % float(t[0]) + ":".join(_fk(k) for k in ks) + ("" if minw == 1.0 else ":w%r" % minw)


def enrich_args(tok, K=None):
    """'X' token -> (r_e, kap_dict, minw) for RadialBasis(enrich=...); kap_dict = {k: kappa_k}, filled for k = 1..K
    (default kappa_k = k*kappa1) when K is given, else only k = 1 and the explicit entries.
    Legacy v89 'W' token -> (r_e, [kappa...], minw) (tuple-list form, frozen)."""
    if tok[:1] == "W":
        t = tok[1:].split(":")
        w = [x for x in t[1:] if x[:1] == "w"]
        return float(t[0]), [complex(x) for x in t[1:] if x[:1] != "w"], float(w[0][1:]) if w else 1.0
    if tok[:1] != "X":
        raise ValueError("enrichment token %r" % tok)
    t = tok[1:].split(":")
    r_e, k1, minw, kap = float(t[0]), complex(t[1]), 1.0, {}
    for x in t[2:]:
        if x[:1] == "w":
            minw = float(x[1:])
        elif x[:1] == "b":                       # v91 bubble cap: see enrich_nb
            continue
        else:
            k, v = x.split("@"); kap[int(k)] = complex(v)
    out = {1: k1}
    for k in (range(2, int(K) + 1) if K is not None else sorted(kap)):
        out[k] = kap.get(k, k * k1)
    return r_e, out, minw


def _env_zone():
    """GAL_ZONE='r_d,M_in,M_out' (v93, ZONE_SPEC.md); unset/''/'0' = off -> None.  Returns the RAW triple
    (r_d_str, M_in, M_out): r_d may be '~70' (nearest node), resolved against the size's mesh by _zone_tok."""
    g = os.environ.get("GAL_ZONE", "").strip()
    if not g or g == "0":
        return None
    t = [x.strip() for x in g.split(",") if x.strip()]
    if len(t) != 3:
        raise ValueError("GAL_ZONE %r: want 'r_d,M_in,M_out' (r_d may be '~r')" % g)
    return t[0], int(t[1]), int(t[2])


def _zone_tok(r_d, M_in, elems, M_out=None, lift=False):
    """Canonical 'Z<repr(node)>:<M_in>' for an element list elems [(a,b),...].  r_d: float (must equal a node to 1e-9)
    or '~r' (nearest node).  Validity (ZONE_SPEC s1): r_d interior node (not 1, not R, not the lift node R-delta),
    >= 2 elements per zone, 0 < M_in < M_out (when M_out given).  ValueError otherwise."""
    nodes = [float(elems[0][0])] + [float(b) for _, b in elems]
    E = len(elems)
    hi = E - 1 if lift else E                                   # node index of R-delta (lift) or R
    if isinstance(r_d, str) and r_d.strip().startswith("~"):
        r = float(r_d.strip()[1:])
        i = int(np.argmin([abs(x - r) for x in nodes]))
    else:
        r = float(r_d)
        i = int(np.argmin([abs(x - r) for x in nodes]))
        if abs(nodes[i] - r) > 1e-9:
            raise ValueError("GAL_ZONE r_d=%r is not a mesh node (nearest %r; use '~%g')" % (r_d, nodes[i], r))
    if not (0 < i < hi):
        raise ValueError("GAL_ZONE r_d=%r: must be an interior node (not 1, R or the lift node)" % (r_d,))
    n_out_el = hi - i                                          # outer elements excluding the lift element
    if i < 2 or n_out_el < 2:
        raise ValueError("GAL_ZONE r_d=%r: need >= 2 elements per zone (inner %d, outer %d)" % (r_d, i, n_out_el))
    M_in = int(M_in)
    if not (M_in > 0 and (M_out is None or M_in < int(M_out))):
        raise ValueError("GAL_ZONE: need 0 < M_in < M_out (M_in=%r, M_out=%r)" % (M_in, M_out))
    return "Z%r:%d" % (nodes[i], M_in)


def zone_args(tok):
    """'Z<r_d>:<M_in>' -> (r_d, M_in); 'Z0' / '' / None -> None."""
    if not tok:
        return None
    if isinstance(tok, (tuple, list)):
        return float(tok[0]), int(tok[1])
    tok = str(tok)
    if tok[:1] not in "Zz":
        raise ValueError("zone token %r" % tok)
    if tok[1:] in ("0", ""):
        return None
    a, _, b = tok[1:].partition(":")
    if not b:
        raise ValueError("zone token %r: want Z<r_d>:<M_in>" % tok)
    return float(a), int(b)


def zone_env(tok, M_out=None):
    """GAL_ZONE string reproducing a zone: tok = 'Z..' token (M_out required) or a size spec / meta (M_out = its M).
    None/'Z0'/off size -> '0'."""
    if isinstance(tok, str) and tok[:1] in "Zz":
        za = zone_args(tok)
    else:
        d = parse_size(tok, _env_default=not isinstance(tok, dict))
        za = d.get("zone"); M_out = d["M"] if M_out is None else M_out
    if za is None:
        return "0"
    if M_out is None:
        raise ValueError("zone_env(%r): M_out needed for a bare Z token" % (tok,))
    return "%r,%d,%d" % (float(za[0]), int(za[1]), int(M_out))


def _zone_apply(out, zraw, env_mout=None):
    """Resolve/validate zone zraw=(r_d, M_in) against the size dict out; sets out['zone']=(r_d, M_in)."""
    if out["layout"] in LAYOUTS:
        raise ValueError("GAL_ZONE is not supported for the doc80 layouts")
    if env_mout is not None and int(env_mout) != out["M"]:
        raise ValueError("GAL_ZONE M_out=%d != size M=%d (M_out is the size's M)" % (env_mout, out["M"]))
    el = make_elems(out["elems"], out["lift"], out.get("grade"))
    out["zone"] = zone_args(_zone_tok(zraw[0], zraw[1], el, M_out=out["M"], lift=out["lift"]))
    return out


def parse_size(size, _env_default=True):
    """Canonical size spec -> dict(layout, elems, p, M, K, lift, nf).  Accepted forms:
      'E,p,M,K'            uniform_geometric(E), degree p; lift = GAL_LIFT env (legacy, unchanged)
      'E,p,M,K,L0' / ',L1' uniform, explicit lift flag
      '...,Gr:h'           (v86) graded: E geometric elements on [1,r], then elements of width ~h to RDOM[-delta]
                           (total count = E + ceil((RDOM[-delta]-r)/h)); a string spec without a G token takes
                           GAL_GRADE env (unset = plain geometric); meta dicts never take the env default
      'doc80,M,K[,L0|L1]'  RadialBasis.from_layout('doc80') (production nodes, p 5..64); bare = L1 (the layout
      'doc80_small,M,K[,Lx]'  definition incl. the lift element, as gal_pc 'doc80,M,K'); same nodes, p 5..8
      a 5th plain integer (gal_newton nf) is accepted and ignored; dicts from parse_size / gal_newton.parse_size
      (keys elems,p,M,K[,layout,lift]) and JSON strings of them are accepted.
    For the doc80 layouts elems = -1 (flag) and p = max degree."""
    if isinstance(size, str) and size.strip().startswith("{"):
        import json
        size = json.loads(size)
    if isinstance(size, dict):
        if "spec" in size:
            return parse_size(size["spec"], _env_default=False)
        lay = size.get("layout", "uniform")
        if lay in LAYOUTS:
            return parse_size("%s,%d,%d,L%d" % (lay, size["M"], size["K"], int(bool(size.get("lift", True)))))
        L = size.get("lift")
        L = _env_lift() if L is None else bool(L)
        g = size.get("grade")
        out = dict(layout="uniform", elems=int(size["elems"]), p=int(size["p"]), M=int(size["M"]),
                   K=int(size["K"]), lift=L, nf=int(size.get("nf", 3)), grade=tuple(g) if g else None)
        if size.get("enrich"):
            e = str(size["enrich"])
            out["enrich"] = _legacy_w_tok(e[1:]) if e[:1] == "W" else _enrich_tok(
                e[1:].split(":")[:2] + ["w=" + x[1:] if x[:1] == "w" else x for x in e[1:].split(":")[2:]])
        z = size.get("zone")                                    # v93 (ZONE P2): never the env default
        if z:
            z = zone_args(z)
            if z:
                _zone_apply(out, z)
        return out
    tok = [t for t in str(size).replace(" ", "").split(",") if t]
    lift = None
    grade = _env_grade() if _env_default else None
    enr = _env_enrich() if _env_default else None              # v89
    zt = [t for t in tok if t[:1] in "Zz"]                       # v93 ZONE P2
    zraw, zmout = None, None
    if zt:
        if zt[0][1:2] == "~":                                    # v93 integration: 'Z~r:M_in' = nearest node (as GAL_ZONE)
            _a, _, _b = zt[0][1:].partition(":")
            zraw = (_a, int(_b))
        else:
            zraw = zone_args(zt[0])
        tok = [t for t in tok if t[:1] not in "Zz"]
    elif _env_default:
        ez = _env_zone()
        if ez:
            zraw, zmout = (ez[0], ez[1]), ez[2]
    et = [t for t in tok if t[:1] in "XxWw"]
    if et:
        e = et[0]; body = e[1:]
        if body in ("0", ""):
            enr = None
        elif e[:1] in "Ww":                                    # legacy v89 token (frozen)
            enr = _legacy_w_tok(body)
        else:
            b = body.split(":")
            enr = _enrich_tok(b[:2] + ["w=" + x[1:] if x[:1] == "w" else x for x in b[2:]])
        tok = [t for t in tok if t[:1] not in "XxWw"]
    gt = [t for t in tok if t[:1] in "Gg"]
    if gt:
        grade = None if gt[0][1:] in ("0", "") else tuple(float(t) for t in gt[0][1:].split(":")); tok = [t for t in tok if t[:1] not in "Gg"]
    if tok and tok[-1][:1] in "Ll" and tok[-1][1:] in ("0", "1"):
        lift = tok.pop()[1:] == "1"
    try:
        if tok and tok[0] in LAYOUTS:
            if len(tok) != 3:
                raise ValueError
            if enr:
                raise ValueError("GAL_ENRICH is not supported for the doc80 layouts")
            if zraw:
                raise ValueError("GAL_ZONE is not supported for the doc80 layouts")
            M, K = int(tok[1]), int(tok[2])
            from gal_basis import DOC80_P_SMALL_MAX, DOC80_P_MAX
            return dict(layout=tok[0], elems=-1, p=DOC80_P_MAX if tok[0] == "doc80" else DOC80_P_SMALL_MAX,
                        M=M, K=K, lift=True if lift is None else lift, nf=3, grade=None)
        if len(tok) not in (4, 5):
            raise ValueError
        v = [int(t) for t in tok]
    except ValueError:
        raise ValueError("size %r: want 'E,p,M,K[,L0|L1]' or 'doc80[_small],M,K[,L0|L1]' (API.md SIZE SPEC)" % (size,))
    out = dict(layout="uniform", elems=v[0], p=v[1], M=v[2], K=v[3], lift=_env_lift() if lift is None else lift,
               nf=v[4] if len(v) > 4 else 3, grade=grade)
    if enr:
        out["enrich"] = enr
    if zraw:
        _zone_apply(out, zraw, zmout)
    return out


def size_str(size):
    """Canonical string of a size spec (cache / PHASE_REF key; written to output meta).
    uniform with lift == GAL_LIFT env -> 'E,p,M,K' (legacy form, unchanged); uniform otherwise -> 'E,p,M,K,Lx';
    doc80 layouts -> always 'doc80[_small],M,K,Lx'."""
    d = parse_size(size)
    if d["layout"] in LAYOUTS:
        return "%s,%d,%d,L%d" % (d["layout"], d["M"], d["K"], d["lift"])
    s = "%d,%d,%d,%d" % (d["elems"], d["p"], d["M"], d["K"])
    s = s if d["lift"] == _env_lift() else s + ",L%d" % d["lift"]
    if d.get("grade"):
        s = s + "," + _grade_tok(d["grade"])
    else:
        s = s + ",G0" if _env_grade() else s     # explicit 'not graded' when the env would otherwise grade it
    if d.get("enrich"):                          # v89
        s = s + "," + d["enrich"]
    else:
        s = s + ",X0" if _env_enrich() else s    # explicit 'not enriched' when the env would enrich it
    if d.get("zone"):                            # v93 ZONE P2
        return s + ",Z%r:%d" % (float(d["zone"][0]), int(d["zone"][1]))
    return s + ",Z0" if _env_zone() else s       # explicit 'not zoned' when the env would zone it


def size_meta(size):
    """JSON-able dict for output meta['size']: parse_size + 'spec' (canonical string).  Old readers that do
    meta['size']['elems'] see elems = -1 for doc80 (never a valid uniform mesh), so they cannot mislabel it."""
    d = parse_size(size)
    d = {k: (bool(v) if k == "lift" else list(v) if k == "zone" else v) for k, v in d.items()}
    d["spec"] = size_str(size)
    return d


RDOM = float(os.environ.get("GAL_R", "100"))   # v37 (188/189): outer radius; default 100 = unchanged behaviour


def make_elems(E, lift=None, grade=None):
    """grade=(r_switch, h): E geometric elements on [1, r_switch] + equal elements of width <= h to RDOM[-delta].
    The gal mesh: E geometric elements on [1, RDOM - delta] (+ the thin lift element, BASIS_SPEC). RDOM = env GAL_R (default 100)."""
    lift = LIFT if lift is None else lift
    Rend = RDOM - LIFT_DELTA if lift else RDOM
    if grade:
        g = [float(t) for t in grade]
        if len(g) < 2 or len(g) % 2:
            raise ValueError("GAL_GRADE %r invalid (want r1,h1[,r2,h2,...])" % (grade,))
        rs_, hs_ = g[0::2], g[1::2]
        if not (1 < rs_[0] and all(a < b for a, b in zip(rs_, rs_[1:])) and rs_[-1] < Rend and min(hs_) > 0):
            raise ValueError("GAL_GRADE %r invalid for R=%g" % (grade, RDOM))
        el = uniform_geometric(E, rs_[0])
        ends = rs_[1:] + [Rend]                 # v92: stage i = uniform width <= h_i on [r_i, r_{i+1}]
        for a, b, h in zip(rs_, ends, hs_):
            nu = int(np.ceil((b - a) / h - 1e-9))
            x = np.linspace(a, b, nu + 1); x[-1] = b
            el += list(zip(x[:-1], x[1:]))
    else:
        el = uniform_geometric(E, Rend)
    return el + [(RDOM - LIFT_DELTA, RDOM)] if lift else el


def make_basis(E, p=None, lift=None):
    """RadialBasis of a size.  make_basis(E, p[, lift]) (uniform; lift default GAL_LIFT) or make_basis(size_spec)."""
    if p is None:
        d = parse_size(E)
        if d["layout"] in LAYOUTS:
            return RadialBasis.from_layout(d["layout"], delta=LIFT_DELTA if d["lift"] else None)
        E, p, lift, grade, enr = d["elems"], d["p"], d["lift"], d.get("grade"), d.get("enrich")
    else:
        d, grade, enr = None, None, None
    lift = LIFT if lift is None else lift
    el = make_elems(E, lift, grade)
    pp = [p] * (len(el) - 1) + [5] if lift else p
    if enr:
        if enr[:1] == "X":                       # v91: (r_e, kap_dict, minw, nb)
            return RadialBasis(el, pp, enrich=enrich_args(enr, K=d["K"]) + (enrich_nb(enr),))
        return RadialBasis(el, pp, enrich=enrich_args(enr))
    return RadialBasis(el, pp)


def _core_for(size):
    key = size_str(size) + "|Re=%g|env_lift=%d" % (RE, _env_lift())
    if key not in _CACHE:
        d = parse_size(size)
        zl = None
        if d.get("zone"):                                               # ZONE (P3); P2 fills d['zone'] = (r_d, M_in)
            r_d, M_in = d["zone"]
            b = make_basis(size)
            zl = ZoneLayout(b, d["K"], r_d, M_in, d["M"])
            _CACHE[key] = Core(b, d["K"], d["M"], nu=NU, zone=zl)
        else:
            _CACHE[key] = Core(make_basis(size), d["K"], d["M"], nu=NU)     # NU read at call time (set_re)
        _CACHE[key].size_spec = size_str(size)
        _CACHE[key].enrich_tok = d.get("enrich")                       # None unless enriched (P3)
        _CACHE[key].zone_args = d.get("zone")                          # v93: (r_d, M_in) or None (P3 builds Core.zone)
    return _CACHE[key]


def set_re(Re):
    """Set the Reynolds number used by _core_for (continuation; gal_newton calls this).  Cores cached for other
    Re stay keyed by their Re and are not reused."""
    global RE, NU
    RE, NU = float(Re), 2.0 / float(Re)
    tag = "|Re=%g|" % RE
    for k in [k for k in _CACHE if tag not in k]:     # drop Cores built for any other Re
        del _CACHE[k]
    return RE


def reset_state():
    """Clear all module-level mutable state (Core cache and phase references); RE/NU are left as set."""
    _CACHE.clear()
    PHASE_REF.clear()


def x_len(size):
    """Expected len(x) = fixS_dim(K, M) * basis.n + 1  (zone: ZONE_SPEC sec.2 formula, = ZoneLayout.x_len)."""
    C = _core_for(size)
    if getattr(C, "zone", None) is not None:
        return C.zone.x_len
    return gf.fixS_dim(C.K, C.M, -1) * C.n + 1


def check_meta(meta, size):
    """Raise ValueError unless a packed-x meta (gal_dns / gal_seed_* / gal_newton) matches size: same canonical
    spec when meta carries one, and meta['n_radial'] == Core.n when present."""
    C = _core_for(size)
    ms = meta.get("size") if isinstance(meta, dict) else None
    if isinstance(ms, dict) and "spec" in ms and size_str(ms) != size_str(size):
        raise ValueError("size mismatch: x is %s, requested %s" % (size_str(ms), size_str(size)))
    if isinstance(ms, dict) and "spec" not in ms and "enrich" in ms \
            and parse_size(ms).get("enrich") != parse_size(size).get("enrich"):
        raise ValueError("enrichment mismatch: x has %s, requested %s" % (ms.get("enrich"), parse_size(size).get("enrich")))
    if isinstance(ms, dict) and "spec" not in ms and (ms.get("zone") or parse_size(size).get("zone")) \
            and zone_args(ms.get("zone")) != parse_size(size).get("zone"):   # v93 ZONE P2
        raise ValueError("zone mismatch: x has %s, requested %s" % (ms.get("zone"), parse_size(size).get("zone")))
    if isinstance(meta, dict) and "n_radial" in meta and int(meta["n_radial"]) != C.n:
        raise ValueError("n_radial %d in meta != Core(%s).n = %d" % (meta["n_radial"], size_str(size), C.n))


def set_phase_ref(size, c_ref):
    """INTEGRATION FIX.  Phase row = Im<ref_1, c_1> with ref = i t/|t|^2, t = d_tau c_ref:
    Im vdot(i t, c) = -Re<t, c>/|t|^2, the standard transversality Re<d_tau c_ref, c - c_ref> = 0
    (Re<t, c_ref> = 0 identically), so the SEED satisfies the phase row exactly and the Newton
    iterate is pinned transversally to the time-translation orbit of c_ref."""
    PHASE_REF[size_str(size)] = 1j * phase_ref(c_ref, _core_for(size).K)


def unpack_x(x, size):
    C = _core_for(size)
    if getattr(C, "zone", None) is not None:
        if len(x) != C.zone.x_len:
            raise ValueError("unpack_x: len(x) = %d but zone size %s needs x_len = %d"
                             % (len(x), size_str(size), C.zone.x_len))
        return C.zone.unpack(np.asarray(x[:-1], float)), float(x[-1])
    nx = gf.fixS_dim(C.K, C.M, -1) * C.n + 1
    if len(x) != nx:
        raise ValueError("unpack_x: len(x) = %d but size %s needs fixS_dim*n+1 = %d (n = %d)"
                         % (len(x), size_str(size), nx, C.n))
    c = gf.unpack(np.asarray(x[:-1]).reshape(-1, C.n), C.K, C.M, parity=-1)
    return c, float(x[-1])


def pack_x(c, Omega, size=None):
    """size=None or a single-zone size: unchanged.  Zone size: active (row, j) entries only (ZONE_SPEC sec.2)."""
    if size is not None:
        C = _core_for(size)
        if getattr(C, "zone", None) is not None:
            return np.concatenate([C.zone.pack(c), [Omega]])
    return np.concatenate([gf.pack(c, -1).ravel(), [Omega]])


def residual(x, size, f=None):
    """x = [gf.pack(c, parity=-1).ravel(), Omega] -> [gf.pack(R, -1).ravel(), phase]."""
    C = _core_for(size)
    c, Om = unpack_x(x, size)
    R = C.residual(c, Om, f=f)
    ref = PHASE_REF.get(size_str(size))
    ph = phase_row(c, ref, C.K) if ref is not None else 0.0
    if getattr(C, "zone", None) is not None:
        return np.concatenate([C.zone.pack(R), [ph]])
    return np.concatenate([gf.pack(R, -1).ravel(), [ph]])


def diagnostics(r, size):
    """Named sub-norms of a residual vector r (from residual(x, size)) or of a state x
    (detected by length? no: always pass a RESIDUAL).  Keys: 'k=K' (harmonic |k|, +-k combined),
    'm<=a' m-bands, 'el=i' radial element (dofs whose support starts in element i; trace rows
    reported as 'trace'), 'phase'."""
    C = _core_for(size)
    Z = getattr(C, "zone", None)                      # v93 ZONE_SPEC sec.8 (P9): packed over act -> dense c (zeros inactive)
    if Z is None:
        R = gf.unpack(np.asarray(r[:-1]).reshape(-1, C.n), C.K, C.M, -1)
    else:
        R = np.asarray(Z.unpack(np.asarray(r[:-1])))
    K, M = C.K, C.M
    out = {}
    for k in range(K + 1):
        out[f"k={k}"] = float(np.sqrt(np.sum(abs(R[K + k]) ** 2) + (k > 0) * np.sum(abs(R[K - k]) ** 2)))
    am = abs(C.mv)
    edges = sorted(set([min(M, e) for e in (2, 5, 10, 20, 40, M)]))
    lo = 0
    for e in edges:
        sel = (am >= lo) & (am <= e)
        if sel.any():
            out[f"m={lo}..{e}"] = float(np.linalg.norm(R[:, sel]))
        lo = e + 1
    b = C.basis
    ti = set(np.atleast_1d(getattr(b, "trace_idx", [])).tolist())
    owner = getattr(b, "dof_elem", None)
    if owner is None:   # fallback: element of the dof's leftmost support via eval at element midpoints
        nodes = np.asarray(b.nodes)
        mids = 0.5 * (nodes[:-1] + nodes[1:])
        V = abs(b.eval(mids, 0)) > 0          # (n_elem, n)
        owner = np.argmax(V, axis=0)
    npoly = int(getattr(b, "n_poly", C.n))   # v90: enrichment slots (j >= n_poly) excluded from per-element keys
    owner = np.asarray(owner)[:npoly]
    for e in range(int(np.max(owner)) + 1):
        js = [j for j in range(npoly) if owner[j] == e and j not in ti]
        if js:
            out[f"el={e}"] = float(np.linalg.norm(R[:, :, js]))
    if ti:
        out["trace"] = float(np.linalg.norm(R[:, :, sorted(ti)]))
    if getattr(b, "n_enr", 0):               # v90: sub-norm on enrichment rows (k=0 rows are the identity rows c)
        out["enr"] = float(np.linalg.norm(R[:, :, b.enr_slice]))
    if Z is not None:   # v93: bands are clipped to M_e per element by construction (inactive entries are 0); per-zone norms
        Me = np.asarray(Z.elem_M); jin = [j for j in range(npoly) if Me[min(owner[j], len(Me) - 1)] == Z.M_in and j not in ti]
        jout = [j for j in range(C.n) if j not in set(jin)]
        hi = am > Z.M_in
        out["zone"] = {"in": float(np.linalg.norm(R[:, :, jin])), "out": float(np.linalg.norm(R[:, :, jout])),
                       "zo": float(np.linalg.norm(R[:, hi])), "inact": float(np.linalg.norm(R[:, ~np.asarray(Z.act)]))}
    out["total"] = float(np.linalg.norm(R))
    out["phase"] = float(abs(r[-1]))
    return out
