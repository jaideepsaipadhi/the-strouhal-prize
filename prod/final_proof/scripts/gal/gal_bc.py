"""gal_bc.py -- base flow, r = R (=100) exterior closure, border rows and force read-out
for the Galerkin solver (see API.md, section gal_bc).

Conventions (shared contract, gal_core.py):  u = (psi_y, -psi_x), u_r = psi_th/r, u_th = -psi_r,
omega = -Delta psi, nu = 2/Re, unit radius, U_inf = e_1, St = Omega/pi, C_d = D (00_THEOREM).
psi_tot = psi_base + sum c[k+K, m+M, j] e^{ik tau} e^{im th} phi_j(r).

1. BASE FLOW.  psi_base = f(r) sin th,  f = r - 2 + 1/r = (r-1)^2/r.
   Not the pure potential r - 1/r: the radial basis has psi = psi_r = 0 at r = 1 built in, so the base
   must itself be no-slip (f(1) = f'(1) = 0).  f = (r - 1/r) - 2(1 - 1/r): uniform flow + a smooth
   O(1) correction with omega_base = -2 sin(th)/r^2.  The far field is NOT imposed through the base: the
   closure rows below act on the TOTAL trace (base + Galerkin), so the choice of base only changes
   what the Galerkin part carries.

2. r = R CLOSURE (per harmonic k, per m; replaces the Galerkin rows of the trace dofs q = 0, 1;
   the q = 2 trace test (66 sec.4.2's "c-row", test -P Delta l_2) stays a PDE row of gal_core).
   This is the exterior coupling of the proof pipeline (spec_core.resid / omann, 'fix' rows), written
   on the uniform theta ring (wake map a = 0) and in m-coefficients:
     row A (psi / Laplace DtN, exact for any decaying harmonic exterior):
        R psi_r,m + |m| psi_m  =  delta_{k0} [ 2R sinhat_m + R ssrc_m D ]
        (uniform flow r sin th satisfies it exactly; D = drag, ssrc = omann.border's Oseen-wake source)
     row B (omega / Oseen exterior, conjugated W-variable symbol, lam_e = i k Omega):
        pointwise on theta_b = 2 pi b/(2M+1):  rs(th) [ R om_r - q2(th) om - tsin(th) om_th - Rm om ] = 0,
        Rm = j2 (z - sqrt(z^2 + m^2)) per m (resummed ring operator), then DFT back to m (an invertible
        recombination of the 2M+1 collocation rows, i.e. exactly equivalent to collocation).
        Derived from om = e^{lam x} W, W = sum c_m K_m(mu r) e^{im th}, mu^2 = lam^2 + i k Omega/nu,
        lam = 1/(2 nu).  Exact W-variable DtN pushed back to om; remainder O(m^4/z^3), z = mu R ~ 1.6e3.
        The om-variable is used on purpose: the W unknown is not coercive (MACHINERY closeout 20).
     row B, dtn='exact' (sec. 2b, Closure.exact_dtn):
        R (om_r - X om) = 0 with X = Phi' Phi^+ from the Jacobi-Anger exterior trace pairs, applied factored
        X = L(k, Omega) U_r^T (rank r = 57 at M = 384, 86 at M = 603).  Error on exact exterior solutions
        1.6e-12 (k = 0), ~4e-14 (k != 0) at a grid anchor, <= 3e-10 off-anchor (M = 384, R = 100).
     row B at k = 0, GAL_DTN_K0=arb (v67b, doc 313): R (om_r - X0 om) with X0 = P_M X P_M the EXACT k = 0 Oseen DtN
        on band-limited traces (closed form lam cos + T+ diag(lam K_n'/K_n) T-, Jacobi-Anger, arb-enclosed table built by
        scripts/a313/dtnk0_313.py, cached as dtnK0arb_v1_*.npz in CACHE_DIR).  Overrides the symbol/exact row at k = 0
        only; k != 0 unchanged.  Omega-free.  Frozen per process (k0_dtn_mode); default 'off' = previous behaviour.
     MODE (v23, resolve_dtn): explicit dtn > env GAL_DTN (symbol|exact|auto) > auto = exact iff M >= 350
        (production M = 603 -> exact; pipeline test sizes -> symbol).  Logged once to stderr; the env/auto
        choice is frozen per M per process (a mid-run GAL_DTN change raises), and gal_core's hook, gal_jac's
        dense_blocks and defect_dd all resolve through closure_for/resolve_dtn -> never a silent mismatch.
     OMEGA (v23): X depends on (k, Omega) only via the diagonal G = mu K_n'/K_n; Omega-free SVD part and the
        per-(k, anchor) factor are disk-cached (CACHE_DIR, env GAL_DTN_CACHE).  The Omega-variation is taken
        from a grid anchor dtn_anchor(Omega) (grid 1e-3) on the visible columns only (see _ExactBasis.factor:
        float noise ~5e-3 on the near-null directions makes a raw Omega-derivative meaningless);
        rows_from_omega_dOmega / boundary_rows_dOmega give the analytic Omega column (FD-consistent ~3e-5).
        M/R study (mr_study): the symbol residual is FLAT in M once M >= 256 (3.86e-4 at k = 0, R = 100 for
        M = 256..2048) and scales 1/R at k = 0, 1/R^2 at k != 0 -> it is the symbol remainder, not M-truncation.
   D is ELIMINATED through the drag row (C-pivot 1, 70 sec.1): D := drag_functional(c) (k = 0, linear in c),
   i.e. the k = 0 block is solved "bordered by drag" exactly.  bordered_k0() exposes (U_D, V_D) for the
   certificate and drag_loop_gain() reports s_D (70 sec.3).

3. BORDER / Lemma B (70 sec.2, REFEREE 68-70): drag row, phase row, kernel fill A^ = A + u phi^T via an
   exact Sherman-Morrison update of any approximate inverse P (one extra solve, scalar 1 + phi^T P u),
   the closed-form bordered inverse cal_A(P), and S^_(phi, Omega) = -1 at an exact orbit.

4. FORCES: C_d(t), C_l(t) from the wall traces:  (F_x, F_y) = nu oint (om_r - om)(sin th, -cos th) dth
   at r = 1, with om_r - om = -psi_rrr(1) (psi = psi_r = 0 there).  The om_r part is the PRESSURE
   (wall momentum balance: (1/r) p_th = -nu om_r at a no-slip wall, the unsteady and convective terms vanish
   there -- the pressure enters only through this identity, never as an unknown, consistent with the
   pressure-free Stokes pairing of 72), the -om part the wall shear.
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "vendor"))

RE = 65.0
NU = 2.0 / RE


# =============================================================== 1. base flow
def psi_base_radial(r, d=0):
    """d-th r-derivative of f(r) = r - 2 + 1/r (d = 0..4)."""
    r = np.asarray(r, float)
    if d == 0:
        return r - 2.0 + 1.0 / r
    if d == 1:
        return 1.0 - r ** -2
    return (-1.0) ** d * np.prod(range(1, d + 1)) * r ** (-d - 1.0)


def psi_base(r, th):
    return psi_base_radial(r) * np.sin(th)


def base_modes(r):
    """{m: (4, nr) complex}: d^0..3/dr of the e^{im th} coefficient of psi_base (k = 0).  gal_core hook."""
    g = np.array([psi_base_radial(r, d) for d in range(4)])
    return {1: g / 2j, -1: -g / 2j}


def _base_trace(r0, M):
    """(4, 2M+1) coefficients of psi_base derivatives 0..3 at radius r0 (k = 0)."""
    T = np.zeros((4, 2 * M + 1), complex)
    for m, g in base_modes(np.array([float(r0)])).items():
        if abs(m) <= M:
            T[:, M + m] = g[:, 0]
    return T


# =============================================================== 2. r = R closure
def mu_of(lam, lam_e):
    m = np.sqrt(lam * lam + 2 * lam * lam_e + 0j)
    return m if m.real >= 0 else -m


def omega_from_psi(T, r0, M):
    """T (4, 2M+1): psi, psi_r, psi_rr, psi_rrr coefficients at r0 -> (om, om_r) coefficients."""
    m2 = np.arange(-M, M + 1, dtype=float) ** 2
    p0, p1, p2, p3 = T
    om = -(p2 + p1 / r0 - m2 * p0 / r0 ** 2)
    omr = -(p3 + p2 / r0 - p1 / r0 ** 2 - m2 * p1 / r0 ** 2 + 2 * m2 * p0 / r0 ** 3)
    return om, omr


# ------------------------------------------------------------------ m = 0 swirl edge (v62, docs 240/241)
# v67 (2026-10-01): DEFAULT IS NOW "DTN" (production BC, doc 309; c1 = 1.41259776637 C2 edge N). 0F superseded.
# "0F" (default v62-v66): m = 0 test/trial space of the walled core -- flux dof psi_0(R) free (its own Stokes row,
#   never written), swirl V(R) = -psi_0'(R) = 0 (Dirichlet velocity edge).  This is the Y_c convention
#   SETTLED in 240 sec.1 / 241 (c1 = 1.34235915305, c1_240_arb.py edge 'D').
# "DTN": pre-v62 behaviour -- row B (Oseen omega closure) in the m = 0 q = 1 slot = free/DtN swirl edge
#   (c1 = 1.40899391969, edge 'N'; BASIS_SPEC sec.3 'LIFT q = 1, m = 0').
# Row A is never imposed at m = 0 in either mode.  Read per call (env GAL_BC_M0), so residual, gal_jac
# (dense_blocks), gal_dns and (v62b) defect_dd.closure_rows see the same convention.
def m0_edge():
    v = os.environ.get("GAL_BC_M0", "DTN").strip().upper() or "DTN"   # v67: default DTN (309)
    if v not in ("0F", "DTN"):
        raise ValueError("GAL_BC_M0 must be '0F' or 'DTN' (got %r)" % v)
    return v


class Closure:
    """r = R exterior rows for harmonics |k| <= K, modes |m| <= M."""

    def __init__(self, M, R=100.0, Re=RE, wake_source=True, dtn=None):
        self.M, self.R, self.Re = int(M), float(R), float(Re)
        self.dtn, self.dtn_source = resolve_dtn(self.M, dtn, _src=True)
        self.nu = 2.0 / self.Re
        self.lam = 1.0 / (2 * self.nu)
        self.N = 2 * self.M + 1
        self.m = np.arange(-self.M, self.M + 1)
        self.th = 2 * np.pi * np.arange(self.N) / self.N
        self.sin_hat = np.zeros(self.N, complex)
        if self.M >= 1:
            self.sin_hat[self.M + 1], self.sin_hat[self.M - 1] = 1 / 2j, -1 / 2j
        self.ssrc = self._ssrc() if wake_source else np.zeros(self.N, complex)
        self._sym = {}
        self._xb = None                      # exact-DtN Omega-free factor (_ExactBasis), built lazily
        self.k0 = k0_dtn_mode()               # v67b (313): 'arb' -> exact k = 0 row from the arb table
        self._X0 = None
        self._X0rad = None
        self.knz = knz_dtn_mode()             # v69 (326): 'arb' -> exact k != 0 rows from arb tables at Omega* (+ dX Taylor)
        self._XK = {}

    # --- omann.border's Oseen wake source s_src (per m), exact quadrature, cached on disk-free memo
    _SS = {}

    def _ssrc(self):
        key = (self.M, self.R, self.Re)
        if key in Closure._SS:
            return Closure._SS[key]
        fn = _cache_path("ssrc", M=self.M, R=self.R, Re=self.Re)
        d = _cache_load(fn, ("s",))
        if d is not None and d["s"].shape == (self.N,):
            Closure._SS[key] = d["s"]
            return d["s"]
        from scipy.special import kve, ive
        from scipy.integrate import quad
        z0 = self.lam * self.R
        s = np.zeros(self.N, complex)
        for am in range(1, self.M + 1):
            f = lambda u: u ** (-am) * kve(1.0, z0 * u) * ive(am, z0 * u)
            v1, _ = quad(f, 1.0, 1.0 + 80.0 / am, limit=400, epsabs=0, epsrel=1e-11)
            v2, _ = quad(f, 1.0 + 80.0 / am, 200.0, limit=400, epsabs=0, epsrel=1e-9)
            I = v1 + v2 + (1.0 / (2 * z0)) * 200.0 ** (-am) / am
            for m in (am, -am):
                s[self.M + m] = (1j * m / (2 * np.pi * self.nu)) * I
        Closure._SS[key] = s
        _cache_save(fn, s=s)
        return s

    # --- ring symbol (omann.Ann.symbol fix=True with a = 0, and spec_core.ring_m RESUM)
    def symbol(self, k, Omega):
        key = (int(k), float(k * Omega))
        if key not in self._sym:
            lam_e = 1j * k * Omega
            mu = mu_of(self.lam, lam_e)
            z = mu * self.R
            t = self.lam / mu
            c, s = np.cos(self.th), np.sin(self.th)
            j2 = 1.0 - 1.0 / z
            q2 = z * (t * c - 1.0) - 0.5 + j2 / (8 * z) + j2 * (z * t * t * s * s / 2.0 + (t / 2) * c)
            tsin = j2 * t * s
            rs = 1.0 / (1.0 - q2)
            Rm = j2 * (z - np.sqrt(z * z + self.m.astype(float) ** 2 + 0j))
            self._sym[key] = (q2, tsin, rs, Rm, z)
        return self._sym[key]

    # --- 2b. EXACT Oseen DtN (Jacobi-Anger), REFEREE v21 "row B exact DtN computable"
    def exact_basis(self, rcond=1e-15):
        if self._xb is None or self._xb.rcond != rcond:
            self._xb = _ExactBasis.get(self.M, self.R, self.Re, rcond)
            self.exact_rank = self._xb.r
        return self._xb

    def exact_factor(self, k, Omega, rcond=1e-15, deriv=False):
        """X(k, Omega) = L @ Ur^T (low rank r).  Returns L (N, r) [and dL/dOmega if deriv]."""
        return self.exact_basis(rcond).factor(int(k), float(Omega), deriv)

    def exact_dtn(self, k, Omega, rcond=1e-15):
        """(2M+1)^2 matrix X with om_r = X om on the trace of every decaying Oseen exterior solution
        om = e^{lam x} W, (Delta - mu^2) W = 0, W = sum_n c_n K_n(mu r) e^{in th}, up to rcond.
        Jacobi-Anger e^{lam R cos th} = sum_j I_j(lam R) e^{ij th} gives the exterior trace pairs in m-space:
           Phi_{mn}  = I^_{m-n}(lam R) K^_n(mu R)
           Phi'_{mn} = lam/2 (I^_{m-n-1} + I^_{m-n+1}) K^_n + I^_{m-n} mu K^'_n        (^ = exp-scaled)
        and X = Phi' Phi^+ (pseudo-inverse on singular values > rcond * max).
        FACTORED (v23): with columns normalised by |K^_n|, Phi = A P, A_mn = I^_{|m-n|}(lam R) (real, Omega-free),
        P = diag(K^_n/|K^_n|) unitary, so Phi^+ = P^* A^+ EXACTLY (same singular values, same truncation):
            X(k, Omega) = (Bm + A G) A^+,   Bm = lam/2 (I^_{m-n-1} + I^_{m-n+1}),  G = diag(mu K'_n(mu R)/K_n(mu R)).
        A^+ = V_r S_r^-1 U_r^T is Omega- and k-free (disk-cached, _ExactBasis); (k, Omega) enter only through
        the diagonal log-derivative G, whose Omega-derivative is analytic (Bessel ODE) -> exact dX/dOmega.
        Phi is exponentially ill-conditioned (upstream traces carry weight e^{-2 lam R}), so X is the DtN on
        the numerically visible exterior subspace (rank r; traces orthogonal to range(U_r) are mapped to
        om_r = 0, REFEREE v22); truncation of the input trace is exponentially small once
        M >> sqrt(2 lam R * 37) (~350 at R = 100, Re = 65)."""
        L = self.exact_factor(k, Omega, rcond)
        return L @ self.exact_basis(rcond).Ur.T

    def k0_table(self):
        """X0 (2M+1)^2 float: exact k = 0 DtN on |m| <= M (313).  Loaded from CACHE_DIR; built in-process only if
        M <= K0_BUILD_MAX (cheap test sizes) or GAL_DTN_K0_BUILD=1, otherwise a missing table raises with the command."""
        if self._X0 is None:
            fn = os.path.join(CACHE_DIR, "dtnK0arb_v1_M%d_R%r_Re%r.npz" % (self.M, float(self.R), float(self.Re)))
            d = _cache_load(fn, ("X", "Xrad"))
            if d is None:
                a313 = os.path.join(HERE, "..", "a313")
                if self.M <= K0_BUILD_MAX or os.environ.get("GAL_DTN_K0_BUILD", "") == "1":
                    sys.path.insert(0, a313)
                    import dtnk0_313
                    print("[gal_bc] building exact k=0 DtN table M=%d R=%g Re=%g (313) ..." % (self.M, self.R, self.Re),
                          file=sys.stderr, flush=True)
                    Xm, Xr, meta, _ = dtnk0_313.build(self.M, self.R, self.Re, procs=int(os.environ.get("GAL_DTN_K0_PROCS", "1")),
                                                     verbose=False)
                    dtnk0_313.save(fn, Xm, Xr, meta)
                    d = dict(X=Xm, Xrad=Xr)
                else:
                    raise FileNotFoundError("GAL_DTN_K0=arb: no table %s; build it with  python3 %s/dtnk0_313.py build %d %r %r "
                                            "--procs=N --out=%s" % (fn, a313, self.M, float(self.R), float(self.Re), fn))
            if d["X"].shape != (self.N, self.N):
                raise ValueError("k=0 DtN table %s has shape %s != (%d, %d)" % (fn, d["X"].shape, self.N, self.N))
            self._X0, self.k0_rad = np.asarray(d["X"], float), float(np.max(d["Xrad"]))
            self._X0rad = np.asarray(d["Xrad"], float)             # v68 (317): entrywise arb radius, for defect_dd
            self.k0_file = fn
        return self._X0

    def k0_table_rad(self):
        """(X0 mid, X0 entrywise radius) of the arb k = 0 table (v68, doc 317): |X0_true - X0_mid| <= rad."""
        X = self.k0_table()
        return X, self._X0rad

    def k_table(self, k):
        """(X, dX, Xrad, dXrad, Omega*) for |k| >= 1 under GAL_DTN_KNZ=arb (doc 326): X_k(Omega*) exact band-limited Oseen
        DtN and dX_k/dOmega at the frozen anchor Omega* = knz_omega(); X_{-k} = conj(X_k) (T+- real, G_{-k} = conj G_k).
        Loaded from CACHE_DIR (a326/dtnk_326.table_name); built in-process only if M <= K0_BUILD_MAX or
        GAL_DTN_K0_BUILD=1, otherwise a missing table raises with the build command."""
        ak = abs(int(k))
        if ak not in self._XK:
            a326 = os.path.join(HERE, "..", "a326")
            sys.path.insert(0, a326)
            import dtnk_326
            Os = knz_omega()
            fn = os.path.join(CACHE_DIR, dtnk_326.table_name(self.M, self.R, self.Re, ak, Os))
            d = _cache_load(fn, ("X", "Xrad", "dX", "dXrad"))
            if d is None:
                if self.M <= K0_BUILD_MAX or os.environ.get("GAL_DTN_K0_BUILD", "") == "1":
                    print("[gal_bc] building exact k=%d DtN table M=%d R=%g Re=%g Omega*=%r (326) ..." % (
                        ak, self.M, self.R, self.Re, Os), file=sys.stderr, flush=True)
                    out, meta, _ = dtnk_326.build(self.M, self.R, ak, Os, self.Re, deriv=True, verbose=False,
                                                  procs=int(os.environ.get("GAL_DTN_K0_PROCS", "1")))
                    dtnk_326.save(fn, out, meta)
                    d = out
                else:
                    raise FileNotFoundError("GAL_DTN_KNZ=arb: no table %s; build it with  python3 %s/dtnk_326.py build %d %r %d "
                                            "%r %r --deriv --procs=N --out=%s" % (fn, a326, self.M, float(self.R), ak, Os,
                                                                                   float(self.Re), fn))
            if d["X"].shape != (self.N, self.N):
                raise ValueError("k=%d DtN table %s has wrong shape %s" % (ak, fn, d["X"].shape))
            self._XK[ak] = (np.asarray(d["X"], complex), np.asarray(d["dX"], complex), np.asarray(d["Xrad"], float),
                            np.asarray(d["dXrad"], float), Os, fn)
        X, dX, Xr, dXr, Os, _ = self._XK[ak]
        if k < 0:
            return X.conj(), dX.conj(), Xr, dXr, Os
        return X, dX, Xr, dXr, Os

    def to_ring(self, a):
        return self.N * np.fft.ifft(np.fft.ifftshift(a, axes=-1), axis=-1)

    def from_ring(self, f):
        return np.fft.fftshift(np.fft.fft(f, axis=-1), axes=-1) / self.N

    def rows_from_omega(self, k, Omega, om, omr):
        """row B in m-coefficients from om, om_r coefficients (..., 2M+1) at R (batched over leading axes).
        dtn='exact': R (om_r - X om), X = exact_dtn(k, Omega) applied in factored form L (Ur^T om).
        k = 0 with GAL_DTN_K0=arb (313): R (om_r - X0 om), X0 the exact band-limited k = 0 DtN table."""
        if k == 0 and self.k0 == "arb":
            return self.R * (omr - om @ self.k0_table().T)
        if k != 0 and self.knz == "arb":         # v69 (326): R (om_r - [X_k(O*) + (Omega - O*) dX_k(O*)] om)
            X, dX, _, _, Os = self.k_table(k)
            return self.R * (omr - om @ X.T - (Omega - Os) * (om @ dX.T))
        if self.dtn == "exact":
            xb = self.exact_basis()
            return self.R * (omr - (om @ xb.Ur) @ self.exact_factor(k, Omega).T)
        q2, tsin, rs, Rm, _ = self.symbol(k, Omega)
        g = self.R * self.to_ring(omr) - q2 * self.to_ring(om) - tsin * self.to_ring(1j * self.m * om) \
            - self.to_ring(Rm * om)
        return self.from_ring(rs * g)

    def rows_from_omega_dOmega(self, k, Omega, om, h=None):
        """d/dOmega of row B at fixed trace (om).  exact: -R dX om, dX analytic (dG/dOmega);
        symbol: central difference in Omega (h = 1e-6 max(1, |Omega|)); row B is affine in om_r with an
        Omega-free om_r coefficient in both modes, so om_r drops out."""
        if k == 0:
            return np.zeros_like(om, dtype=complex)
        if self.knz == "arb":                     # v69 (326): the Taylor row is affine in Omega
            _, dX, _, _, _ = self.k_table(k)
            return -self.R * (om @ dX.T)
        if self.dtn == "exact":
            _, dL = self.exact_factor(k, Omega, deriv=True)
            return -self.R * ((om @ self.exact_basis().Ur) @ dL.T)
        h = h or 1e-6 * max(1.0, abs(Omega))
        z = np.zeros_like(om, dtype=complex)
        return (self.rows_from_omega(k, Omega + h, om, z) - self.rows_from_omega(k, Omega - h, om, z)) / (2 * h)

    def rows(self, k, Omega, T, D=0.0):
        """T (4, 2M+1): TOTAL trace coefficients psi..psi_rrr at R for harmonic k -> (rowA, rowB)."""
        A = self.R * T[1] + np.abs(self.m) * T[0]
        if k == 0:
            A = A - (2 * self.R * self.sin_hat + self.R * self.ssrc * D)
        om, omr = omega_from_psi(T, self.R, self.M)
        Bw = self.rows_from_omega(k, Omega, om, omr)
        if m0_edge() == "0F":                    # v62: m = 0 swirl edge is Dirichlet, V(R) = -psi_0'(R) = 0
            Bw = np.array(Bw, dtype=complex, copy=True)
            Bw[self.M] = self.R * T[1][self.M]
        return A, Bw

    def dense_blocks(self, k, Omega):
        """Linear maps (2M+1)x(2M+1) of the rows w.r.t. psi^(d)(R) coefficients, d = 0..3:
        returns (A[d], B[d]) lists (the affine k = 0 source is -(2R sinhat + R ssrc D)).
        omega_from_psi is diagonal in m, so B[d] = rows_from_omega(diag(a_d), diag(b_d))^T (one batched call)."""
        N, M = self.N, self.M
        A = [np.diag(np.abs(self.m).astype(complex)), self.R * np.eye(N, dtype=complex),
             np.zeros((N, N), complex), np.zeros((N, N), complex)]
        B = []
        for d in range(4):
            T = np.zeros((4, N), complex)
            T[d] = 1.0
            a, b = omega_from_psi(T, self.R, M)
            B.append(self.rows_from_omega(k, Omega, np.diag(a), np.diag(b)).T.copy())
        if m0_edge() == "0F":                    # v62: row m = 0 of B is R * psi_0'(R) (d = 1 only)
            for d in range(4):
                B[d][self.M, :] = 0.0
            B[1][self.M, self.M] = self.R
        return A, B

# ------------------------------------------------------------------ DtN mode selection (v23)
DTN_EXACT_MIN = 350          # exact Jacobi-Anger DtN resolves the trace only for M >~ 350 at R = 100 (REFEREE v22)
DTN_MODE = os.environ.get("GAL_DTN", "auto")      # legacy name; resolve_dtn() is the authority
_DTN_FROZEN = {}             # M -> (mode, source, env value): process-wide, so residual & Jacobian never differ
_DTN_LOGGED = set()


def resolve_dtn(M, dtn=None, _src=False):
    """Row-B DtN mode for M modes: explicit dtn ('symbol'|'exact') > env GAL_DTN ('symbol'|'exact'|'auto')
    > auto = 'exact' iff M >= DTN_EXACT_MIN.  The env/auto choice is FROZEN per M on first use: a later
    change of GAL_DTN in the same process raises (gal_core residual and gal_jac Jacobian both resolve
    through here with dtn=None, so they cannot silently mismatch).  Logged once per (M, mode) to stderr."""
    M = int(M)
    if dtn not in (None, "auto"):
        if dtn not in ("symbol", "exact"):
            raise ValueError("dtn must be 'symbol', 'exact' or 'auto'")
        mode, src = dtn, "explicit"
    else:
        env = os.environ.get("GAL_DTN", "auto").strip().lower() or "auto"
        if env not in ("symbol", "exact", "auto"):
            raise ValueError("GAL_DTN must be 'symbol', 'exact' or 'auto' (got %r)" % env)
        if M in _DTN_FROZEN:
            mode, src, env0 = _DTN_FROZEN[M]
            if env != env0:
                raise RuntimeError("gal_bc: GAL_DTN changed from %r to %r after row B was fixed to %r at M=%d "
                                   "(residual/Jacobian would mismatch)" % (env0, env, mode, M))
        else:
            if env == "auto":
                mode, src = ("exact" if M >= DTN_EXACT_MIN else "symbol"), "auto"
            else:
                mode, src = env, "GAL_DTN"
            _DTN_FROZEN[M] = (mode, src, env)
    if (M, mode, src) not in _DTN_LOGGED:
        _DTN_LOGGED.add((M, mode, src))
        note = ""
        if mode == "exact" and M < DTN_EXACT_MIN:
            note = "  WARNING: M < %d, exact DtN is rank-starved (trace unresolved)" % DTN_EXACT_MIN
        if mode == "symbol" and M >= DTN_EXACT_MIN:
            note = "  WARNING: symbol row B has the O(1/R) remainder (3.9e-4 at k=0)"
        print("[gal_bc] row-B DtN = %s (%s; M=%d, threshold %d)%s" % (mode, src, M, DTN_EXACT_MIN, note),
              file=sys.stderr, flush=True)
    return (mode, src) if _src else mode


# ------------------------------------------------------------------ k = 0 exact DtN switch (v67b, doc 313)
K0_BUILD_MAX = 32
_K0_FROZEN = []


def k0_dtn_mode():
    """GAL_DTN_K0 = 'off' (default: k = 0 row B follows resolve_dtn) | 'arb' (exact k = 0 table, doc 313).
    Frozen on first use per process (residual, Jacobian, PC and DNS all construct Closures through here)."""
    v = os.environ.get("GAL_DTN_K0", "off").strip().lower() or "off"
    if v not in ("off", "arb"):
        raise ValueError("GAL_DTN_K0 must be 'off' or 'arb' (got %r)" % v)
    if not _K0_FROZEN:
        _K0_FROZEN.append(v)
        if v == "arb":
            print("[gal_bc] row-B DtN at k = 0 = exact arb table (GAL_DTN_K0=arb, doc 313)", file=sys.stderr, flush=True)
    elif _K0_FROZEN[0] != v:
        raise RuntimeError("gal_bc: GAL_DTN_K0 changed from %r to %r within the process" % (_K0_FROZEN[0], v))
    return v


_KNZ_FROZEN = []


def knz_dtn_mode():
    """GAL_DTN_KNZ = 'off' (default: k != 0 row B follows resolve_dtn) | 'arb' (exact k != 0 tables at the frozen anchor
    Omega* = GAL_DTN_KNZ_OMEGA, first-order Taylor in Omega with the arb dX/dOmega table; doc 326).  Frozen per process."""
    v = os.environ.get("GAL_DTN_KNZ", "off").strip().lower() or "off"
    if v not in ("off", "arb"):
        raise ValueError("GAL_DTN_KNZ must be 'off' or 'arb' (got %r)" % v)
    if not _KNZ_FROZEN:
        _KNZ_FROZEN.append(v)
        if v == "arb":
            print("[gal_bc] row-B DtN at k != 0 = exact arb tables at Omega* = %r (GAL_DTN_KNZ=arb, doc 326)" % knz_omega(),
                  file=sys.stderr, flush=True)
    elif _KNZ_FROZEN[0] != v:
        raise RuntimeError("gal_bc: GAL_DTN_KNZ changed from %r to %r within the process" % (_KNZ_FROZEN[0], v))
    return v


def knz_omega():
    """the frozen table anchor Omega* (env GAL_DTN_KNZ_OMEGA, a float literal; float.hex accepted).  Required in arb mode."""
    v = os.environ.get("GAL_DTN_KNZ_OMEGA", "").strip()
    if not v:
        raise RuntimeError("GAL_DTN_KNZ=arb needs GAL_DTN_KNZ_OMEGA (the Omega* the k != 0 tables were built at)")
    return float.fromhex(v) if v.lower().startswith(("0x", "-0x")) else float(v)


def check_meta_convention(meta, who="consumer"):
    """v69 (326; owed since 309 sec.1.4 / 313 / 317 S3): refuse a checkpoint whose recorded row conventions differ from this
    process's.  Checks bc_m0, dtn_k0, dtn_knz (+ the k != 0 anchor Omega*).  A key missing from meta is a WARNING (old ckpt)."""
    cur = dict(bc_m0=m0_edge(), dtn_k0=k0_dtn_mode(), dtn_knz=knz_dtn_mode())
    bad, miss = [], []
    for kk, v in cur.items():
        if kk not in meta:
            miss.append(kk)
        elif str(meta[kk]) != v:
            bad.append("%s: ckpt %s vs process %s" % (kk, meta[kk], v))
    if cur["dtn_knz"] == "arb" and meta.get("dtn_knz") == "arb":
        if float(meta.get("dtn_knz_omega", float("nan"))) != knz_omega():
            bad.append("dtn_knz_omega: ckpt %r vs process %r" % (meta.get("dtn_knz_omega"), knz_omega()))
    if bad:
        raise RuntimeError("%s: checkpoint row convention != process env (%s); set the env to match the checkpoint" % (who, "; ".join(bad)))
    if miss:
        print("[gal_bc] WARNING (%s): checkpoint meta lacks %s; convention NOT verifiable from the npz" % (who, ",".join(miss)),
              file=sys.stderr, flush=True)
    return cur


# ------------------------------------------------------------------ disk cache (v23)
CACHE_DIR = os.environ.get("GAL_DTN_CACHE", os.path.join(HERE, "_dtncache"))
_CACHE_VER = 1
DTN_GRID = float(os.environ.get("GAL_DTN_OMEGA_GRID", "1e-3"))   # anchor grid of the exact-DtN Omega evaluation
DTN_TAU = float(os.environ.get("GAL_DTN_TAU", "1e-6"))           # visible columns S_i >= tau S_0 carry the Omega-variation


def _cache_path(tag, **kw):
    s = "_".join("%s%s" % (k, repr(float(v)) if isinstance(v, float) else v) for k, v in sorted(kw.items()))
    return os.path.join(CACHE_DIR, "%s_v%d_%s.npz" % (tag, _CACHE_VER, s))


def _cache_load(fn, keys):
    try:
        with np.load(fn) as z:
            return {k: z[k] for k in keys}
    except Exception:
        return None


def _cache_save(fn, **arrs):
    """atomic (tmp + rename): safe with concurrent writers; failures are non-fatal (cache is an optimisation)."""
    try:
        os.makedirs(os.path.dirname(fn), exist_ok=True)
        tmp = "%s.%d.tmp.npz" % (fn[:-4], os.getpid())
        np.savez(tmp, **arrs)
        os.replace(tmp, fn)
    except Exception as e:
        print("[gal_bc] cache write failed (%s): %s" % (fn, e), file=sys.stderr)


class _ExactBasis:
    """Omega- and k-free part of the exact DtN for (M, R, Re, rcond):  A = [I^_{|m-n|}(lam R)],
    truncated SVD A^+ = V_r S_r^-1 U_r^T, BVs = Bm V_r S_r^-1.  Disk-cached (.npz, CACHE_DIR).
    factor(k, Omega) = BVs + A (g * V_r) / S_r  (N, r) (incremental from an anchor, see factor), memoised
    (bounded) per (k, Omega); X = factor @ U_r^T."""
    _MEM = {}
    MEMO_MAX = 160

    @classmethod
    def get(cls, M, R, Re, rcond):
        key = (int(M), float(R), float(Re), float(rcond))
        if key not in cls._MEM:
            cls._MEM[key] = cls(*key)
        return cls._MEM[key]

    def __init__(self, M, R, Re, rcond):
        self.M, self.R, self.Re, self.rcond = M, R, Re, rcond
        self.lam = Re / 4.0
        N = 2 * M + 1
        n = np.arange(-M, M + 1)
        fn = _cache_path("dtnX", M=M, R=R, Re=Re, rc=rcond)
        d = _cache_load(fn, ("Ih", "Ur", "S", "Vr", "BVs"))
        if d is None or d["Ur"].shape[0] != N:
            Ih = _ive_table(self.lam * R, 2 * M + 2)
            A = Ih[np.abs(n[:, None] - n[None, :])]
            U, S, Vh = np.linalg.svd(A)
            r = int((S > rcond * S[0]).sum())
            Ur, S, Vr = U[:, :r].copy(), S[:r].copy(), Vh[:r].T.copy()
            Bm = self.lam * (Ih[np.abs(n[:, None] - n[None, :] - 1)] + Ih[np.abs(n[:, None] - n[None, :] + 1)]) / 2
            BVs = (Bm @ Vr) / S
            d = dict(Ih=Ih, Ur=Ur, S=S, Vr=Vr, BVs=BVs)
            _cache_save(fn, **d)
        self.Ih, self.Ur, self.S, self.Vr, self.BVs = d["Ih"], d["Ur"], d["S"], d["Vr"], d["BVs"]
        self.A = self.Ih[np.abs(n[:, None] - n[None, :])]
        self.r = len(self.S)
        self.absn = np.abs(n)
        self.VrS = self.Vr / self.S
        self.VrS_vis = self.VrS * (self.S >= DTN_TAU * self.S[0])
        self._memo = {}

    def logderiv(self, k, Omega):
        """g_n = mu K'_n(mu R)/K_n(mu R), dg_n/dOmega, n = 0..M (mu = mu_of(lam, i k Omega)).
        k < 0 is the complex conjugate of -k (mu(-k) = conj mu(k))."""
        if k < 0:
            g, dg = self.logderiv(-k, Omega)
            return g.conj(), dg.conj()
        lam, R = self.lam, self.R
        mu = mu_of(lam, 1j * k * Omega)
        z = complex(mu * R)
        Kh, Khp = _kve_table(z, self.M + 1, cache=False)
        rho = Khp[:self.M + 1] / Kh[:self.M + 1]               # K'_n / K_n at z
        nn = np.arange(self.M + 1, dtype=float)
        g = mu * rho
        drho = (1.0 + nn ** 2 / z ** 2) - rho / z - rho ** 2   # Bessel ODE: K''/K = 1 + n^2/z^2 - K'/(zK)
        dmu = 1j * lam * k / mu                                # mu^2 = lam^2 + 2 i lam k Omega
        return g, (rho + mu * R * drho) * dmu

    def _anchor(self, k, Oa):
        """L0 = BVs + A (g(k, Oa) * V_r/S_r): the FULL (all r columns) factor at the anchor Oa (disk-cached,
        key (M, R, Re, rcond, k, Oa))."""
        key = ("anchor", k, Oa)
        if key not in self._memo:
            fn = _cache_path("dtnL0", M=self.M, R=self.R, Re=self.Re, rc=self.rcond, k=k, Oa=Oa)
            d = _cache_load(fn, ("L0", "g0"))
            if d is None or d["L0"].shape != (2 * self.M + 1, self.r):
                g0, _ = self.logderiv(k, Oa)
                d = dict(L0=self.BVs + self.A @ (g0[self.absn][:, None] * self.VrS), g0=g0)
                _cache_save(fn, **d)
            self._trim()
            self._memo[key] = (d["L0"], d["g0"])
        return self._memo[key]

    def _trim(self):
        while len(self._memo) >= self.MEMO_MAX:
            self._memo.pop(next(iter(self._memo)))

    def factor(self, k, Omega, deriv=False):
        """L(k, Omega) (N, r), X = L U_r^T.  Evaluated from the grid anchor Oa = dtn_anchor(Omega):
            L = L0(k, Oa) + A ((g(Omega) - g(Oa)) * V_r/S_r * [S >= tau S_0]),   dL/dOmega = A (g' * same).
        Why (measured, M = 384): V_r/S_r reaches 1/S_min ~ 3e14, so any float product A (g * V_r/S_r) carries
        ~5e-3 absolute noise in X along the weak (upstream, near-null) trace directions, RE-ROLLED at every
        Omega (X(Omega + 1e-12) - X(Omega) ~ 5e-3; an FD of X in Omega is pure noise).  The Omega-variation is
        therefore applied only on the visible columns S_i >= tau S_0 (tau = DTN_TAU = 1e-6: FD-consistent to
        ~3e-5), the weak columns are held at the anchor.  Cost on exact exterior traces: ~3e-8 per 0.04 of
        |Omega - Oa|, i.e. <~ 4e-10 at the default grid 1e-3 (|Omega - Oa| <= 5e-4).  The map is a
        deterministic, history-free function of Omega (same in every process), smooth inside each grid cell
        and exactly X_full(Oa) at grid points.  k = 0 is Omega-free; k < 0 is the complex conjugate of -k."""
        if k < 0:
            out = self.factor(-k, Omega, deriv)
            return tuple(o.conj() for o in out) if deriv else out.conj()
        if k == 0:
            L0, _ = self._anchor(0, 0.0)
            return (L0, np.zeros_like(L0)) if deriv else L0
        Oa = dtn_anchor(Omega)
        key = (k, Omega, Oa)
        if key not in self._memo:
            L0, g0 = self._anchor(k, Oa)
            g, dg = self.logderiv(k, Omega)
            L = L0 if Omega == Oa else L0 + self.A @ ((g - g0)[self.absn][:, None] * self.VrS_vis)
            self._trim()
            self._memo[key] = (L, dg)
        L, dg = self._memo[key]
        if not deriv:
            return L
        return L, self.A @ (dg[self.absn][:, None] * self.VrS_vis)


_FROZEN_ANCHOR = [float(os.environ["GAL_DTN_ANCHOR"]) if os.environ.get("GAL_DTN_ANCHOR") else None]


def set_dtn_anchor(Oa):
    """Freeze (float) or unfreeze (None) the exact-DtN Omega anchor for this process (env GAL_DTN_ANCHOR at
    import).  Frozen: X(k, Omega) = L0(Oa) + visible-column correction for EVERY Omega -> the residual is a
    smooth function of Omega (no grid-cell jumps).  gal_newton freezes it for the final solve and records it
    in checkpoint meta['dtn_anchor']; gal_checks / defect_dd / the certificate must use the same value."""
    _FROZEN_ANCHOR[0] = None if Oa is None else float(Oa)
    return _FROZEN_ANCHOR[0]


def get_dtn_anchor():
    return _FROZEN_ANCHOR[0]


def dtn_anchor(Omega):
    """grid anchor of the exact-DtN evaluation: DTN_GRID * round(Omega / DTN_GRID), or the frozen anchor."""
    if _FROZEN_ANCHOR[0] is not None:
        return _FROZEN_ANCHOR[0]
    return float(np.round(float(Omega) / DTN_GRID)) * DTN_GRID


_BT = {}


def _ive_table(x, jmax, dps=40):
    """I_j(x) e^{-x}, j = 0..jmax, x > 0: mpmath Miller backward recurrence, normalised by
    I^_0 + 2 sum_{j>=1} I^_j = 1 (Jacobi-Anger at th = 0)."""
    key = ("I", float(x), int(jmax))
    if key not in _BT:
        import mpmath as mp
        with mp.workdps(dps):
            X = mp.mpf(x)
            top = int(jmax + 60 + 2 * np.sqrt(x * (dps * 2.303 + 10)))
            a, b, v = mp.mpf(0), mp.mpf(10) ** (-dps), [None] * (top + 1)
            v[top] = b
            for j in range(top, 0, -1):          # I_{j-1} = I_{j+1} + (2j/x) I_j
                a, b = b, a + 2 * j / X * b
                v[j - 1] = b                     # mpmath exponents are unbounded: no rescaling needed
            s = v[0] + 2 * mp.fsum(v[1:])
            _BT[key] = np.array([float(t / s) for t in v[:jmax + 1]])
    return _BT[key]


def _kve_table(z, nmax, dps=40, cache=True):
    """K_n(z) e^{z} and K_n'(z) e^{z}, n = 0..nmax (Re z > 0): mpmath K_0, K_1, forward recurrence (stable).
    cache=False: not memoised in _BT (Omega changes every Newton step; _ExactBasis memoises its own factor)."""
    key = ("K", complex(z), int(nmax))
    if key not in _BT:
        import mpmath as mp
        with mp.workdps(dps):
            Z = mp.mpc(z.real, z.imag)
            e = mp.exp(Z)
            v = [mp.besselk(0, Z) * e, mp.besselk(1, Z) * e]
            for n in range(1, nmax + 1):
                v.append(v[n - 1] + 2 * n / Z * v[n])
            d = [-v[1]] + [-(v[n - 1] + v[n + 1]) / 2 for n in range(1, nmax + 1)]
            out = (np.array([complex(t) for t in v[:nmax + 1]]), np.array([complex(t) for t in d]))
        if not cache:
            return out
        _BT[key] = out
    return _BT[key]


def _range_svd(A, rcond, p0=64, seed=0):
    """SVD of A restricted to its numerical range (randomised range finder, doubled until >= 16
    singular values fall below rcond, or full): returns U (N, p), S (p,), Vh (p, N)."""
    N = A.shape[1]
    rng = np.random.default_rng(seed)
    p = min(p0, N)
    while True:
        Q, _ = np.linalg.qr(A @ rng.standard_normal((N, p)))
        U, S, Vh = np.linalg.svd(Q.conj().T @ A, full_matrices=False)
        if p >= N or (S > rcond * S[0]).sum() <= p - 16:
            return Q @ U, S, Vh
        p = min(2 * p, N)


# --- hook used by gal_core.Core.residual -------------------------------------------------------------
_CLOSURES = {}


def closure_for(M, R=100.0, Re=RE, dtn=None):
    Re = float("%.12g" % float(Re))        # 2/(2/52.5) = 52.49999999999999 -> 52.5 (one Closure / cache file)
    key = (M, R, Re, resolve_dtn(M, dtn))
    if key not in _CLOSURES:
        _CLOSURES[key] = Closure(M, R, Re, dtn=dtn)
    return _CLOSURES[key]


def boundary_rows_dOmega(core, c, Omega):
    """d/dOmega of boundary_rows at fixed c (trace rows only; all other entries 0), residual-array layout.
    Row A is Omega-free (D = drag(c)); row B via Closure.rows_from_omega_dOmega (exact mode: analytic).
    Offered to gal_jac for its dR/dOmega column (it currently uses a central difference of the hook)."""
    b, K, M = core.basis, core.K, core.M
    cl = closure_for(M, b.nodes[-1], 2.0 / getattr(core, "nu", NU))
    T = trace_coeffs(b, c, b.nodes[-1]) + _lift_trace(K, M)
    T0 = _base_trace(b.nodes[-1], M)
    out = np.zeros((2 * K + 1, 2 * M + 1, b.n), complex)
    ti = b.trace_idx
    for kk in range(-K, K + 1):
        Tk = T[K + kk].T.copy()
        if kk == 0:
            Tk = Tk + T0
        om, _ = omega_from_psi(Tk, cl.R, M)
        out[K + kk, :, ti[1]] = cl.rows_from_omega_dOmega(kk, float(Omega), om)
    if m0_edge() == "0F":                        # v62: m = 0 swirl row R psi_0'(R) is Omega-free
        out[:, M, ti[1]] = 0.0
    return out


def _enr_slice(basis):
    """ENRICH_SPEC sec.2/P7: enrichment slot slice (None when off / legacy basis)."""
    if int(getattr(basis, "n_enr", 0) or 0) == 0:
        return None
    return getattr(basis, "enr_slice", slice(basis.n_poly, basis.n))


def _node_row(basis, r0, d, k=None, tol=1e-12):
    """eval row at a NODE radius; enrichment columns asserted ~0 (bubbles vanish C^2 at nodes; d=3 at the
    trace/edge node also 0 since the edge element is never enriched) and then set EXACTLY 0."""
    es = _enr_slice(basis)
    r = np.array([float(r0)])
    if es is None:
        return basis.eval(r, d)[0]
    row = np.array(basis.eval(r, d, k=k)[0], complex)
    scale = max(1.0, float(np.max(np.abs(row[:es.start]))) if es.start else 1.0)
    big = float(np.max(np.abs(row[es]))) if row[es].size else 0.0
    assert big <= tol * scale, "gal_bc: enrichment column nonzero at node r=%g d=%d k=%s (%.3e)" % (r0, d, k, big)
    row[es] = 0.0
    return row


def _lift_trace(K, M):
    """442: wake-lift derivatives 0..3 at r = R, shape (2K+1, 2M+1, 4) (0 when GAL_WAKELIFT is unset)."""
    import gal_core as _gc
    L = _gc._lift()
    if L is None:
        return 0.0
    from gal_fourier import resize
    PT = np.asarray(L["PT"])                     # (4, 2KL+1, 2ML+1)
    return np.stack([resize(PT[d], K, M) for d in range(4)], axis=-1)


def trace_coeffs(basis, c, r0):
    """(2K+1, 2M+1, 4) perturbation derivatives 0..3 at radius r0.  Enriched basis: per-k rows, enrichment
    columns exactly 0 (asserted) -> identical to the poly-only trace (ENRICH_SPEC P7)."""
    if _enr_slice(basis) is None:
        E = np.stack([basis.eval(np.array([float(r0)]), d)[0] for d in range(4)], 0)  # (4, n)
        return np.einsum("kmj,dj->kmd", c, E)
    K = (c.shape[0] - 1) // 2
    out = np.zeros(c.shape[:2] + (4,), complex)
    for kk in range(-K, K + 1):
        E = np.stack([_node_row(basis, r0, d, k=kk) for d in range(4)], 0)
        out[K + kk] = c[K + kk] @ E.T
    return out


def assert_border_enr_zero(U, basis):
    """P7 acceptance 10: enrichment columns of border rows/vectors are exactly 0."""
    es = _enr_slice(basis)
    if es is not None:
        assert not np.any(np.asarray(U)[..., es]), "gal_bc: border row has nonzero enrichment column"


def drag_functional(basis, c, nu=NU, total=True):
    """k-resolved (F_x, F_y) = nu oint (om_r - om)(sin, -cos) dth at r = 1 (om_r - om = -psi_rrr).
    Returns arrays over k (length 2K+1) of complex harmonic coefficients.  C_d = D = Re F_x[k=0]."""
    K = (c.shape[0] - 1) // 2
    M = (c.shape[1] - 1) // 2
    p3 = trace_coeffs(basis, c, basis.nodes[0])[..., 3]
    if total:
        p3 = p3.copy()
        p3[K] += _base_trace(basis.nodes[0], M)[3]
    f1, fm1 = p3[:, M + 1], p3[:, M - 1]            # coefficient of -(om_r - om) = psi_rrr
    # oint g sin = i pi (g_1 - g_-1);  oint g cos = pi (g_1 + g_-1);  g = -psi_rrr
    Fx = -nu * 1j * np.pi * (f1 - fm1)
    Fy = nu * np.pi * (f1 + fm1)
    return Fx, Fy


def drag_parts(basis, c, nu=NU):
    """time-mean (pressure, shear) split of C_d: pressure = nu oint om_r sin, shear = -nu oint om sin."""
    K = (c.shape[0] - 1) // 2
    M = (c.shape[1] - 1) // 2
    T = trace_coeffs(basis, c, basis.nodes[0])[K].T + _base_trace(basis.nodes[0], M)
    om, omr = omega_from_psi(T, basis.nodes[0], M)
    I = lambda g: np.real(1j * np.pi * (g[M + 1] - g[M - 1]))
    return nu * I(omr), -nu * I(om)


# =============================================================== ZONE (ZONE_SPEC sec.5, P7)
def assert_trace_active(core):
    """Zone mode: the trace/lift dofs at R are outer-zone and active for EVERY |m| <= M_out (act[:, trace_idx]),
    and the closure works on the M_out band (core.M == zone M_out).  No-op when core.zone is None."""
    z = getattr(core, "zone", None)
    if z is None:
        return
    act = np.asarray(z.act, bool)
    M = core.M
    assert act.shape[0] == 2 * M + 1, "zone act has %d m-rows, closure band M_out=%d needs %d" % (act.shape[0], M, 2 * M + 1)
    ti = np.atleast_1d(np.asarray(core.basis.trace_idx)).ravel()
    bad = [(m - M, int(j)) for j in ti for m in np.nonzero(~act[:, j])[0]]
    assert not bad, "gal_bc zone: trace dofs inactive at (m, j) %s (must be active for all |m| <= M_out)" % bad[:8]


def assert_tables_cover(cl, M_out, K=0):
    """Exact DtN tables in use by Closure cl cover |m| <= M_out: shapes (2M_out+1)^2 for k = 0 (313) and
    |k| = 1..K (326) when those modes are active.  Returns the list of checked files."""
    N = 2 * int(M_out) + 1
    assert cl.M == int(M_out) and cl.N == N, "closure band M=%d != M_out=%d" % (cl.M, M_out)
    out = []
    if cl.k0 == "arb":
        X = cl.k0_table()
        assert X.shape == (N, N), "k=0 table %s does not cover M_out=%d" % (X.shape, M_out)
        out.append(cl.k0_file)
    if cl.knz == "arb":
        for k in range(1, int(K) + 1):
            X, dX = cl.k_table(k)[:2]
            assert X.shape == (N, N) and dX.shape == (N, N), "k=%d table does not cover M_out=%d" % (k, M_out)
            out.append(cl._XK[k][5])
    return out


TBL_EXP = 1.4             # build time ~ M^1.4 (measured 313: M=24 110 s, M=128 1184 s, 2 procs)
TBL_DERIV = 1.6           # k != 0 with --deriv vs a k = 0 build


def table_plan(M, K, R, Re, Os):
    """[(k, file, exists)] for the k = 0..K exact tables at band M."""
    sys.path.insert(0, os.path.join(HERE, "..", "a326"))
    sys.path.insert(0, os.path.join(HERE, "..", "a313"))
    import dtnk_326
    plan = [(0, os.path.join(CACHE_DIR, "dtnK0arb_v1_M%d_R%r_Re%r.npz" % (M, float(R), float(Re))))]
    plan += [(k, os.path.join(CACHE_DIR, dtnk_326.table_name(M, R, Re, k, Os))) for k in range(1, K + 1)]
    return [(k, f, os.path.exists(f)) for k, f in plan]


def table_estimate(M, K, t_meas, M_meas, procs_meas=2, todo=None):
    """core-seconds per table and total for k = 0..K (or only the ks in todo): t(M) = t_meas (M/M_meas)^1.4 * procs_meas,
    x1.6 for k != 0 (--deriv)."""
    t0 = float(t_meas) * procs_meas * (float(M) / M_meas) ** TBL_EXP
    ks = list(range(K + 1)) if todo is None else list(todo)
    per = {k: t0 * (1.0 if k == 0 else TBL_DERIV) for k in ks}
    return per, sum(per.values())


def tables_cli(argv):
    """gal_bc.py tables --M 400 --K 8 --Omega Os [--R 300] [--Re 65] [--procs 14] [--measure-M 200] [--t-meas SEC]
    [--dry].  Prints the time estimate from a measured k = 0 build at --measure-M (timed now, into a scratch
    file, unless --t-meas gives the seconds at 2 procs), then (without --dry) builds every missing k = 0..K table."""
    import argparse, time, tempfile
    ap = argparse.ArgumentParser(prog="gal_bc.py tables")
    ap.add_argument("--M", type=int, required=True)
    ap.add_argument("--K", type=int, required=True)
    ap.add_argument("--Omega", required=True, help="anchor Omega* (float or hex); 'Os' = knz_omega()")
    ap.add_argument("--R", type=float, default=float(os.environ.get("GAL_R", "300")))
    ap.add_argument("--Re", type=float, default=65.0)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--measure-M", type=int, default=200)
    ap.add_argument("--t-meas", type=float, default=None)
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--par-eff", type=float, default=None,
                    help="Fix A2: parallel efficiency of ONE build at --procs (default: report the 0.8..0.5 range)")
    ap.add_argument("--remeasure", action="store_true", help="ignore the cached k=0 measurement")
    a = ap.parse_args(argv)
    Os = knz_omega() if a.Omega == "Os" else (float.fromhex(a.Omega) if a.Omega.lower().lstrip("-").startswith("0x")
                                              else float(a.Omega))
    plan = table_plan(a.M, a.K, a.R, a.Re, Os)
    todo = [k for k, _, ex in plan if not ex]
    import json
    mcache = os.path.join(HERE, "_dtncache", "tables_measure.json")     # Fix A2: cached k=0 measurement
    mkey = "M%d_R%r_Re%r" % (a.measure_M, a.R, a.Re)
    if a.t_meas is None and not a.remeasure:
        try:
            with open(mcache) as fh:
                a.t_meas = float(json.load(fh)[mkey])
            print("[tables] cached k=0 measurement M=%d R=%g: %.1f s (2 procs; %s; --remeasure to redo)"
                  % (a.measure_M, a.R, a.t_meas, mcache), flush=True)
        except (OSError, KeyError, ValueError, TypeError):
            pass
    if a.t_meas is None:
        sys.path.insert(0, os.path.join(HERE, "..", "a313"))
        import dtnk0_313
        t = time.time()
        dtnk0_313.build(a.measure_M, a.R, a.Re, procs=2, verbose=False)
        a.t_meas = time.time() - t
        print("[tables] measured k=0 build M=%d R=%g: %.1f s (2 procs)" % (a.measure_M, a.R, a.t_meas), flush=True)
        try:
            os.makedirs(os.path.dirname(mcache), exist_ok=True)
            try:
                with open(mcache) as fh:
                    mc = json.load(fh)
            except (OSError, ValueError):
                mc = {}
            mc[mkey] = a.t_meas
            with open(mcache + ".tmp", "w") as fh:
                json.dump(mc, fh, indent=1)
            os.replace(mcache + ".tmp", mcache)
        except OSError:
            pass
    per, tot = table_estimate(a.M, a.K, a.t_meas, a.measure_M, 2, todo)
    for k, f, ex in plan:
        print("[tables] k=%d %s %s%s" % (k, "HAVE" if ex else "MISSING", os.path.basename(f),
                                          "" if ex else "  ~%.1f core-h" % (per[k] / 3600)), flush=True)
    # Fix A2: the builds run SEQUENTIALLY, each at --procs: wall = core-s / (procs * eff), eff = strong-scaling
    # efficiency of one build (not 1).  Without --par-eff report the eff 0.8..0.5 range; 'wall' = the pessimistic end.
    P = max(1, a.procs)
    effs = (a.par_eff,) if a.par_eff else (0.8, 0.5)
    walls = [tot / (P * min(1.0, e)) if P > 1 else tot for e in effs]
    wall = max(walls)
    wtxt = ("~%.1f h" % (walls[0] / 3600)) if len(walls) == 1 else ("~%.1f-%.1f h" % (min(walls) / 3600, wall / 3600))
    print("[tables] M=%d K=%d R=%g Re=%g Omega*=%r: %d to build, ~%.1f core-h, %s wall on %d procs "
          "(sequential builds, parallel efficiency %s)"
          % (a.M, a.K, a.R, a.Re, Os, len(todo), tot / 3600, wtxt, a.procs,
             "/".join("%.2g" % e for e in effs)), flush=True)
    if a.dry:
        return dict(per=per, total=tot, wall=wall, todo=todo, plan=plan)
    os.makedirs(CACHE_DIR, exist_ok=True)
    sys.path.insert(0, os.path.join(HERE, "..", "a313"))
    sys.path.insert(0, os.path.join(HERE, "..", "a326"))
    import dtnk0_313, dtnk_326
    for k, f, ex in plan:
        if ex:
            continue
        if k == 0:
            Xm, Xr, meta, _ = dtnk0_313.build(a.M, a.R, a.Re, procs=a.procs, verbose=False)
            dtnk0_313.save(f, Xm, Xr, meta)
        else:
            out, meta, _ = dtnk_326.build(a.M, a.R, k, Os, a.Re, procs=a.procs, deriv=True, verbose=False)
            dtnk_326.save(f, out, meta)
        print("[tables] wrote", f, flush=True)
    return dict(per=per, total=tot, wall=wall, todo=todo, plan=plan)


_GFILE = None
if os.environ.get('GAL_BC_G'):   # 419: inhomogeneous outer rows, A(T) = gA, B(T) = gB (exterior-defect correction)
    _gz = np.load(os.environ['GAL_BC_G']); _GFILE = dict(gA=_gz['gA'], gB=_gz['gB'], K=int(_gz['K']), M=int(_gz['M']))


def boundary_rows(core, c, Rres, Omega=None):
    """gal_core hook: replace the trace-dof rows for all k:
      q = 0 (psi trace):  row A for m != 0.  At m = 0 the q = 0 dof is the free FLUX dof psi_0(100)
                          (BASIS_SPEC sec.2.2/3, 72 P3): its Galerkin (Stokes-pairing) row is left
                          untouched and row A is NOT imposed there (it would pin the exterior m = 0 swirl).
      q = 1 (psi_r trace): row B for m != 0; at m = 0 the single swirl row = R psi_0'(R) = 0 (GAL_BC_M0=0F,
                          v62-v66) or row B (GAL_BC_M0=DTN, default since v67 / doc 309).
    D eliminated by the drag row (k = 0 bordered by drag).  Omega MUST come from the core: the explicit
    argument, else core.Omega_current (set by gal_core.Core.residual to the unknown Omega).  No default."""
    b, K, M = core.basis, core.K, core.M
    Om = Omega if Omega is not None else getattr(core, "Omega_current", None)
    if Om is None:
        raise ValueError("gal_bc.boundary_rows: Omega not given and core.Omega_current unset "
                         "(row B depends on k*Omega; no silent default)")
    Om = float(Om)
    Re = 2.0 / getattr(core, "nu", NU)
    cl = closure_for(M, b.nodes[-1], Re)
    T = trace_coeffs(b, c, b.nodes[-1]) + _lift_trace(K, M)   # (2K+1, 2M+1, 4); 442: + lift trace
    D = float(np.real(drag_functional(b, c, 2.0 / Re)[0][K]))
    ti = b.trace_idx
    if _enr_slice(b) is not None:                             # trace dofs are poly dofs (ENRICH_SPEC P7)
        assert np.all(np.asarray(ti) < b.n_poly)
    if getattr(core, "zone", None) is not None:               # ZONE_SPEC sec.5 (P7): never taken when zone off
        assert_trace_active(core)
    T0 = _base_trace(b.nodes[-1], M)
    nz = np.arange(2 * M + 1) != M                            # m != 0
    for kk in range(-K, K + 1):
        Tk = T[K + kk].T.copy()
        if kk == 0:
            Tk = Tk + T0
        A, Bw = cl.rows(kk, Om, Tk, D)
        if _GFILE is not None and abs(kk) <= _GFILE['K']:
            A = A - _GFILE['gA'][_GFILE['K'] + kk][_GFILE['M'] - M:_GFILE['M'] + M + 1]
            Bw = Bw - _GFILE['gB'][_GFILE['K'] + kk][_GFILE['M'] - M:_GFILE['M'] + M + 1]
        Rres[K + kk, nz, ti[0]] = A[nz]                       # m = 0 flux row: never written
        Rres[K + kk, :, ti[1]] = Bw
    return Rres


def drag(x, size):
    """gal_newton hook: C_d = time-mean F_x (uses gal_core's unpack)."""
    import gal_core
    C = gal_core._core_for(size)
    c, Om = gal_core.unpack_x(x, size)
    return float(np.real(drag_functional(C.basis, c, C.nu)[0][C.K]))


def strouhal(Omega):
    return Omega / np.pi


# =============================================================== 3. border / Lemma B
def bordered_k0(core, eps=1.0):
    """k = 0 drag bordering (70 sec.3): U_D = d(rows)/dD (only row A at k = 0: -R ssrc),
    V_D = drag row on the k = 0 coefficient vector (linear functional, via finite application)."""
    b, M = core.basis, core.M
    cl = closure_for(M, b.nodes[-1], 2.0 / core.nu)
    n = b.n
    U = np.zeros((2 * M + 1, n), complex)
    U[:, b.trace_idx[0]] = -cl.R * cl.ssrc
    E3 = _node_row(b, b.nodes[0], 3, k=0)
    V = np.zeros((2 * M + 1, n), complex)       # D = sum V * c[k=0]  (perturbation part)
    V[M + 1] = -core.nu * 1j * np.pi * E3
    V[M - 1] = core.nu * 1j * np.pi * E3
    assert_border_enr_zero(U, b)
    assert_border_enr_zero(V, b)
    return U, V


def drag_loop_gain(L0_solve, U_D, V_D):
    """s_D = 1 - V_D L0^{-1} U_D (Schur complement of the k = 0 drag border, C-pivot 1).
    L0_solve(v) solves the k = 0 field block WITHOUT the D-elimination.  |s_D| small = the 70 sec.3 risk."""
    w = L0_solve(U_D.ravel())
    return 1.0 - np.vdot(np.conj(V_D.ravel()), w)


def phase_row(c, ref, K):
    """Im <ref_1, c_1> (k = 1, 70 sec.1); recommended ref = phase_ref(c_ref) (Riesz dual of d_tau c_ref)."""
    return float(np.imag(np.vdot(ref[K + 1], c[K + 1])))


def phase_ref(c_ref):
    K = (c_ref.shape[0] - 1) // 2
    t = c_ref * (1j * np.arange(-K, K + 1))[:, None, None]
    return t / max(np.vdot(t, t).real, 1e-300)


def sm_fill(P_apply, u, phi):
    """Exact Sherman-Morrison kernel fill (REFEREE 68-70): given P ~ A^{-1}, return
    Phat_apply ~ (A + u phi^T)^{-1} = P - P u (phi^T P)/(1 + phi^T P u), and the scalar 1 + phi^T P u."""
    Pu = P_apply(u)
    s = 1.0 + phi @ Pu
    if abs(s) < 1e-14:
        raise ZeroDivisionError("Sherman-Morrison scalar 1 + phi.Pu = %.3e" % abs(s))
    return (lambda b: (lambda Pb: Pb - Pu * (phi @ Pb) / s)(P_apply(b))), s


def lemma_B_inverse(Phat_apply, U, V, C, iOm, iphi):
    """cal_A(P) of 70 Lemma B (sign-corrected per REFEREE 68-70).  U (N, nb) columns, V (nb, N) rows,
    C (nb, nb) with C e_Om = 0 and e_phi^T C = 0.  Returns apply(yf, yb) -> (xf, xb) and S^."""
    assert np.allclose(C[:, iOm], 0) and np.allclose(C[iphi, :], 0), "Lemma B needs C e_Om = 0, e_phi^T C = 0"
    W = np.column_stack([Phat_apply(U[:, i]) for i in range(U.shape[1])])
    S = C - V @ W
    Si = np.linalg.inv(S)
    E = np.zeros_like(C, dtype=float)
    E[iOm, iphi] = 1.0

    def apply_M(yf, yb):   # M^{-1} = Mhat^{-1} Erow,  Erow (yf, yb) = (yf + u yb_phi, yb)
        yf2 = yf + U[:, iOm] * yb[iphi]
        Py = Phat_apply(yf2)
        xb = -Si @ (V @ Py) + Si @ yb
        xf = Py + W @ (Si @ (V @ Py)) - W @ (Si @ yb)
        return xf, xb

    return apply_M, S


# =============================================================== CLI (seed conversion for run_gal.sh)
def seed_to_x(seed_npz, size, out):
    """seed npz with key c (2K'+1, 2M'+1, n') [+ Omega] -> gal_newton checkpoint {x, meta.size} at `size`
    (Fourier resize; radial basis must match elems/p of `size`)."""
    import json, gal_core, gal_fourier as gf
    d = np.load(seed_npz, allow_pickle=True)
    if "x" in d.files:
        np.savez(out, x=d["x"], meta=d["meta"] if "meta" in d.files else json.dumps({"size": __import__("gal_newton").parse_size(size)}))
        return
    C = gal_core._core_for(size)
    c = d["c"]
    if c.shape[2] != C.n:
        raise SystemExit("seed radial dim %d != basis n %d (use --E/--p matching size %s)" % (c.shape[2], C.n, size))
    c = gf.make_real(gf.resize(c, C.K, C.M))
    if "Omega" not in d.files:
        raise SystemExit("seed %s has no Omega (no silent 0.44 default)" % seed_npz)
    Om = float(d["Omega"])
    import gal_newton
    np.savez(out, x=gal_core.pack_x(c * (gal_core._core_for(size).zone.act[None] if gal_core._core_for(size).zone is not None else 1), Om, size), meta=json.dumps({"size": gal_newton.parse_size(size), "it": 0}))


def mr_study(Ms=(128, 256, 512, 1024, 2048), Rs=(25.0, 50.0, 100.0, 200.0), ks=(0, 1), Omega=0.44):
    """REFEREE v21 demand: symbol row-B relative residual on exact Oseen exteriors e^{lam x}K_m(mu r)e^{im th}
    (m in {0,1,4}) vs M and R.  Prints a table; returns {(R, M, k): rel}."""
    from scipy.special import kve
    out = {}
    for R in Rs:
        for M in Ms:
            cl = Closure(M, R=R, wake_source=False)
            for k in ks:
                mu = mu_of(cl.lam, 1j * k * Omega)
                z, worst = mu * R, 0.0
                q2, tsin, rs, Rm, _ = cl.symbol(k, Omega)
                for m in (0, 1, 4):
                    E = np.exp(-2 * cl.lam * R * np.sin(cl.th / 2) ** 2 + 1j * m * cl.th)
                    om = E * kve(m, z)
                    omr = om * cl.lam * np.cos(cl.th) + E * mu * (-(kve(m - 1, z) + kve(m + 1, z)) / 2)
                    g = cl.to_ring(cl.rows_from_omega(k, Omega, cl.from_ring(om), cl.from_ring(omr)))
                    worst = max(worst, np.abs(g).max() / np.abs(rs * R * omr).max())
                out[(R, M, k)] = worst
            print("R=%6.1f M=%5d  " % (R, M) + "  ".join("k=%d %.2e" % (k, out[(R, M, k)]) for k in ks), flush=True)
    return out


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "tables":
        tables_cli(sys.argv[2:])
        sys.exit(0)
    if len(sys.argv) == 2 and sys.argv[1] == "mrstudy":
        mr_study()
        sys.exit(0)
    if len(sys.argv) == 5 and sys.argv[1] == "seed2x":
        seed_to_x(sys.argv[2], sys.argv[3], sys.argv[4])
        print("[gal_bc] seed -> %s" % sys.argv[4])
    else:
        print("usage: gal_bc.py seed2x SEED.npz SIZE OUT.npz | gal_bc.py mrstudy | gal_bc.py tables --M M --K K --Omega Os [--dry]")
        sys.exit(2)
