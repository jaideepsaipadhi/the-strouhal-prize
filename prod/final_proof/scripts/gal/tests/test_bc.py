"""tests for gal_bc.py  (python3 scripts/gal/tests/test_bc.py ; ~10-30 s)"""
import os, sys, time
import numpy as np
from scipy.special import kve, ive

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import gal_bc as B
from gal_basis import RadialBasis, uniform_geometric

OK = []


def check(name, cond, info=""):
    print(("PASS " if cond else "FAIL ") + name + ("  " + info if info else ""))
    OK.append(bool(cond))


def t_base():
    f = B.psi_base_radial
    check("base no-slip f(1)=f'(1)=0", abs(f(1.0)) < 1e-15 and abs(f(1.0, 1)) < 1e-15)
    r, h = 3.7, 1e-4
    err = max(abs((f(r + h, d) - f(r - h, d)) / (2 * h) - f(r, d + 1)) for d in range(4))
    check("base derivatives (FD)", err < 1e-6, "%.1e" % err)
    bm = B.base_modes(np.array([2.0]))
    th = 0.3
    val = sum(bm[m][0, 0] * np.exp(1j * m * th) for m in bm).real
    check("base_modes synthesises f sin th", abs(val - B.psi_base(2.0, th)) < 1e-14)


def t_rowA():
    cl = B.Closure(8, wake_source=False)
    R, M = cl.R, cl.M
    worst = 0.0
    for k in (0, 1, 3):
        for m in range(-M, M + 1):
            T = np.zeros((4, cl.N), complex)
            a = abs(m)
            T[0, M + m] = R ** (-a) if a else 1.0          # decaying harmonic (m=0: constant)
            T[1, M + m] = -a * R ** (-a - 1) if a else 0.0
            if k == 0:                                      # + uniform flow r sin th
                T[0] += R * cl.sin_hat
                T[1] += cl.sin_hat
            A, _ = cl.rows(k, 0.44, T, D=0.0)
            worst = max(worst, np.abs(A).max())
    check("row A exact on harmonic exterior + uniform flow", worst < 1e-12, "%.1e" % worst)


def oseen_exact(cl, k, Omega, m):
    """om = e^{lam x} K_m(mu r) e^{im th} and om_r on the closure ring, scaled by e^{-mu R}."""
    lam, R = cl.lam, cl.R
    mu = B.mu_of(lam, 1j * k * Omega)
    th = cl.th
    z = mu * R
    Km = kve(m, z)
    Kp = -(kve(m - 1, z) + kve(m + 1, z)) / 2
    E = np.exp(lam * R * (np.cos(th) - 1.0) + 1j * m * th + lam * R - mu.real * R) * np.exp(-1j * mu.imag * R)
    om = E * Km
    omr = om * lam * np.cos(th) + E * mu * Kp
    return om, omr


def _relB(cl, k, m, Om=0.44):
    om, omr = oseen_exact(cl, k, Om, m)
    A = cl.rows_from_omega(k, Om, cl.from_ring(om), cl.from_ring(omr))
    q2, tsin, rs, Rm, z = cl.symbol(k, Om)
    return np.abs(cl.to_ring(A)).max() / np.abs(rs * cl.R * omr).max()


def t_rowB():
    cl = B.Closure(1024, wake_source=False, dtn="symbol")
    r0 = max(_relB(cl, 0, m) for m in (0, 1, 4))
    rk = max(_relB(cl, k, m) for k in (1, 2) for m in (0, 1, 4))
    # the ring symbol is asymptotic: in the wake centre the effective m^2 ~ z, so the O(m^4/z^3)
    # remainder is O(1/z): relative 3.8e-4 at k = 0, O(1/z^2) at k != 0 (measured, see API.md)
    check("row B on exact Oseen exterior om = e^{lam x}K_m(mu r), k=0", r0 < 6e-4, "rel %.1e" % r0)
    check("row B on exact Oseen exterior, k=1,2", rk < 1e-5, "rel %.1e" % rk)
    c2 = B.Closure(1024, R=200.0, wake_source=False, dtn="symbol")
    ratio = _relB(c2, 0, 1) / _relB(cl, 0, 1)
    check("row B k=0 remainder is O(1/R) (R 100 -> 200 halves it)", 0.4 < ratio < 0.6, "ratio %.3f" % ratio)
    lam, R = cl.lam, cl.R
    th = cl.th
    # discrimination: e^{lam x} I_m (not decaying) -> O(1) residual
    lam, R = cl.lam, cl.R
    th = cl.th
    E = np.exp(lam * R * (np.cos(th) - 1.0) + 1j * th)
    om = E * ive(1, lam * R)
    omr = om * lam * np.cos(th) + E * (lam * (ive(0, lam * R) + ive(2, lam * R)) / 2)
    A = cl.rows_from_omega(0, 0.44, cl.from_ring(om), cl.from_ring(omr))
    q2, tsin, rs, Rm, z = cl.symbol(0, 0.44)
    rel = np.abs(cl.to_ring(A)).max() / np.abs(rs * R * omr).max()
    check("row B rejects the growing solution e^{lam x} I_1", rel > 0.1, "rel %.2f" % rel)


def oseen_exact2(cl, k, Omega, m=None, x0=None):
    """exact exterior solutions on the ring, exponent written as -2 lam R sin^2(th/2) (no cos-1
    cancellation, which alone costs lam R eps ~ 4e-13):  m given: e^{lam x} K_m(mu r) e^{im th};
    x0 given: e^{lam x} K_0(mu |x - x0|) (source inside the cylinder -> all n present, not a Phi column)."""
    lam, R, th = cl.lam, cl.R, cl.th
    mu = B.mu_of(lam, 1j * k * Omega)
    E = np.exp(-2 * lam * R * np.sin(th / 2) ** 2)
    if x0 is None:
        z = mu * R
        E = E * np.exp(1j * m * th)
        om = E * kve(m, z)
        omr = om * lam * np.cos(th) + E * mu * (-(kve(m - 1, z) + kve(m + 1, z)) / 2)
    else:
        X, Y = R * np.cos(th) - x0[0], R * np.sin(th) - x0[1]
        rho = np.hypot(X, Y)
        drho = (x0[0] ** 2 + x0[1] ** 2 - 2 * R * (x0[0] * np.cos(th) + x0[1] * np.sin(th))) / (rho + R)
        E = E * np.exp(-mu * drho)        # rho - R without cancellation
        om = E * kve(0, mu * rho)
        omr = om * lam * np.cos(th) - E * mu * kve(1, mu * rho) * (X * np.cos(th) + Y * np.sin(th)) / rho
    return om, omr


def t_rowB_exact():
    """REFEREE v21: exact Oseen DtN (Jacobi-Anger) -- error <= 1e-12 on exact exterior solutions."""
    cl = B.Closure(384, wake_source=False, dtn="exact")
    worst = {}
    for k in (0, 1, 2):
        X = cl.exact_dtn(k, 0.44)
        e = 0.0
        for src in [dict(m=m) for m in (0, 1, -4, 30)] + [dict(x0=(0.3, 0.2)), dict(x0=(-0.5, 0.0))]:
            om, omr = oseen_exact2(cl, k, 0.44, **src)
            a, b = cl.from_ring(om), cl.from_ring(omr)
            e = max(e, np.abs(b - X @ a).max() / np.abs(b).max())
            if k == 1 and src.get("m") == 1:     # rows_from_omega wiring
                rb = cl.rows_from_omega(k, 0.44, a, b)
                e1 = np.abs(rb - cl.R * (b - X @ a)).max() / (cl.R * np.abs(b).max())
                check("exact row B == R (om_r - X om)  (factored L (Ur^T om) vs dense X)", e1 < 1e-13, "%.1e" % e1)
        worst[k] = e
        # v23 factored form (full real SVD of A): 1.6e-12 at k = 0 (was 4.5e-13 unfactored); float-Ih floor
        check("exact DtN on exact Oseen exteriors (K_m modes + shifted sources), k=%d" % k, e <= 5e-12,
              "rel %.1e  rank %d  |X|max %.2f" % (e, cl.exact_rank, np.abs(X).max()))
    # discrimination: the growing solution e^{lam x} I_1 is rejected
    lam, R, th = cl.lam, cl.R, cl.th
    E = np.exp(-2 * lam * R * np.sin(th / 2) ** 2 + 1j * th)
    om = E * ive(1, lam * R)
    omr = om * lam * np.cos(th) + E * (lam * (ive(0, lam * R) + ive(2, lam * R)) / 2)
    a, b = cl.from_ring(om), cl.from_ring(omr)
    rel = np.abs(b - cl.exact_dtn(0, 0.44) @ a).max() / np.abs(b).max()
    check("exact DtN rejects growing e^{lam x} I_1", rel > 0.1, "rel %.2f" % rel)
    # dense_blocks consistent with rows in exact mode (what gal_jac consumes)
    c8 = B.Closure(16, wake_source=False, dtn="exact")
    T = np.random.default_rng(5).standard_normal((4, c8.N)) + 0j
    Ab, Bb = c8.dense_blocks(1, 0.44)
    e = np.abs(sum(Bb[d] @ T[d] for d in range(4)) - c8.rows(1, 0.44, T)[1]).max()
    check("exact mode: dense_blocks == rows", e < 1e-10 * max(1, np.abs(Bb[0]).max()), "%.1e" % e)
    # the symbol row at the same M for comparison (documents the gap the exact DtN closes)
    cs = B.Closure(384, wake_source=False, dtn="symbol")
    om, omr = oseen_exact2(cs, 0, 0.44, m=1)
    q2, tsin, rs, Rm, z = cs.symbol(0, 0.44)
    rsym = np.abs(cs.to_ring(cs.rows_from_omega(0, 0.44, cs.from_ring(om), cs.from_ring(omr)))).max() \
        / np.abs(rs * cs.R * omr).max()
    check("symbol row B at M=384 k=0 still O(1/R) (so the gap is the symbol, not M)", 1e-4 < rsym < 6e-4,
          "rel %.1e" % rsym)


def t_dtn_mode():
    """v23: auto mode (exact iff M >= 350), GAL_DTN override, explicit override, freeze against mid-run change."""
    old = os.environ.pop("GAL_DTN", None)
    try:
        check("auto: M=64 -> symbol, M=603 -> exact, threshold 350",
              B.resolve_dtn(64) == "symbol" and B.resolve_dtn(603) == "exact" and B.resolve_dtn(349) == "symbol"
              and B.resolve_dtn(350) == "exact" and B.DTN_EXACT_MIN == 350)
        check("explicit dtn overrides auto", B.resolve_dtn(603, "symbol") == "symbol" and B.resolve_dtn(64, "exact") == "exact")
        os.environ["GAL_DTN"] = "symbol"
        ok = B.resolve_dtn(611) == "symbol"
        os.environ["GAL_DTN"] = "exact"
        ok = ok and B.resolve_dtn(71) == "exact"
        check("GAL_DTN overrides auto (both directions)", ok)
        try:
            B.resolve_dtn(64)                       # frozen as auto/symbol above, env now 'exact'
            raised = False
        except RuntimeError:
            raised = True
        check("GAL_DTN changed mid-process -> raises (no silent residual/Jacobian mismatch)", raised)
        os.environ.pop("GAL_DTN")
        c1, c2 = B.closure_for(64), B.closure_for(64, dtn="symbol")
        check("closure_for: default and explicit resolve to the same cached Closure", c1 is c2 and c1.dtn == "symbol")
    finally:
        os.environ.pop("GAL_DTN", None)
        if old is not None:
            os.environ["GAL_DTN"] = old


def t_dtn_omega():
    """v23: exact DtN Omega handling -- grid anchor, exterior accuracy off-anchor, analytic dX/dOmega vs FD,
    k<0 conjugate symmetry, dense_blocks == rows (batched)."""
    cl = B.Closure(384, wake_source=False, dtn="exact")
    Oa = B.dtn_anchor(0.4412)
    check("anchor grid", abs(Oa - 0.441) < 1e-15 and B.DTN_GRID == 1e-3)
    xb = cl.exact_basis()
    L0, g0 = xb._anchor(2, Oa)
    check("X at a grid point == full evaluation (all r columns)", np.abs(cl.exact_factor(2, Oa) - L0).max() == 0)
    worst = 0.0
    for k, Om in ((1, 0.4412), (2, 0.4204), (5, 0.4395)):
        X = cl.exact_dtn(k, Om)
        for src in [dict(m=m) for m in (0, 1, -4, 30)] + [dict(x0=(0.3, 0.2))]:
            om, omr = oseen_exact2(cl, k, Om, **src)
            a, b = cl.from_ring(om), cl.from_ring(omr)
            worst = max(worst, np.abs(b - X @ a).max() / np.abs(b).max())
    check("exact DtN off-anchor (|Om - Oa| <= 5e-4) on exact exteriors", worst < 2e-9, "rel %.1e" % worst)
    e = 0.0
    rng = np.random.default_rng(2)
    om = rng.standard_normal(cl.N) + 1j * rng.standard_normal(cl.N)
    for k, Om in ((1, 0.4412), (3, 0.4386), (-2, 0.4417)):
        h = 1e-6
        z = np.zeros(cl.N, complex)
        fd = (cl.rows_from_omega(k, Om + h, om, z) - cl.rows_from_omega(k, Om - h, om, z)) / (2 * h)
        an = cl.rows_from_omega_dOmega(k, Om, om)
        e = max(e, np.abs(fd - an).max() / np.abs(an).max())
    check("row B: analytic d/dOmega vs FD (random trace, visible-column variation)", e < 3e-4, "rel %.1e" % e)
    check("k<0 row B = conj(k>0) (Hermitian consistency)",
          np.abs(cl.exact_dtn(-3, 0.4386) - cl.exact_dtn(3, 0.4386).conj()).max() == 0)
    T = rng.standard_normal((4, cl.N)) + 0j
    Ab, Bb = cl.dense_blocks(2, 0.4412)
    e = np.abs(sum(Bb[d] @ T[d] for d in range(4)) - cl.rows(2, 0.4412, T)[1]).max() / np.abs(cl.rows(2, 0.4412, T)[1]).max()
    check("exact mode M=384: batched dense_blocks == rows", e < 1e-12, "%.1e" % e)
    cs = B.Closure(32, wake_source=False, dtn="symbol")
    T = rng.standard_normal((4, cs.N)) + 0j
    Ab, Bb = cs.dense_blocks(1, 0.44)
    e = np.abs(sum(Bb[d] @ T[d] for d in range(4)) - cs.rows(1, 0.44, T)[1]).max()
    check("symbol mode: batched dense_blocks == rows", e < 1e-10 * np.abs(Bb[0]).max(), "%.1e" % e)


def t_dtn_cache():
    """v23: disk cache round trip (fresh process state) gives bit-identical X."""
    import tempfile
    old = B.CACHE_DIR
    B.CACHE_DIR = tempfile.mkdtemp(prefix="dtncache_")
    try:
        B._ExactBasis._MEM.clear()
        X1 = B.Closure(360, wake_source=False, dtn="exact").exact_dtn(2, 0.4412)
        nf = len(os.listdir(B.CACHE_DIR))
        B._ExactBasis._MEM.clear()
        t = time.time()
        X2 = B.Closure(360, wake_source=False, dtn="exact").exact_dtn(2, 0.4412)
        dt = time.time() - t
        check("disk cache: files written, reload bit-identical", nf >= 2 and np.array_equal(X1, X2),
              "%d files, warm %.2fs" % (nf, dt))
    finally:
        import shutil
        shutil.rmtree(B.CACHE_DIR, ignore_errors=True)
        B.CACHE_DIR = old
        B._ExactBasis._MEM.clear()


def t_jac_exact():
    """v23 task 4: full Galerkin Jacobian (gal_jac.jac_array) vs central FD of gal_core.residual at M = 352
    (auto -> exact DtN), incl. the trace rows (A, B) and the dOmega column; gal_bc.boundary_rows_dOmega
    (analytic) vs gal_jac's FD column."""
    import gal_jac as gj
    import gal_fourier as gf
    from gal_core import Core
    if os.environ.get("GAL_DTN", "auto") not in ("auto", "exact", ""):
        check("jac exact (skipped: GAL_DTN forces symbol)", True)
        return
    core = Core(RadialBasis(uniform_geometric(2, R=100.0), 6), 1, 352)
    rng = np.random.default_rng(0)
    K, M, n = core.K, core.M, core.n
    dec = np.exp(-0.05 * np.abs(gf.mvec(M)))[None, :, None]
    rnd = lambda: gf.make_real((rng.standard_normal((2 * K + 1, 2 * M + 1, n))
                                + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, n))) * dec * 1e-3)
    c, dc = rnd(), rnd()
    Om = 0.4412
    core.residual(c, Om)
    cl = B.closure_for(M, core.basis.nodes[-1], 2.0 / core.nu)
    check("M=352 core uses the exact DtN (auto)", cl.dtn == "exact")
    ti = core.basis.trace_idx
    J = gj.jac_array(core, c, Om, dc, 0.0)
    h = 1e-3
    fd = (core.residual(c + h * dc, Om) - core.residual(c - h * dc, Om)) / (2 * h)
    rel = lambda a, b: np.abs(a - b).max() / np.abs(b).max()
    check("J dc vs FD, all rows (M=352, exact DtN)", rel(J, fd) < 1e-9, "%.1e" % rel(J, fd))
    check("J dc vs FD, row B (trace dof q=1)", rel(J[:, :, ti[1]], fd[:, :, ti[1]]) < 1e-9,
          "%.1e" % rel(J[:, :, ti[1]], fd[:, :, ti[1]]))
    check("J dc vs FD, row A (trace dof q=0)", rel(J[:, :, ti[0]], fd[:, :, ti[0]]) < 1e-9,
          "%.1e" % rel(J[:, :, ti[0]], fd[:, :, ti[0]]))
    Jo = gj.jac_array(core, c, Om, 0 * dc, 1.0)
    h = 1e-5
    fo = (core.residual(c, Om + h) - core.residual(c, Om - h)) / (2 * h)
    check("J dOmega column vs FD (h=1e-5), all rows", rel(Jo, fo) < 1e-6, "%.1e" % rel(Jo, fo))
    check("J dOmega column vs FD, row B", rel(Jo[:, :, ti[1]], fo[:, :, ti[1]]) < 3e-4,
          "%.1e" % rel(Jo[:, :, ti[1]], fo[:, :, ti[1]]))
    an = B.boundary_rows_dOmega(core, c, Om)
    check("boundary_rows_dOmega (analytic) vs gal_jac dOmega column, row B",
          rel(an[:, :, ti[1]], Jo[:, :, ti[1]]) < 3e-4, "%.1e" % rel(an[:, :, ti[1]], Jo[:, :, ti[1]]))


def small_setup(K=2, M=4, E=6, p=7, seed=1):
    b = RadialBasis(uniform_geometric(E), p)
    rng = np.random.default_rng(seed)
    c = (rng.standard_normal((2 * K + 1, 2 * M + 1, b.n)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, b.n))) * 1e-2
    c = 0.5 * (c + np.conj(c[::-1, ::-1]))                 # real field
    Sc = -((-1.0) ** np.arange(-K, K + 1))[:, None, None] * c[:, ::-1]
    c = 0.5 * (c + Sc)                                      # Fix(S), parity -1
    return b, c


def t_drag():
    b, c = small_setup()
    K, M = 2, 4
    Fx, Fy = B.drag_functional(b, c)
    # direct: nu oint (-psi_rrr) (sin, -cos) at r = 1 on a grid, harmonic k = 0 and k = 1
    th = 2 * np.pi * np.arange(64) / 64
    p3 = B.trace_coeffs(b, c, 1.0)[..., 3]
    p3[K] += B._base_trace(1.0, M)[3]
    g = -np.einsum("km,mt->kt", p3, np.exp(1j * np.outer(np.arange(-M, M + 1), th)))
    Dx = B.NU * g @ np.sin(th) * 2 * np.pi / 64
    Dy = -B.NU * g @ np.cos(th) * 2 * np.pi / 64
    err = max(np.abs(Dx - Fx).max(), np.abs(Dy - Fy).max())
    check("drag/lift functional vs grid quadrature", err < 1e-13, "%.1e" % err)
    Fx0, _ = B.drag_functional(b, np.zeros_like(c))
    check("base-flow drag = 6 pi nu", abs(Fx0[K] - 6 * np.pi * B.NU) < 1e-12, "%.6f" % Fx0[K].real)
    pr, sh = B.drag_parts(b, c)
    check("pressure + shear = C_d", abs(pr + sh - Fx[K].real) < 1e-12)
    check("C_d real, C_l(k=0) = 0 under Fix(S)", abs(Fx[K].imag) < 1e-14 and abs(Fy[K]) < 1e-14)


class _Core:
    def __init__(self, b, K, M):
        self.basis, self.K, self.M, self.nu = b, K, M, B.NU
        self.Omega_current = 0.44


def t_hook():
    K, M = 2, 4
    b, c = small_setup(K, M)
    core = _Core(b, K, M)
    R = np.zeros_like(c)
    R = B.boundary_rows(core, c, R)
    herm = np.abs(R - np.conj(R[::-1, ::-1])).max()
    check("boundary_rows: real field -> Hermitian rows", herm < 1e-11, "%.1e" % herm)
    SR = -((-1.0) ** np.arange(-K, K + 1))[:, None, None] * R[:, ::-1]
    check("boundary_rows: Fix(S) preserved", np.abs(SR - R).max() < 1e-11, "%.1e" % np.abs(SR - R).max())
    # dense blocks reproduce rows (k = 1, linear)
    cl = B.closure_for(M)
    Ab, Bb = cl.dense_blocks(1, 0.44)
    T = B.trace_coeffs(b, c, b.nodes[-1])[K + 1].T
    A1, B1 = cl.rows(1, 0.44, T)
    eA = np.abs(sum(Ab[d] @ T[d] for d in range(4)) - A1).max()
    eB = np.abs(sum(Bb[d] @ T[d] for d in range(4)) - B1).max()
    check("dense_blocks == rows", max(eA, eB) < 1e-9 * max(1, np.abs(B1).max()), "%.1e %.1e" % (eA, eB))
    # D enters the k = 0 row A exactly as U_D
    U, V = B.bordered_k0(core)
    D = float(np.real(B.drag_functional(b, c)[0][K]))
    Dpert = float(np.real(np.sum(V * c[K])))
    D0 = float(np.real(B.drag_functional(b, np.zeros_like(c))[0][K]))
    check("V_D reproduces drag (perturbation part)", abs(D - D0 - Dpert) < 1e-13)
    # m = 0 flux row (BASIS_SPEC sec.3, 72 P3): q = 0 row untouched, row A never imposed; q = 1 gets row B
    R0 = np.full_like(c, 7.0 + 3.0j)
    R1 = B.boundary_rows(core, c, R0.copy())
    ti = b.trace_idx
    check("flux: m=0 q=0 (psi_0(100)) row left as Galerkin row", np.all(R1[:, M, ti[0]] == R0[:, M, ti[0]]))
    Bw = np.array([B.closure_for(M).rows(kk, 0.44, B.trace_coeffs(b, c, b.nodes[-1])[K + kk].T
                   + (B._base_trace(b.nodes[-1], M) if kk == 0 else 0), D)[1][M] for kk in range(-K, K + 1)])
    check("flux: m=0 q=1 row = row B (swirl closure)", np.abs(R1[:, M, ti[1]] - Bw).max() < 1e-12)
    check("flux: m!=0 q=0 rows overwritten by row A", np.all(R1[:, M + 1, ti[0]] != R0[:, M + 1, ti[0]]))
    # Omega must come from the core
    core.Omega_current = None
    try:
        B.boundary_rows(core, c, np.zeros_like(c)); raised = False
    except ValueError:
        raised = True
    check("Omega: no silent default (raises without core Omega)", raised)
    Ra = B.boundary_rows(core, c, np.zeros_like(c), Omega=0.5)
    core.Omega_current = 0.5
    Rb = B.boundary_rows(core, c, np.zeros_like(c))
    check("Omega: argument == core.Omega_current", np.abs(Ra - Rb).max() == 0)
    check("Omega: row B depends on Omega at k != 0", np.abs(Ra[K + 1, :, ti[1]] - R[K + 1, :, ti[1]]).max() > 0)
    core.Omega_current = 0.44


def t_lemmaB():
    rng = np.random.default_rng(3)
    N = 40
    t = rng.standard_normal(N)
    A = rng.standard_normal((N, N))
    A = A - np.outer(A @ t, t) / (t @ t)                     # A t = 0 exactly (orbit emulation)
    phi = t / (t @ t)                                         # Riesz dual, phi.t = 1
    uO = rng.standard_normal(N)                               # Omega column
    uD, uR = rng.standard_normal(N), rng.standard_normal(N)
    vD, vR = rng.standard_normal(N), np.zeros(N)
    U = np.column_stack([uD, uO, uR])
    V = np.vstack([vD, vR, phi])                              # rows (drag, Re, phase)
    C = np.array([[1.0, 0, -0.3], [0, 0, 1], [0, 0, 0]])
    M = np.block([[A, U], [V, C]])
    Ahat = A + np.outer(uO, phi)
    Pex = np.linalg.inv(Ahat)
    Pap = lambda y: Pex @ y
    apply_M, S = B.lemma_B_inverse(Pap, U, V, C, iOm=1, iphi=2)
    check("Lemma B: S^(phi, Omega) = -1 at exact orbit", abs(S[2, 1] + 1) < 1e-10, "%.2e" % (S[2, 1] + 1))
    y = rng.standard_normal(N + 3)
    xf, xb = apply_M(y[:N], y[N:])
    ex = np.linalg.solve(M, y)
    err = np.abs(np.concatenate([xf, xb]) - ex).max() / np.abs(ex).max()
    check("Lemma B: cal_A(A^^-1) = M^-1", err < 1e-9, "%.1e" % err)
    # Sherman-Morrison fill from a regular block-diagonal-type P (here: exact inverse of A + eps I)
    A2 = A + 0.5 * np.eye(N)
    P2 = np.linalg.inv(A2)
    fill, s = B.sm_fill(lambda y: P2 @ y, uO, phi)
    y = rng.standard_normal(N)
    err = np.abs(fill(y) - np.linalg.solve(A2 + np.outer(uO, phi), y)).max()
    check("Sherman-Morrison fill exact", err < 1e-9, "%.1e (1+phi.Pu = %.3f)" % (err, s))
    gain = B.drag_loop_gain(lambda v: np.linalg.solve(A2, v), uD, vD)
    check("drag loop gain s_D formula", abs(gain - (1 - vD @ np.linalg.solve(A2, uD))) < 1e-12)


if __name__ == "__main__":
    t0 = time.time()
    for f in (t_base, t_rowA, t_rowB, t_rowB_exact, t_dtn_mode, t_dtn_omega, t_dtn_cache, t_drag, t_hook,
              t_jac_exact, t_lemmaB):
        f()
    print("%d/%d PASS  (%.1f s)" % (sum(OK), len(OK), time.time() - t0))
    sys.exit(0 if all(OK) else 1)
