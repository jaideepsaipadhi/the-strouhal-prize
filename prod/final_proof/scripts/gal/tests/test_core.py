"""tests for gal_core.py  --  python3 scripts/gal/tests/test_core.py   (~1-2 min)"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import sympy as sp
import gal_fourier as gf
from gal_basis import RadialBasis, uniform_geometric
from gal_core import Core as _Core

NU = 2.0 / 65.0     # pinned: gal_core's import-time NU follows env GAL_RE (test_newton sets 10 at collection)


def Core(basis, K, M, nu=NU, **kw):
    return _Core(basis, K, M, nu=nu, **kw)

RMAX = 8.0
OM = 0.83


# ---------------- manufactured solution, independent symbolic forcing (full (u.grad)u, vector Laplacian)
r, th, ta = sp.symbols("r theta tau", real=True)


def manufactured(h):
    """psi* = h1 sin th + h2 cos th cos tau + h3 cos 2th cos tau + h4 sin 2th   (in Fix(S))."""
    h1, h2, h3, h4 = h
    psi = h1 * sp.sin(th) + h2 * sp.cos(th) * sp.cos(ta) + h3 * sp.cos(2 * th) * sp.cos(ta) + h4 * sp.sin(2 * th)
    pt = psi + (r - 2 + 1 / r) * sp.sin(th)   # + base flow = gal_bc.psi_base (rotational; integration fix)
    ur, ut = sp.diff(pt, th) / r, -sp.diff(pt, r)
    lap = lambda f: sp.diff(f, r, 2) + sp.diff(f, r) / r + sp.diff(f, th, 2) / r ** 2
    adv_r = ur * sp.diff(ur, r) + ut / r * sp.diff(ur, th) - ut ** 2 / r
    adv_t = ur * sp.diff(ut, r) + ut / r * sp.diff(ut, th) + ur * ut / r
    vl_r = lap(ur) - ur / r ** 2 - 2 / r ** 2 * sp.diff(ut, th)
    vl_t = lap(ut) - ut / r ** 2 + 2 / r ** 2 * sp.diff(ur, th)
    fr = OM * sp.diff(ur, ta) + adv_r - NU * vl_r
    ft = OM * sp.diff(ut, ta) + adv_t - NU * vl_t
    F = sp.lambdify((ta, th, r), [fr, ft], "numpy")
    return psi, (lambda T, TH, RR: [np.broadcast_to(v, RR.shape) for v in F(T, TH, RR)])


def coeffs_of(basis, K, M, h, fit="lsq"):
    """c for psi* (exact LSQ/H2-type fit of each radial profile)."""
    hs = [sp.lambdify(r, hi, "numpy") for hi in h]
    rq, wq = basis.quad(basis.deg + 8)
    V = [basis.eval(rq, d) for d in range(3)]
    A = np.vstack([V[d] * np.sqrt(wq * rq)[:, None] for d in range(3)])
    dh = [[sp.lambdify(r, sp.diff(hi, r, d), "numpy") for d in range(3)] for hi in h]
    prof = []
    for i in range(4):
        b = np.concatenate([np.broadcast_to(dh[i][d](rq), rq.shape) * np.sqrt(wq * rq) for d in range(3)])
        prof.append(np.linalg.lstsq(A, b, rcond=None)[0])
    c = np.zeros((2 * K + 1, 2 * M + 1, basis.n), complex)
    c[K, M + 1] += prof[0] / 2j; c[K, M - 1] -= prof[0] / 2j            # h1 sin th
    for k in (1, -1):
        for m in (1, -1):
            c[K + k, M + m] += prof[1] / 4                                  # h2 cos th cos tau
        for m in (2, -2):
            c[K + k, M + m] += prof[2] / 4                                  # h3 cos 2th cos tau
    c[K, M + 2] += prof[3] / 2j; c[K, M - 2] -= prof[3] / 2j
    return c


def rel(R, core, c, Om, f=None):
    s = np.linalg.norm(core.residual(c, Om, bc_rows=False))  # scale: residual without forcing
    return np.linalg.norm(R) / s


def test_exact_polynomial():
    """psi* in the span (polynomial profiles): R = 0 to rounding."""
    h = [(r - 1) ** 2 * (1 + r / 3), (r - 1) ** 2 * (2 - r / 5) / 3, (r - 1) ** 3 / 40, (r - 1) ** 2 * r / 7]
    psi, f = manufactured(h)
    basis = RadialBasis(uniform_geometric(3, R=RMAX), 7)
    K, M = 2, 4
    core = Core(basis, K, M, npts=30)
    c = coeffs_of(basis, K, M, h)
    R = core.residual(c, OM, f=f, bc_rows=False)
    e = rel(R, core, c, OM)
    print(f"  exact (polynomial psi*): |R|/|R(no f)| = {e:.2e}")
    assert e < 1e-11
    return core, c, f


def test_spectral():
    h = [(r - 1) ** 2 * sp.exp(-(r - 1) / 2), (r - 1) ** 2 * sp.exp(-(r - 1) ** 2 / 6) * sp.cos(r),
         (r - 1) ** 2 / (1 + r ** 2), (r - 1) ** 2 * sp.exp(-r / 3) * sp.sin(r / 2)]
    psi, f = manufactured(h)
    K, M = 2, 4
    errs = []
    for p in (6, 9, 12, 15, 18):
        basis = RadialBasis(uniform_geometric(3, R=RMAX), p)
        core = Core(basis, K, M, npts=2 * p + 16)
        c = coeffs_of(basis, K, M, h)
        R = core.residual(c, OM, f=f, bc_rows=False)
        errs.append(rel(R, core, c, OM))
    print("  spectral: p=6,9,..,18 rel |R| =", " ".join(f"{e:.1e}" for e in errs))
    assert errs[-1] < 1e-6 and errs[-1] < 1e-4 * errs[0]
    assert all(errs[i + 1] < errs[i] for i in range(len(errs) - 1))


def test_fixS():
    basis = RadialBasis(uniform_geometric(3, R=RMAX), 7)
    K, M = 3, 5
    core = Core(basis, K, M, npts=24)
    rng = np.random.default_rng(1)
    c = gf.make_real(rng.standard_normal((2 * K + 1, 2 * M + 1, basis.n))
                     + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, basis.n))) * 0.1
    for bc in (False, True):
        R1 = core.residual(gf.S_apply(c), OM, bc_rows=bc)
        R2 = gf.S_apply(core.residual(c, OM, bc_rows=bc))
        e = np.linalg.norm(R1 - R2) / np.linalg.norm(R2)
        print(f"  Fix(S) equivariance (bc rows {bc}): {e:.1e}")
        assert e < 1e-13
    cs = gf.P_S(c)
    Rs = core.residual(cs, OM)
    assert gf.S_defect(Rs) < 1e-13 * np.abs(Rs).max() and gf.realness_defect(Rs) < 1e-13 * np.abs(Rs).max()
    x = gf.pack(cs, -1)
    assert np.allclose(gf.unpack(x, K, M, -1), cs)


def test_gradient_annihilated():
    """<grad q, A y> = 0 for single-valued q (Ay in H): checks the test-side pressure pi_y."""
    basis = RadialBasis(uniform_geometric(3, R=RMAX), 8)
    K, M = 1, 3
    core = Core(basis, K, M, npts=40)
    def qc(rr, d):
        q = np.zeros((2 * K + 1, 2 * M + 1, len(rr)), complex)
        for m in range(-M, M + 1):
            g = np.exp(-rr / (2 + abs(m))) * (1 + 0.3 * m)
            q[K + 1, M + m] = g if d == 0 else -g / (2 + abs(m))
        return q
    mm = gf.mvec(M)[None, :, None]
    G = core.pairing(lambda rr: qc(rr, 1), lambda rr: 1j * mm * qc(rr, 0) / rr)
    # scale: same field rotated (not a gradient)
    S = core.pairing(lambda rr: 1j * mm * qc(rr, 0) / rr, lambda rr: qc(rr, 1))
    e = np.linalg.norm(G) / np.linalg.norm(S)
    print(f"  gradient annihilation: {e:.1e}")
    assert e < 1e-10


def test_stokes_pairing():
    """viscous block nu<Ax,Ay> Hermitian positive; Leray identity |Delta v|^2 = |Av|^2 + |grad pi|^2 (72 U1)."""
    basis = RadialBasis(uniform_geometric(3, R=RMAX), 8)
    K, M = 0, 3
    core = Core(basis, K, M, npts=40, base=False)
    core.nu = 1.0
    n = basis.n
    for m in (0, 1, 2, 3):
        L = np.zeros((n, n), complex)
        for j in range(n):
            c = np.zeros((1, 2 * M + 1, n), complex); c[0, M + m, j] = 1
            L[:, j] = core.residual(c, 0.0, bc_rows=False)[0, M + m]
        herm = np.linalg.norm(L - L.conj().T) / np.linalg.norm(L)
        ev = np.linalg.eigvalsh(0.5 * (L + L.conj().T))
        assert herm < 1e-12 and ev.min() > -1e-10 * ev.max(), (m, herm, ev.min())
        # Leray identity on a random v with psi=psi'=0 at both ends (trace dofs zero)
        rng = np.random.default_rng(m)
        cv = np.zeros(n, complex); cv[basis.interior_idx] = rng.standard_normal(len(basis.interior_idx))
        cv[basis.trace_idx[2]] = rng.standard_normal()  # omega(R) != 0 allowed
        Av2 = np.real(cv.conj() @ L @ cv)
        rq, wq = core.rq, core.wq
        c = np.zeros((1, 2 * M + 1, n), complex); c[0, M + m] = cv
        _, _, z, z1 = core.fields(c, rq)
        z, z1 = z[0, M + m], z1[0, M + m]
        D2 = 2 * np.pi * np.sum(wq * rq * (np.abs(m * z / rq) ** 2 + np.abs(z1) ** 2))
        z_end = core.fields(c, np.array([1.0, RMAX]))[2][0, M + m]
        a, b, R = z_end[0], z_end[1], RMAX
        if m:
            eps = R ** (-2 * m)
            gp = 2 * np.pi * m * ((1 + eps) * (abs(a) ** 2 + abs(b) ** 2) - 4 * R ** (-m) * np.real(a * np.conj(b))) / (1 - eps)
        else:
            gp = 0.0
        e = abs(D2 - Av2 - gp) / D2
        print(f"  m={m}: Hermitian defect {herm:.1e}, Leray identity {e:.1e}")
        assert e < 1e-10


def test_base_vorticity():
    """psi_base=(r-2+1/r) sin th: Lap psi = 2 sin th / r^2 exactly, zeta_base = -2 sin th/r^2."""
    import gal_core as gc
    basis = RadialBasis(uniform_geometric(3, R=RMAX), 5)
    core = Core(basis, 1, 3)
    rr = np.linspace(1, RMAX, 17)
    br, bt, bz, bz1 = core.base_fields(rr)
    M, K = 3, 1
    zex = -2 / rr ** 2   # coefficient of sin th -> e^{+-i th}: /2i, -/2i
    e = max(abs(bz[K, M + 1] - zex / 2j).max(), abs(bz[K, M - 1] + zex / 2j).max(),
            abs(bz1[K, M + 1] - (4 / rr ** 3) / 2j).max(), abs(bz[K, M]).max())
    print(f"  base vorticity exact: {e:.1e}"); assert e < 1e-12
    assert gc.base_modes(rr)[1][0] is not None


def test_omega_rows_and_diag():
    """boundary_rows receive the CURRENT Omega (explicitly and via Omega_current); diagnostics sane."""
    import gal_core as gc
    SIZE = "3,6,3,2"
    C = gc._core_for(SIZE)
    rng = np.random.default_rng(3)
    c = gf.P_S(gf.make_real(0.1 * (rng.standard_normal((5, 7, C.n)) + 1j * rng.standard_normal((5, 7, C.n)))))
    R1, R2 = C.residual(c, 0.5), C.residual(c, 0.9)
    ti = C.basis.trace_idx
    assert C.Omega_current == 0.9
    d = np.linalg.norm((R1 - R2)[:, :, ti])
    print(f"  trace rows depend on Omega: |dR_trace| = {d:.2e}"); assert d > 0
    x = gc.pack_x(c, 0.9)
    D = gc.diagnostics(gc.residual(x, SIZE), SIZE)
    tot = np.sqrt(sum(v ** 2 for k, v in D.items() if k.startswith("k=")))
    assert abs(tot - D["total"]) < 1e-10 * D["total"]
    els = [v for k, v in D.items() if k.startswith("el=") or k == "trace"]
    assert abs(np.sqrt(sum(v ** 2 for v in els)) - D["total"]) < 1e-10 * D["total"], D
    ms = [v for k, v in D.items() if k.startswith("m=")]
    assert abs(np.sqrt(sum(v ** 2 for v in ms)) - D["total"]) < 1e-10 * D["total"]
    print("  diagnostics:", {k: f"{v:.2e}" for k, v in D.items()})



def test_size_spec():
    """canonical size spec (API.md SIZE SPEC): parse / canonical string / basis / x length / unpack guard."""
    import gal_core as gc
    env = gc._env_lift()
    cases = {"16,10,48,16": "16,10,48,16" if not env else "16,10,48,16", "16,10,48,16,3": "16,10,48,16",
             "doc80,603,25": "doc80,603,25,L1", "doc80,603,25,L0": "doc80,603,25,L0",
             "doc80_small,10,3,L1": "doc80_small,10,3,L1"}
    for k, v in cases.items():
        assert gc.size_str(k) == v, (k, gc.size_str(k))
        assert gc.size_str(gc.size_str(k)) == gc.size_str(k)                  # idempotent
        assert gc.size_str(gc.size_meta(k)) == gc.size_str(k)                 # meta dict round trip
    assert gc.size_str("16,10,48,16,L%d" % (not env)).endswith(",L%d" % (not env))
    assert gc.size_str({"elems": 16, "p": 10, "M": 48, "K": 16, "nf": 3}) == "16,10,48,16"
    assert gc.parse_size("doc80,603,25")["elems"] == -1 and gc.parse_size("doc80,603,25")["p"] == 64
    for bad in ("28,64,603", "doc80,603", "doc80,1,2,3", "a,b,c,d"):
        try:
            gc.parse_size(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
    assert gc.make_basis("doc80,1,1,L1").n == 1452 and gc.make_basis("doc80,1,1,L0").n == 1449
    assert gc.make_basis("doc80_small,1,1,L1").n == 145 and gc.make_basis("doc80_small,1,1,L0").n == 142
    assert gc.make_basis("16,10,1,1,L1").n == gc.make_basis(16, 10, lift=True).n != gc.make_basis(16, 10, lift=False).n
    sz = "doc80_small,4,2,L0"
    C = gc._core_for(sz)
    assert C.n == 142 and (C.K, C.M) == (2, 4) and gc.x_len(sz) == gf.fixS_dim(2, 4, -1) * 142 + 1
    x = np.zeros(gc.x_len(sz)); x[-1] = 0.9
    c, Om = gc.unpack_x(x, sz)
    assert c.shape == (5, 9, 142) and Om == 0.9
    try:                                  # wrong length -> clear error, never a silent reshape
        gc.unpack_x(np.zeros(gc.x_len("doc80_small,4,2,L1")), sz)
    except ValueError as e:
        assert "fixS_dim" in str(e)
    else:
        raise AssertionError("unpack_x accepted a wrong-length x")
    gc.check_meta({"size": gc.size_meta(sz), "n_radial": 142}, sz)
    for bad in ({"size": gc.size_meta("doc80_small,4,2,L1")}, {"n_radial": 145}):
        try:
            gc.check_meta(bad, sz)
        except ValueError:
            continue
        raise AssertionError(bad)
    print("  size spec ok")


if __name__ == "__main__":
    t0 = time.time()
    for t in (test_exact_polynomial, test_spectral, test_fixS, test_gradient_annihilated, test_stokes_pairing,
              test_base_vorticity, test_omega_rows_and_diag, test_size_spec):
        print(t.__name__); t()
    print(f"ALL OK  ({time.time() - t0:.1f} s)")
