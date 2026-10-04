"""Tests for gal_newton: manufactured STAND-IN problems (driver logic) + real gal_core/gal_jac/gal_pc runs.
Run: cd scripts/gal && python3 -m pytest -q tests/test_newton.py   (or python3 tests/test_newton.py)"""
import os, sys, tempfile, time, subprocess, signal
import numpy as np
import pytest
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import gal_newton as gn


@pytest.fixture(autouse=True, scope="module")
def _low_re():
    """The real-Galerkin tests run at Re=10: set in-process via set_re (NOT by mutating os.environ at import,
    which leaked GAL_RE=10 into every later module and subprocess of the session)."""
    import gal_core as gc
    old = gc.RE
    gn.set_re(10.0)
    yield
    gn.set_re(old)

N = 200
rng = np.random.default_rng(0)
A = np.diag(np.linspace(1, 50, N)) + 0.3 * rng.standard_normal((N, N)) / np.sqrt(N)
xs = rng.standard_normal(N) * 0.5
b = A @ xs + 0.5 * xs**3 + np.sin(xs)          # R(x) = A x + x^3/2 + sin x - b, root xs
QUIET = lambda s: None

def make(counter=None, mu=1.0):
    def R(x):
        if counter is not None: counter[0] += 1
        return A @ x + 0.5 * mu * x**3 + np.sin(x) - b
    J = lambda x, v: A @ v + (1.5 * mu * x**2 + np.cos(x)) * v
    class PC:                                  # Jacobi PC frozen at refresh point (can go stale)
        def __init__(s, x): s.n_ref = 0; s.refresh(x)
        def apply(s, v): return v / s.d
        def refresh(s, x): s.n_ref += 1; s.d = np.diag(A) + 1.5 * mu * x**2 + np.cos(x)
    diag = lambda r: {"k=0": np.linalg.norm(r[:N//2]), "k=1": np.linalg.norm(r[N//2:]), "phase": 0.0}
    return gn.Problem(R, J, PC, diag, drag=lambda x: float(x[0]))

def tail_rates(h, lo=1e-9, hi=1e-2):
    """log h[i+1]/log h[i] on the quadratic tail, EXCLUDING steps that land below lo (roundoff floor;
    REFEREE v22 must-fix: the last real step hit 1.3e-11 at rate 1.46 purely from roundoff)."""
    return [np.log(h[i+1]) / np.log(h[i]) for i in range(len(h) - 1) if h[i] < hi and h[i+1] >= lo]

def test_quadratic():
    x, info = gn.newton_krylov(make(), np.zeros(N), tol=1e-12, eta_max=0.1, log=QUIET)
    h = info["hist"]
    assert info["converged"] and np.allclose(x, xs, atol=1e-10)
    rates = tail_rates(h, lo=1e-12)
    assert rates and min(rates) > 1.6, h

def test_gmres_deflation_recycling():
    """v25 gmres_defl: restarted GMRES(40) on a matrix with 60 outlying eigenvalues; the recycled deflation
    space cuts the iteration count within one solve and across a sequence of perturbed systems."""
    r = np.random.default_rng(0); n = 800
    Q, _ = np.linalg.qr(r.standard_normal((n, n)))
    ev = 1 + 0.1 * r.standard_normal(n); ev[:60] = r.uniform(1e-3, 50, 60) * np.sign(r.standard_normal(60))
    A0 = (Q * ev) @ Q.T + 0.05 * r.standard_normal((n, n)) / np.sqrt(n)
    rhs = r.standard_normal(n)
    s, its0, _ = gn.gmres_defl(lambda v: A0 @ v, rhs, 1e-10, restart=40, maxiter=3000)
    D = gn.Deflation(60); its = []
    for t in range(3):
        At = A0 + 0.01 * t * np.eye(n)
        s, k, rel = gn.gmres_defl(lambda v: At @ v, rhs, 1e-10, restart=40, maxiter=3000, defl=D)
        assert np.linalg.norm(At @ s - rhs) / np.linalg.norm(rhs) < 1e-9
        its.append(k)
    assert its[0] < its0 / 5 and max(its[1:]) < its[0] / 2, (its0, its)

def test_status_line_and_pc_age_refresh():
    lines, p = [], make()
    x, info = gn.newton_krylov(p, np.zeros(N), tol=1e-12, pc_max_age=1, log=lines.append)
    assert info["converged"]
    L = [l for l in lines if "lam=" in l]
    assert L and all(("k0=" in l and "k1=" in l and "gmres=" in l and "rss=" in l and "Om=" in l
                      and "dt=" in l) for l in L), L[:2]
    assert sum("refresh(age)" in l for l in L) >= len(L) - 2       # refreshed every step after the first

def test_checkpoint_resume():
    with tempfile.TemporaryDirectory() as d:
        ck = os.path.join(d, "ck.npz")
        x1, _ = gn.newton_krylov(make(), np.zeros(N), maxit=2, checkpoint=ck, meta={"tag": 1}, log=QUIET,
                                 ck_arrays={"xref": np.ones(3)})
        xc, meta, arr = gn.load_checkpoint(ck, arrays=True)
        assert meta["it"] == 2 and meta["tag"] == 1 and np.array_equal(xc, x1) and np.array_equal(arr["xref"], np.ones(3))
        assert not os.path.exists(ck + ".tmp.npz")
        x2, info = gn.newton_krylov(make(), xc, start_it=meta["it"], tol=1e-12, checkpoint=ck, log=QUIET)
        assert info["converged"] and np.allclose(x2, xs, atol=1e-10)

def test_memory_guard():
    with tempfile.TemporaryDirectory() as d:
        ck = os.path.join(d, "ck.npz")
        calls = [0]
        def reader():                          # fake usage ramps past cap at 3rd check
            calls[0] += 1; return (10 if calls[0] < 3 else 70) * 2**30
        mg = gn.MemGuard(71, 0.9, reader, limit=None)
        try:
            gn.newton_krylov(make(), np.zeros(N), checkpoint=ck, memguard=mg, log=QUIET)
            assert False, "guard did not fire"
        except gn.MemoryCapExceeded:
            pass
        assert os.path.exists(ck)              # last accepted iterate survived
    assert gn.MemGuard(1e6).check() >= 0       # real reader works
    assert gn.MemGuard(100, limit=lambda: 8 * 2**30).cap == 8 * 2**30     # cgroup memory.max wins if smaller
    assert gn.mem_current_bytes() > 0 and gn.rss_bytes() > 0

def test_walltime():
    try:
        gn.newton_krylov(make(), np.zeros(N), deadline=time.time() - 1, log=QUIET); assert False
    except gn.WallTime:
        pass

def test_stall_and_prolong():
    p = gn.Problem(lambda x: x**2 + 1.0, lambda x, v: 2 * x * v)   # no real root
    try:
        gn.newton_krylov(p, np.ones(5), maxit=40, log=QUIET); assert False
    except gn.NewtonStall as e:
        assert "line search" in str(e) or "reduced" in str(e) or "GMRES" in str(e)
    s, t = gn.parse_size("2,3,4,2,1"), gn.parse_size("2,5,6,4,1")
    x = np.arange(np.prod(gn.coef_shape(s)) + 1, dtype=float)
    y = gn.prolong(x, s, t)
    assert y[-1] == x[-1] and np.array_equal(gn.prolong(y, t, s), x)

def test_continuation_halving_and_resume():
    """Stand-in family R(x; mu) = A x + mu x^3/2 + sin x - b, mu = Re/10.  The fake solver refuses steps
    > 1.3 in Re: from step 5 the driver must halve (5 -> 2.5 -> 1.25), then regrow, and reach Re1 exactly;
    the secant predictor must be used; a resume from a saved state must finish identically."""
    def run(state=None, stop_after=None):
        seen, saved = [], []
        def solve(x0, Re, it0):
            seen.append(Re)
            if stop_after and len(seen) > stop_after:
                raise KeyboardInterrupt
            if st_ref[0] and st_ref[0]["re_conv"] is not None and abs(Re - st_ref[0]["re_conv"]) > 1.3:
                raise gn.NewtonStall("fake: step too large")
            return gn.newton_krylov(make(mu=Re / 10), x0, tol=1e-11, log=QUIET)
        st_ref = [state]
        def on_state(st, converged_at=None):
            st_ref[0] = st
            saved.append({k: (dict(v) if isinstance(v, dict) else (list(v) if isinstance(v, list) else v))
                          for k, v in st.items()})
        if state is None:
            x0 = gn.newton_krylov(make(mu=5.0), np.zeros(N), tol=1e-11, log=QUIET)[0]
        else:
            x0 = None
        try:
            out = gn.continuation(solve, x0, 50, 60, 5, hmin=0.3, state=state, on_state=on_state, log=QUIET)
        except KeyboardInterrupt:
            return None, seen, saved
        return out, seen, saved
    (x, Re, hist), seen, saved = run()
    assert Re == 60 and seen[:4] == [50, 55, 52.5, 51.25], seen
    assert np.linalg.norm(make(mu=6.0).residual(x)) < 1e-10
    assert all(abs(hist[i+1][0] - hist[i][0]) <= 1.3 + 1e-12 for i in range(len(hist) - 1))
    # resume: interrupt after 5 solves, restart from the last saved state
    _, seen2, saved2 = run(stop_after=5)
    (x3, Re3, _), seen3, _ = run(state=saved2[-1])
    assert Re3 == 60 and np.allclose(x3, x, atol=1e-9) and seen2[:5] + seen3 == seen[:len(seen2[:5] + seen3)]
    # a failure at the START is fatal (no converged state to fall back to)
    try:
        gn.continuation(lambda x0, Re, it0: (_ for _ in ()).throw(gn.NewtonStall("x")), np.zeros(3), 50, 60, 5,
                        log=QUIET); assert False
    except gn.ContinuationFailed as e:
        assert "start" in str(e)

def test_cli_refuse_and_exit_codes():
    with tempfile.TemporaryDirectory() as d:
        gn.save_checkpoint(os.path.join(d, "o.npz"), np.zeros(3), {"size": {"elems": 9}})
        rc = subprocess.run([sys.executable, gn.__file__, "--seed", os.path.join(d, "o.npz"), "--size", "1,1,1,1",
                             "--out", os.path.join(d, "o.npz")], capture_output=True, text=True)
        assert rc.returncode == gn.EXIT["input"] and "refuse to resume" in rc.stdout, rc.stdout + rc.stderr

# ------------------------------------------------------------- real gal_core layout
def _rand_x(size, amp, seed):
    import gal_core as gc, gal_fourier as gf
    C = gc._core_for(size); rng = np.random.default_rng(seed)
    return np.r_[amp * rng.standard_normal(gf.fixS_dim(C.K, C.M) * C.n), 0.8], rng

def test_prolong_gal():
    import gal_core as gc
    x, _ = _rand_x("3,6,4,1", 1.0, 5)
    y = gn.prolong_gal(x, "3,6,4,1", gn.parse_size("3,8,6,2"))      # pad p, M, K (dict or str sizes)
    assert y[-1] == x[-1] and np.allclose(gn.prolong_gal(y, "3,8,6,2", "3,6,4,1"), x, atol=1e-13)
    c1, _ = gc.unpack_x(x, "3,6,4,1"); c2, _ = gc.unpack_x(y, "3,8,6,2")
    r = np.linspace(1, 100, 57)                                       # same field pointwise
    B1, B2 = gc._core_for("3,6,4,1").basis, gc._core_for("3,8,6,2").basis
    f1 = c1 @ B1.eval(r).T; f2 = c2[1:4, 2:11] @ B2.eval(r).T
    assert np.allclose(f1, f2, atol=1e-10 * np.abs(f1).max())

def _smooth(r):   # clamped-compatible smooth radial profile: psi = psi' = 0 at r = 1, wake-like decay
    return (r - 1)**2 / (1 + (r - 1)**2) * np.exp(-(r - 1) / 25) * (1 + 0.3 * np.sin(r / 7))

def test_prolong_radial_layouts():
    """(3) radial layout changes used between pipeline stages.  Reports the pointwise errors.
    doc80_small -> doc80 (same 28+1 nodes, p 5..8 -> 64): exact hierarchical embedding (roundoff).
    E change (uniform_geometric 16 -> 28 and -> doc80 nodes): C^2 least squares; error on a smooth field
    must be at the level of the SOURCE's own approximation error (transfer adds nothing significant)."""
    from gal_basis import RadialBasis
    import gal_core as gc
    rr = np.linspace(1, 100, 4001)
    bs, bd = RadialBasis.from_layout("doc80_small"), RadialBasis.from_layout("doc80")
    cs = bs.project(_smooth); T = gn.radial_transfer(bs, bd)
    e0 = [np.abs(bd.eval(rr, k) @ (T @ cs) - bs.eval(rr, k) @ cs).max() for k in range(3)]
    print(f"  doc80_small -> doc80 (n {bs.n} -> {bd.n}): max |d^k err| k=0,1,2 = " + " ".join("%.1e" % e for e in e0))
    assert max(e0) < 1e-12
    b16 = gc._core_for("16,10,2,1").basis
    for name, b2 in (("16,10 -> 28,14 geometric", gc._core_for("28,14,2,1").basis), ("16,10 -> doc80", bd)):
        c16 = b16.project(_smooth); T = gn.radial_transfer(b16, b2)
        src_err = np.abs(b16.eval(rr) @ c16 - _smooth(rr)).max()
        tr_err = np.abs(b2.eval(rr) @ (T @ c16) - b16.eval(rr) @ c16).max()
        tot = np.abs(b2.eval(rr) @ (T @ c16) - _smooth(rr)).max()
        print(f"  {name}: source approx err {src_err:.1e}, transfer err {tr_err:.1e}, total vs exact {tot:.1e}")
        assert tr_err < 1e-6 and tot < 2 * src_err + 1e-9

def test_set_re():
    """In-process Re switch (continuation) == a Core built explicitly with nu = 2/Re; no Core default patched."""
    import gal_core as gc
    d0 = gc.Core.__init__.__defaults__
    size = "3,6,4,1"
    x, _ = _rand_x(size, 1e-2, 7)
    re_old = gc.RE
    try:
        gn.set_re(37.5)
        C = gc._core_for(size); assert abs(C.nu - 2 / 37.5) < 1e-15
        c, Om = gc.unpack_x(x, size)
        ref = gc.Core(C.basis, C.K, C.M, nu=2 / 37.5).residual(c, Om)
        assert np.allclose(C.residual(c, Om), ref, atol=1e-13 * np.abs(ref).max())
        r1 = gc.residual(x, size)
        gn.set_re(re_old); r2 = gc.residual(x, size)
        assert np.linalg.norm(r1 - r2) > 1e-8 * np.linalg.norm(r1)     # really different physics
    finally:
        gn.set_re(re_old)
    assert gc.Core.__init__.__defaults__ == d0

import contextlib
@contextlib.contextmanager
def _isolated(Re):
    """Pin Re (explicitly, via gn.set_re -- not the import-time GAL_RE, which another test module may have
    fixed at 65 first), clear gal_core caches/phase refs, default PC mode, unfrozen DtN anchor; restore after.
    (REVIEW2: test_real_galerkin_quadratic was order-dependent through this leaked state.)"""
    import gal_core as gc
    saved_env = {k: os.environ.pop(k, None) for k in ("GAL_PC_MODE", "GAL_PC_BM", "GAL_PC", "GAL_MMS")}
    re_old, ph_old = gc.RE, dict(gc.PHASE_REF)
    gc.PHASE_REF.clear(); gc._CACHE.clear(); gn._freeze_anchor(None)
    try:
        gn.set_re(Re)
        yield gc
    finally:
        gn.set_re(re_old); gc.PHASE_REF.clear(); gc.PHASE_REF.update(ph_old); gn._freeze_anchor(None)
        for k, v in saved_env.items():
            if v is None: os.environ.pop(k, None)
            else: os.environ[k] = v

def test_real_galerkin_quadratic():
    with _isolated(10.0):
        _real_galerkin_quadratic()

def test_krylov_budget_and_anchor():
    """PC budget uses defl_k and raises MemoryCapExceeded (exit 3) when nothing is left; frozen DtN anchor."""
    assert gn.krylov_bytes(1000, 300, 60) == 8.0 * 1000 * (300 + 13 + 240)
    import gal_pc, gal_bc
    old = gal_pc.make_pc
    try:
        gal_pc.make_pc = lambda x, size, memcap=None, **kw: gn._IdentityPC()
        mg = gn.MemGuard(1, 0.9, reader=lambda: 0.85 * 2**30, limit=None)
        try:
            gn.make_pc_hook("3,6,6,1", memguard=mg, n=10**6, defl_k=60)(np.zeros(3)); assert False
        except gn.MemoryCapExceeded:
            pass
    finally:
        gal_pc.make_pc = old
    try:
        gn._freeze_anchor(0.441)
        assert gal_bc.dtn_anchor(0.4418) == 0.441 and gal_bc.dtn_anchor(0.3) == 0.441
    finally:
        gn._freeze_anchor(None)
    assert abs(gal_bc.dtn_anchor(0.4418) - 0.442) < 1e-15

def _real_galerkin_quadratic():
    """Real gal_core residual + gal_jac Jacobian + gal_pc.make_pc, size E=3,p=6,M=6,K=1, Re=10, Omega free
    with the real phase row.  Manufactured by residual shift R~(x) = R(x) - R(x*) (x* a seeded state,
    amplitude 3e-2) started 3e-3 away: must converge quadratically (~30 s)."""
    import gal_core as gc
    size = "3,6,6,1"
    xs_, rng = _rand_x(size, 3e-2, 2)
    gc.set_phase_ref(size, gc.unpack_x(xs_, size)[0])
    prob = gn.load_galerkin_problem(size)
    r0 = gc.residual(xs_, size); base = prob.residual
    prob.residual = lambda x: base(x) - r0
    t = time.time()
    x, info = gn.newton_krylov(prob, xs_ + 3e-3 * rng.standard_normal(xs_.size), tol=1e-10, maxit=10, log=QUIET)
    h = info["hist"]
    print("  real Galerkin |R| history:", ["%.1e" % v for v in h], "%.0f s" % (time.time() - t))
    assert info["converged"] and np.linalg.norm(gc.residual(x, size) - r0) < 1e-10
    rates = tail_rates(h)          # steps landing below 1e-9 excluded (roundoff floor)
    assert rates and min(rates) > 1.5, h

def test_pc_hook_opt_in_identity():
    """Identity PC only on explicit GAL_PC=none; a failing / missing make_pc RAISES (REFEREE v22)."""
    import gal_pc
    old, oldenv = getattr(gal_pc, "make_pc", None), os.environ.pop("GAL_PC", None)
    try:
        gal_pc.make_pc = lambda x, size, **kw: (_ for _ in ()).throw(MemoryError("no plan under cap"))
        try:
            gn.make_pc_hook("3,6,6,1")(np.zeros(3)); assert False
        except gn.PCUnavailable as e:
            assert "MemoryError" in str(e)
        seen = {}
        gal_pc.make_pc = lambda x, size, memcap=None, **kw: seen.setdefault("cap", memcap) and gn._IdentityPC()
        mg = gn.MemGuard(10, 0.9, reader=lambda: 2 * 2**30, limit=None)
        gn.make_pc_hook("3,6,6,1", memguard=mg, n=1000)(np.zeros(1000))
        assert 0 < seen["cap"] <= 0.9 * 10 * 2**30 - 2 * 2**30          # budget respects guard headroom
        del gal_pc.make_pc
        try:
            gn.make_pc_hook("3,6,6,1"); assert False
        except gn.PCUnavailable:
            pass
        os.environ["GAL_PC"] = "none"
        assert gn.make_pc_hook("3,6,6,1") is None
    finally:
        if old is not None: gal_pc.make_pc = old
        os.environ.pop("GAL_PC", None)
        if oldenv is not None: os.environ["GAL_PC"] = oldenv

def test_cli_mms_sigterm_resume():
    """End-to-end CLI on the real problem (MMS residual shift, 3,6,4,1, Re=10): SIGTERM after the first
    accepted step -> exit 7 with an intact checkpoint; rerun resumes and converges (exit 0); status file;
    a third run is a no-op (exit 0)."""
    import gal_core as gc
    size = "3,6,4,1"
    xs_, rng = _rand_x(size, 3e-2, 3)
    with tempfile.TemporaryDirectory() as d:
        mms, seed, out = (os.path.join(d, f) for f in ("xs.npz", "seed.npz", "out.npz"))
        np.savez(mms, x=xs_)
        gn.save_checkpoint(seed, xs_ + 3e-3 * rng.standard_normal(xs_.size), {"size": gn.parse_size(size)})
        env = dict(os.environ, GAL_RE="10", GAL_MMS=mms)
        cmd = [sys.executable, gn.__file__, "--seed", seed, "--size", size, "--out", out, "--tol", "1e-10",
               "--threads", "1", "--maxit", "10"]
        p = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        t0 = time.time()
        while not os.path.exists(out) and time.time() - t0 < 300 and p.poll() is None:
            time.sleep(0.05)
        p.send_signal(signal.SIGTERM)
        o1 = p.communicate()[0]
        if p.returncode == 0:
            print("  (run finished before SIGTERM; signal path not exercised)")
        else:
            assert p.returncode == gn.EXIT["signal"] and "TERMINATED" in o1, o1
            gn.load_checkpoint(out)                                   # intact
        r2 = subprocess.run(cmd, env=env, capture_output=True, text=True)
        assert r2.returncode == 0, r2.stdout + r2.stderr
        assert (p.returncode == 0) or "resuming" in r2.stdout
        assert "|R|=" in open(out + ".status").read()
        x, meta = gn.load_checkpoint(out)
        assert meta["converged_final"] and meta["res"] < 1e-10
        r3 = subprocess.run(cmd, env=env, capture_output=True, text=True)
        assert r3.returncode == 0 and "nothing to do" in r3.stdout

if __name__ == "__main__":
    gn.set_re(10.0)
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            t = time.time(); f(); print(k, "ok", "%.1fs" % (time.time() - t), flush=True)
