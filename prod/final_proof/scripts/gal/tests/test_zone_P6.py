"""ZONE P6 tests (gal_pc / gal_pc_par / gal_pcmf, ZONE_SPEC §4, §11.5).
    python3 zone_work/P6/tests/test_zone_P6.py      (or pytest)
Until P3 lands, the zone core is MOCKED: a single-zone core at M_out gets C.zone = gal_zone.ZoneLayout(...) (P1)
and the zone Jacobian is the single-zone one restricted to the active set (exactly ZONE_SPEC §4's definition)."""
import os, sys, importlib.util, subprocess
import numpy as np
import scipy.sparse.linalg as spla
import warnings; warnings.simplefilter("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
# v93 integration: P6 copy == live; reference = tests/zone_ref (pre-merge); zone core is REAL (Z size token)
GAL = os.path.dirname(HERE); P6 = GAL; REF = os.path.join(HERE, "zone_ref")
sys.path.insert(0, GAL); sys.path.insert(0, os.path.join(GAL, "tests"))
sys.path.append("/root/cyl/prod")


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


pc_old = _load("gal_pc_ref", os.path.join(REF, "gal_pc.py"))      # pre-merge production copy (reference)
import gal_pc as pc_new
J = pc_new.J
SIZE = "6,8,16,2"


def _state():
    import test_pc
    return test_pc.wake_state(SIZE, a1=0.6)


def _zone(C, M_in=8):
    import gal_zone
    i = len(C.basis.nodes) // 2
    return gal_zone.ZoneLayout(C.basis, C.K, C.basis.nodes[i], M_in, C.M)


def _gmres(Aop, P, N, tol=1e-8, maxit=300):
    rhs = np.random.default_rng(3).standard_normal(N)
    h = []
    AP = spla.LinearOperator((N, N), matvec=lambda y: Aop(P.apply(y)), dtype=float)
    y, _ = spla.gmres(AP, rhs, rtol=tol, restart=maxit, maxiter=1, callback=h.append, callback_type="pr_norm")
    return len(h), np.linalg.norm(Aop(P.apply(y)) - rhs) / np.linalg.norm(rhs)


def _gmres_restarted(Aop, P, N, tol=1e-8, maxit=300, cycles=6):
    """as gal_newton.gmres_defl: right-PC GMRES whose OUTER loop restarts on the TRUE residual (a non-flexible
    GMRES with an f32 PC loses the true residual within one cycle: the PC is linear only up to f32 x cond)."""
    rhs = np.random.default_rng(3).standard_normal(N)
    d = np.zeros(N); its = 0
    AP = spla.LinearOperator((N, N), matvec=lambda y: Aop(P.apply(y)), dtype=float)
    for _ in range(cycles):
        r = rhs - Aop(d)
        rel = np.linalg.norm(r) / np.linalg.norm(rhs)
        if rel < tol * 10:
            break
        h = []
        y, _ = spla.gmres(AP, r, rtol=tol * np.linalg.norm(rhs) / np.linalg.norm(r), restart=maxit, maxiter=1,
                          callback=h.append, callback_type="pr_norm")
        its += len(h); d = d + P.apply(y)
    return its, np.linalg.norm(Aop(d) - rhs) / np.linalg.norm(rhs)


def test_off_bitwise():
    """zone off: the staged OseenPC is BITWISE the production one (factors, z, apply), f64 and f32."""
    import gal_core as gc
    x = _state()
    v = np.random.default_rng(1).standard_normal(len(x))
    for dt in ("f64", "f32"):
        a = pc_old.OseenPC(x, SIZE, bm=1, dtype=dt, verbose=False)
        b = pc_new.OseenPC(x, SIZE, bm=1, dtype=dt, verbose=False)
        assert b.zl is None
        assert np.array_equal(a.apply(v), b.apply(v)), dt
        assert a.schur == b.schur
    assert pc_old.pc_memory_gb(SIZE, bm=1, mode="oseen") == pc_new.pc_memory_gb(SIZE, bm=1, mode="oseen")
    assert pc_old.pc_memory_gb(SIZE) == pc_new.pc_memory_gb(SIZE)
    assert gc.size_str(SIZE) == SIZE


def _zone_setup(dtype):
    import gal_core as gc
    x = _state()
    C1 = gc._core_for(SIZE)
    ZS = gc.size_str(SIZE + ",Z%r:8" % float(C1.basis.nodes[len(C1.basis.nodes) // 2]))
    C = gc._core_for(ZS); zl = C.zone
    c, Om = gc.unpack_x(x, SIZE)
    xz = gc.pack_x(zl.mask(c), Om, ZS)
    xz_full = gc.pack_x(zl.mask(c), Om)
    Az = lambda v: J.jac_action(xz, v, ZS)                   # noqa: E731  (real zone Jacobian)
    Af = lambda v: J.jac_action(xz_full, v, SIZE)            # noqa: E731
    return C, zl, xz, xz_full, Az, Af, ZS


def test_zone_gmres_f32_and_f64():
    """§11.5: compact zone OseenPC (slab assembly; f32 LU + f32 Woodbury) converges GMRES on the zone J,
    its <= 1.2x single-zone at equal M_out (+2 slack for the tiny case)."""
    C, zl, xz, xzf, Az, Af, ZS = _zone_setup("f32")
    P0 = pc_new.OseenPC(xzf, SIZE, bm=1, dtype="f64", verbose=False)
    its0, rel0 = _gmres(Af, P0, len(xzf))
    for dt in ("f64", "f32"):
        P = pc_new.OseenPC(xz, ZS, bm=1, dtype=dt, verbose=False)
        assert P.report["N_k"] == int(zl.act.sum()) < (2 * C.M + 1) * C.n
        if dt == "f32":
            # Fix A: the default zone Woodbury is implicit (no stored Z)
            assert P.fac[1]["wood"] is None and P.fac[1]["iwood"] is not None
            assert P.fac[1]["lu"].L.dtype == np.complex64
        its, rel = _gmres_restarted(Az, P, zl.x_len)
        print(f"  zone {dt}: {its} its rel {rel:.1e}  (single-zone f64: {its0} its rel {rel0:.1e}) "
              f"N_k {P.report['N_k']} vs {(2 * C.M + 1) * C.n}")
        assert rel < 1e-7, (dt, its, rel)
        if dt == "f64":
            assert its <= 1.2 * its0 + 2, (dt, its, its0)


def test_zone_threads_bitwise():
    """v91 determinism kept in zone mode: GAL_PC_THREADS=2 / GAL_PC_PROCS=2 give BITWISE the sequential PC."""
    C, zl, xz, xzf, Az, Af, ZS = _zone_setup("f32")
    v = np.random.default_rng(5).standard_normal(zl.x_len)
    w0 = pc_new.ZONE_WOOD; pc_new.ZONE_WOOD = "stored"      # Fix A: the par path stores Z -> compare to stored
    try:
        ref = pc_new.OseenPC(xz, ZS, bm=1, dtype="f32", verbose=False).apply(v)
    finally:
        pc_new.ZONE_WOOD = w0
    for env in ({"GAL_PC_THREADS": "2"}, {"GAL_PC_PROCS": "2", "GAL_PC_THREADS": "1"}):
        old = {k: os.environ.get(k) for k in env}
        os.environ.update(env)
        try:
            P = pc_new.OseenPC(xz, ZS, bm=1, dtype="f32", verbose=False)
            y = P.apply(v); P.close()
        finally:
            for k, o in old.items():
                os.environ.pop(k) if o is None else os.environ.__setitem__(k, o)
        assert np.array_equal(ref, y), env


def test_zone_wood_implicit_equals_stored():
    """Fix A (A1): implicit Woodbury (no stored Z) == stored-Z Woodbury up to rounding, f64 and f32."""
    C, zl, xz, xzf, Az, Af, ZS = _zone_setup("f32")
    v = np.random.default_rng(7).standard_normal(zl.x_len)
    for dt, tol in (("f64", 1e-11), ("f32", 1e-4)):
        w0 = pc_new.ZONE_WOOD
        try:
            pc_new.ZONE_WOOD = "stored"; ys = pc_new.OseenPC(xz, ZS, bm=1, dtype=dt, verbose=False).apply(v)
            pc_new.ZONE_WOOD = "implicit"; P = pc_new.OseenPC(xz, ZS, bm=1, dtype=dt, verbose=False)
            yi = P.apply(v)
        finally:
            pc_new.ZONE_WOOD = w0
        assert any(f.get("iwood") is not None for f in P.fac)
        rel = np.linalg.norm(yi - ys) / np.linalg.norm(ys)
        print(f"  {dt}: implicit vs stored rel {rel:.1e}")
        assert rel < tol, (dt, rel)


def test_memory_cli_production_6167():
    """Fix A (A1): the RECOMMENDED r_d=61.67 production fits with >= 2 GB margin (<= 53 GB) under the unified
    Krylov model 8 x (restart+13+4 defl) at the zone defaults 40/2 and the implicit Woodbury -- ALL-f32 model
    (GAL_PC_K0_F64=0); the default mixed k=0 f64 numbers are in test_memory_cli_mixed_k0_f64."""
    env = dict(os.environ, GAL_R="300", GAL_GRADE="8,4.5,40,11", PYTHONPATH=GAL, GAL_PC_K0_F64="0")
    for k in ("GAL_PC_REFINE", "GAL_PC_ZWOOD", "GAL_GMRES_RESTART"):
        env.pop(k, None)
    r = subprocess.run([sys.executable, os.path.join(P6, "gal_pc.py"), "memory",
                        "8,14,400,8,L0,G8:4.5:40:11,Z~61.67:192", "1", "--mode", "oseen", "--dtype", "f32", "--cap", "55"],
                       env=env, capture_output=True, text=True)
    print(r.stdout)
    assert r.returncode == 0, r.stdout + r.stderr
    line = [l for l in r.stdout.splitlines() if "production:" in l][0]
    prod = float(line.split("=")[1].split("GB")[0])
    assert prod <= 53.0, line
    assert "n_out=264" in r.stdout and "x_len=2507337" in r.stdout
    import gal_newton as gn
    assert (gn.ZONE_GMRES_RESTART, gn.ZONE_DEFL_K) == (pc_new.ZONE_KRYLOV_RESTART, pc_new.ZONE_DEFL_K)
    assert gn.krylov_bytes(2507337, 40, 2) == pc_new.zone_krylov_bytes(2507337, 40, 2)


def _prod(spec, cap, extra=None):
    env = dict(os.environ, GAL_R="300", GAL_GRADE="8,4.5,40,11", PYTHONPATH=GAL, **(extra or {}))
    for k in ("GAL_PC_REFINE", "GAL_PC_ZWOOD", "GAL_GMRES_RESTART") + (() if extra and "GAL_PC_K0_F64" in extra else ("GAL_PC_K0_F64",)):
        env.pop(k, None)
    r = subprocess.run([sys.executable, os.path.join(P6, "gal_pc.py"), "memory", spec, "1", "--mode", "oseen", "--dtype", "f32",
                        "--cap", str(cap)], env=env, capture_output=True, text=True)
    line = [l for l in r.stdout.splitlines() if "production:" in l][0]
    return r.returncode, float(line.split("=")[1].split("GB")[0]), r.stdout


def test_memory_cli_mixed_k0_f64():
    """final test (2026-10-02): the f32 zone PC needs k = 0 in complex128 (GAL_PC_K0_F64, default on) -- all-f32 diverges
    with exact DtN.  Honest production numbers under that default: 61.67/192 = 56.62 GB (> 55: needs cap 58 on the 71 GB
    cgroup), 61.67/176 fits 55; the legacy all-f32 model (GAL_PC_K0_F64=0) still gives 52.98."""
    rc, g, out = _prod("8,14,400,8,L0,G8:4.5:40:11,Z~61.67:192", 55)
    assert rc == 4 and 56.0 < g < 57.5, out
    rc, g, out = _prod("8,14,400,8,L0,G8:4.5:40:11,Z~61.67:192", 58)
    assert rc == 0, out
    rc, g, out = _prod("8,14,400,8,L0,G8:4.5:40:11,Z~61.67:176", 55)
    assert rc == 0 and g <= 55.0, out
    rc, g, out = _prod("8,14,400,8,L0,G8:4.5:40:11,Z~61.67:192", 55, {"GAL_PC_K0_F64": "0"})
    assert rc == 0 and g <= 53.0, out


def test_pcmf_refuses_zone():
    import gal_core as gc
    pcmf = _load("gal_pcmf_P6", os.path.join(P6, "gal_pcmf.py"))
    C, zl, xz, xzf, Az, Af, ZS = _zone_setup("f32")
    try:
        pcmf.OseenMFPC(xz, ZS, verbose=False); raise AssertionError("no refusal")
    except NotImplementedError:
        pass


def test_memory_cli_production():
    """§11.5 memory: production f32 bm=1 PC + Krylov(60) + 2 GB <= 55 GB; single-zone M=400 does not fit."""
    env = dict(os.environ, GAL_R="300", PYTHONPATH=GAL, GAL_PC_K0_F64="0")   # final test: legacy all-f32 model here
    env.pop("GAL_PC_REFINE", None)
    r = subprocess.run([sys.executable, os.path.join(P6, "gal_pc.py"), "memory",
                        "8,14,400,8,L0,G8:4.5:40:11,Z72.5:192", "1", "--mode", "oseen", "--dtype", "f32", "--cap", "55"],
                       env=env, capture_output=True, text=True)
    print(r.stdout)
    assert r.returncode == 0, r.stdout + r.stderr
    line = [l for l in r.stdout.splitlines() if "production:" in l][0]
    prod = float(line.split("=")[1].split("GB")[0])
    assert prod <= 55.0
    assert "N_k=290017" in r.stdout and "n_out=252" in r.stdout and "x_len=2464905" in r.stdout
    r1 = subprocess.run([sys.executable, os.path.join(P6, "gal_pc.py"), "memory", "8,14,400,8,L0,G8:4.5:40:11", "1",
                         "--mode", "oseen", "--dtype", "f32", "--cap", "55"], env=env, capture_output=True, text=True)
    assert r1.returncode == 4 and float(r1.stdout.split()[0]) > 90


if __name__ == "__main__":
    for t in (test_off_bitwise, test_memory_cli_production, test_memory_cli_production_6167, test_memory_cli_mixed_k0_f64,
              test_zone_wood_implicit_equals_stored, test_pcmf_refuses_zone, test_zone_gmres_f32_and_f64,
              test_zone_threads_bitwise):
        print(t.__name__); t(); print("  ok")
