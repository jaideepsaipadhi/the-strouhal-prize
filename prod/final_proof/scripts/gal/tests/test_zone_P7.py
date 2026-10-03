"""ZONE P7 tests: (1) zone off => boundary rows bit-identical to the live gal_bc; (2) trace-active assert;
(3) `tables` builder at a small M_out writes k=0..K tables that cover |m| <= M_out; dry estimate formula."""
import os, sys, types, importlib.util, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# v93 integration: P7 copy == live gal_bc; reference = tests/zone_ref (pre-merge)
P7 = os.path.dirname(HERE)
LIVE = os.path.join(HERE, "zone_ref")
sys.path.insert(0, P7)                       # gal_basis etc. from the live tree
sys.path.insert(0, P7)
import gal_bc as P                             # P7 copy (first on path)
from gal_basis import RadialBasis, uniform_geometric

assert os.path.dirname(os.path.abspath(P.__file__)) == os.path.abspath(P7)


def _load_live():
    spec = importlib.util.spec_from_file_location("gal_bc_live", os.path.join(LIVE, "gal_bc.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _core(K=1, M=8, zone=None):
    b = RadialBasis(uniform_geometric(4, R=20.0), 6)
    return types.SimpleNamespace(basis=b, K=K, M=M, n=b.n, nu=2.0 / 65.0, zone=zone)


def _c(core, seed=0):
    rng = np.random.default_rng(seed)
    s = (2 * core.K + 1, 2 * core.M + 1, core.n)
    return 1e-3 * (rng.standard_normal(s) + 1j * rng.standard_normal(s))


def test_off_identical():
    L = _load_live()
    for dtn in ("symbol",):
        os.environ["GAL_DTN"] = dtn
        core = _core()
        c = _c(core)
        R0 = _c(core, 1)
        a = P.boundary_rows(core, c, R0.copy(), Omega=0.44)
        core2 = _core(); del core2.zone          # live core has no zone attribute at all
        b = L.boundary_rows(core2, c, R0.copy(), Omega=0.44)
        assert np.array_equal(a, b)
        assert np.array_equal(P.boundary_rows_dOmega(core, c, 0.44), L.boundary_rows_dOmega(core2, c, 0.44))
        os.environ.pop("GAL_DTN")


def test_trace_active_assert():
    core = _core()
    M, n = core.M, core.n
    act = np.zeros((2 * M + 1, n), bool)
    act[:, n // 2:] = True
    act[M - 2:M + 3, :] = True
    act[:, core.basis.trace_idx] = True
    core.zone = types.SimpleNamespace(act=act)
    os.environ["GAL_DTN"] = "symbol"
    P.boundary_rows(core, _c(core), _c(core, 1), Omega=0.44)       # passes
    act[M + 5, core.basis.trace_idx[1]] = False
    try:
        P.boundary_rows(core, _c(core), _c(core, 1), Omega=0.44)
        raise AssertionError("inactive trace dof not caught")
    except AssertionError as e:
        assert "trace dofs inactive" in str(e)
    core.zone = types.SimpleNamespace(act=np.ones((2 * M - 1, n), bool))
    try:
        P.assert_trace_active(core)
        raise AssertionError("band mismatch not caught")
    except AssertionError as e:
        assert "M_out" in str(e)
    os.environ.pop("GAL_DTN")


def test_tables_small_Mout():
    tmp = tempfile.mkdtemp()
    old = P.CACHE_DIR
    P.CACHE_DIR = tmp
    env = {k: os.environ.get(k) for k in ("GAL_DTN_K0", "GAL_DTN_KNZ", "GAL_DTN_KNZ_OMEGA")}
    try:
        Mo, K, R = 6, 2, 8.0
        Os = "0x1.c3d70a3d70a3dp-2"
        r = P.tables_cli(["--M", str(Mo), "--K", str(K), "--Omega", Os, "--R", str(R), "--t-meas", "10",
                          "--measure-M", "3", "--dry"])
        assert r["todo"] == [0, 1, 2]
        t0 = 10 * 2 * (Mo / 3.0) ** 1.4
        assert abs(r["total"] - t0 * (1 + 2 * 1.6)) < 1e-6 * t0
        r = P.tables_cli(["--M", str(Mo), "--K", str(K), "--Omega", Os, "--R", str(R), "--t-meas", "10",
                          "--measure-M", "3", "--procs", "1"])
        assert all(os.path.exists(f) for _, f, _ in r["plan"])
        os.environ.update(GAL_DTN_K0="arb", GAL_DTN_KNZ="arb", GAL_DTN_KNZ_OMEGA=Os)
        sv = (P._K0_FROZEN[:], P._KNZ_FROZEN[:])
        P._K0_FROZEN.clear(); P._KNZ_FROZEN.clear()          # test-only: the modes are frozen per process
        cl = P.Closure(Mo, R=R, Re=65.0)
        files = P.assert_tables_cover(cl, Mo, K)
        assert len(files) == K + 1
        r = P.tables_cli(["--M", str(Mo), "--K", str(K), "--Omega", Os, "--R", str(R), "--t-meas", "1",
                          "--measure-M", "3", "--dry"])
        assert r["todo"] == [] and r["total"] == 0
        try:
            P.assert_tables_cover(cl, Mo + 1, K)
            raise RuntimeError
        except AssertionError:
            pass
    finally:
        P.CACHE_DIR = old
        if "sv" in dir():
            P._K0_FROZEN[:] = sv[0]; P._KNZ_FROZEN[:] = sv[1]
        for k, v in env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


if __name__ == "__main__":
    for f in (test_off_identical, test_trace_active_assert, test_tables_small_Mout):
        f(); print("ok", f.__name__)
