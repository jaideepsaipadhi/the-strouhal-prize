"""ZONE_SPEC P3 acceptance (sec.11 test 3) + off-path bit-identity."""
import os, sys
import numpy as np
import pytest

# v93 integration: staged copy -> live gal/, "live" reference -> tests/zone_ref (pre-merge originals)
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # gal/
GAL = os.path.join(HERE, "tests", "zone_ref")
sys.path[:0] = [HERE]
import gal_fourier as gf
import gal_core as gc
from gal_basis import RadialBasis
assert os.path.dirname(os.path.abspath(gc.__file__)) == HERE
from gal_zone import ZoneLayout

K, M_IN, M_OUT = 2, 4, 9


def _basis():
    nodes = [1.0, 1.6, 2.5, 4.0, 7.0, 12.0, 20.0, 30.0]
    return RadialBasis(list(zip(nodes[:-1], nodes[1:])), 7)


def _rand_c(rng, Kc, Mc, n, act=None):
    c = rng.standard_normal((2 * Kc + 1, 2 * Mc + 1, n)) + 1j * rng.standard_normal((2 * Kc + 1, 2 * Mc + 1, n))
    c = gf.P_S(gf.make_real(c)) if hasattr(gf, "make_real") else gf.P_S(0.5 * (c + np.conj(c[::-1, ::-1])))
    if act is not None:
        c[:, ~act] = 0
    return c * 1e-2


@pytest.fixture(scope="module")
def cores():
    b = _basis()
    zl = ZoneLayout(b, K, 4.0, M_IN, M_OUT)
    return b, zl, gc.Core(b, K, M_OUT), gc.Core(b, K, M_OUT, zone=zl)


def test_off_bit_identical():
    """Core.zone None: residual through the P3 file == live gal_core, bitwise."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("gal_core_live", os.path.join(GAL, "gal_core.py"))
    live = importlib.util.module_from_spec(spec); spec.loader.exec_module(live)
    b = _basis()
    rng = np.random.default_rng(1)
    c = _rand_c(rng, K, 5, b.n)
    for bc in (False, True):
        A = gc.Core(b, K, 5).residual(c, 0.9, bc_rows=bc)
        B = live.Core(b, K, 5).residual(c, 0.9, bc_rows=bc)
        assert gc.Core(b, K, 5).zone is None
        assert np.array_equal(A, B)


@pytest.mark.parametrize("bc", [False, True])
def test_zone_equals_single_restricted(cores, bc):
    b, zl, C1, Cz = cores
    rng = np.random.default_rng(2)
    c = _rand_c(rng, K, M_OUT, b.n, zl.act)
    R1 = C1.residual(c, 0.9, bc_rows=bc)
    Rz = Cz.residual(c, 0.9, bc_rows=bc)
    assert np.all(Rz[:, ~zl.act] == 0)
    err = np.max(np.abs(Rz - np.where(zl.act, R1, 0))) / np.max(np.abs(R1[:, zl.act]))
    assert err <= 1e-13, err
    # P_S equivariance / reality of the zone residual
    assert np.max(np.abs(gf.P_S(Rz) - Rz)) <= 3e-16 * max(1.0, np.max(np.abs(Rz))) * 10


def test_inner_unaffected_by_outer_only_modes(cores):
    """Changing outer-only coefficients leaves inner-zone momentum (and rows of inner-only functions) unchanged."""
    b, zl, C1, Cz = cores
    rng = np.random.default_rng(3)
    c = _rand_c(rng, K, M_OUT, b.n, zl.act)
    c2 = c.copy()
    mo = np.abs(gf.mvec(M_OUT)) > M_IN
    d = _rand_c(rng, K, M_OUT, b.n, zl.act)
    c2[:, mo] += d[:, mo]
    r = Cz.rq[Cz.rq < zl.r_d][:20]
    F1 = Cz.momentum(c, 0.9, r, zone=0); F2 = Cz.momentum(c2, 0.9, r, zone=0)
    assert all(np.array_equal(a, bb) for a, bb in zip(F1, F2))
    R1 = Cz.residual(c, 0.9, bc_rows=False); R2 = Cz.residual(c2, 0.9, bc_rows=False)
    loc = np.flatnonzero(np.all(Cz.pa == 0, 0) & np.all(Cz.pb == 0, 0))   # pressure-free (local) test functions
    # rows of functions supported strictly inside [1, r_d - h] see only inner quadrature
    lo = [j for j in loc if all(e < zl.i_d - 1 for e in range(len(b.elems)) if j in {q for q, _ in b._pieces[e]})]
    assert np.array_equal(R1[:, :, lo], R2[:, :, lo])


def test_grids(cores):
    b, zl, C1, Cz = cores
    assert Cz.zone_grid(0) == gf.dealias_sizes(K, M_IN, K, M_IN, K, M_IN)
    assert Cz.zone_grid(1) == gf.dealias_sizes(K, M_OUT, K, M_OUT, K, M_OUT)
    for s, e, z in Cz._zchunks:
        assert np.all((Cz.rq[s:e] > zl.r_d) == bool(z))


def test_pack_roundtrip_len(cores, monkeypatch):
    b, zl, C1, Cz = cores
    key = "ZTEST"
    monkeypatch.setitem(gc._CACHE, gc.size_str("3,6,3,2") + "|Re=%g|env_lift=%d" % (gc.RE, gc._env_lift()), Cz)
    sz = "3,6,3,2"
    rng = np.random.default_rng(4)
    c = _rand_c(rng, K, M_OUT, b.n, zl.act)
    x = gc.pack_x(c, 0.9, sz)
    assert len(x) == gc.x_len(sz) == zl.x_len
    c2, Om = gc.unpack_x(x, sz)
    assert Om == 0.9 and np.max(np.abs(c2 - c)) < 1e-15
    y = gc.residual(x, sz)
    assert len(y) == zl.x_len
    with pytest.raises(ValueError):
        gc.unpack_x(x[:-2], sz)


def test_zone_with_forcing(cores):
    b, zl, C1, Cz = cores
    c = _rand_c(np.random.default_rng(5), K, M_OUT, b.n, zl.act)
    f = lambda T, TH, RR: (np.cos(T + 7 * TH) / RR ** 2 + np.sin(2 * TH), np.sin(T - 6 * TH) / RR)
    R1 = C1.residual(c, 0.9, f=f, bc_rows=False); Rz = Cz.residual(c, 0.9, f=f, bc_rows=False)
    err = np.max(np.abs(Rz - np.where(zl.act, R1, 0))) / np.max(np.abs(R1[:, zl.act]))
    assert err <= 1e-13, err
