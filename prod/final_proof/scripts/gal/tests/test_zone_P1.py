import os, sys
# v93 integration: staged copy -> live gal/, "live" reference -> tests/zone_ref (pre-merge originals)
H = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(H), os.path.abspath(os.path.join(H, "../../.."))]
import numpy as np, pytest
import gal_fourier as gf, gal_core as g
from gal_zone import ZoneLayout, zone_bounds, fixS_mrows

PROD = '8,14,400,8,L0,G8:4.5:40:11'


@pytest.fixture(scope="module")
def pb():
    old = g.RDOM; g.RDOM = 300.0               # v93 integration: no GAL_R env leak into later test modules
    try:
        return g.make_basis(PROD)
    finally:
        g.RDOM = old


@pytest.mark.parametrize("rd,nout", [(72.5, 252), (61.666666666666664, 264)])
def test_prod_counts(pb, rd, nout):
    r = pb.nodes[int(np.argmin(np.abs(np.array(pb.nodes) - rd)))]
    z = ZoneLayout(pb, 8, r, 192, 400)
    assert pb.n == 481 and z.n_out == nout
    assert (z.elem_M == 192).sum() == z.i_d and (z.elem_M == 400).sum() == 40 - z.i_d
    for q in range(3):
        j = pb.vertex_idx[(z.i_d, q)]
        assert z.act[400 + 193, j] == False and z.act[400 - 400, j] == False and z.act[400 + 192, j]
        assert z.act[400 + 193, pb.vertex_idx[(z.i_d + 1, q)]]
    assert all(z.act[400 + 300, pb.trace_idx])
    assert z.act.sum() == (2 * 192 + 1) * 481 + 2 * 208 * nout
    if nout == 252:
        assert z.x_len == 2464905


def test_mrows():
    K, M = 3, 5
    c = np.zeros((7, 11), complex);
    for m in range(-M, M + 1):
        c[:, m + M] = abs(m) + 0.5
    # pack a field whose value encodes |m| (S/reality agnostic check via unpack of indicator rows)
    mr = fixS_mrows(K, M)
    for i in range(len(mr)):
        x = np.zeros(len(mr)); x[i] = 1
        cc = gf.unpack(x, K, M)
        ms = np.nonzero(np.abs(cc).sum(0))[0] - M
        assert set(np.abs(ms)) == {mr[i]}


def _rand_fixS(K, M, n, seed=0):
    rng = np.random.default_rng(seed)
    return gf.unpack(rng.standard_normal((gf.fixS_dim(K, M), n)), K, M)


@pytest.fixture(scope="module")
def tiny():
    b = g.make_basis('6,10,24,2,G40:15')
    return b, ZoneLayout(b, 2, b.nodes[int(np.argmin(np.abs(np.array(b.nodes) - 60)))], 12, 24)


def test_roundtrip(tiny):
    b, z = tiny
    c = z.mask(_rand_fixS(2, 24, b.n))
    v = z.pack(c)
    assert v.shape == (z.x_len - 1,)
    c2 = z.unpack(v)
    assert np.array_equal(c2, c)
    assert np.array_equal(z.pack(c2), v)
    assert np.max(np.abs(c2 - gf.make_real(c2))) < 1e-15
    assert gf.S_defect(c2) < 1e-15
    assert np.all(c2[:, ~z.act] == 0)
    with pytest.raises(ValueError):
        z.unpack(np.zeros(z.L + 1))


def test_xlen_formula(tiny):
    b, z = tiny
    assert z.x_len == gf.fixS_dim(2, 12) * b.n + (gf.fixS_dim(2, 24) - gf.fixS_dim(2, 12)) * z.n_out + 1
    assert z.n_m(12) == b.n and z.n_m(-13) == z.n_out and np.array_equal(z.idx(20), z.out_idx)
    assert z.zone_of_point(z.r_d) == 0 and z.zone_of_point(z.r_d + 1e-9) == 1


def test_refusals(tiny):
    b, z = tiny
    for rd in (1.0, b.nodes[-1], 60.1, b.nodes[1]):
        with pytest.raises(ValueError):
            zone_bounds(b, rd)
    with pytest.raises(ValueError):
        ZoneLayout(b, 2, z.r_d, 24, 24)
    with pytest.raises(ValueError):
        ZoneLayout(b, 2, z.r_d, 0, 24)
