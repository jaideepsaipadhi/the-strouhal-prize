import os, sys, numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import gal_fourier as gf, gal_basis as gb

@pytest.mark.parametrize("K,M,par", [(0, 5, -1), (3, 4, -1), (4, 6, 1), (8, 14, -1)])
def test_mrows(K, M, par):
    rng = np.random.default_rng(0)
    rows = gf.fixS_mrows(K, M, par)
    assert len(rows) == gf.fixS_dim(K, M, par)
    for m0 in range(M + 1):     # pack a c living only on |m|=m0: nonzero rows have m0
        c = np.zeros((2*K+1, 2*M+1), complex)
        c[:, M+m0] = rng.standard_normal(2*K+1) + 1j*rng.standard_normal(2*K+1)
        c[:, M-m0] = rng.standard_normal(2*K+1) + 1j*rng.standard_normal(2*K+1)
        c = gf.P_S(gf.make_real(c), par)
        x = gf.pack(c, par)
        assert np.all(x[rows != m0] == 0)
    # count check
    for Mi in range(1, M):
        assert (rows <= Mi).sum() == gf.fixS_dim(K, Mi, par)

def test_basis():
    nodes = np.linspace(1, 50, 8)
    B = gb.RadialBasis(list(zip(nodes[:-1], nodes[1:])), 8, lift_delta=0.5)
    assert B.node_index(nodes[3]) == 3
    with pytest.raises(ValueError):
        B.node_index(nodes[3] + 1e-6)
    rd = nodes[3]
    for (i, q), j in B.vertex_idx.items():
        a, b = B.support(j)
        assert a == B.nodes[max(i-1, 0)] and b == B.nodes[min(i+1, len(B.nodes)-1)]
    for (e, n), j in B.bubble_idx.items():
        assert B.support(j) == B.elems[e]
    nout = sum(B.support(j)[0] >= rd - 1e-12 for j in range(B.n))
    E_out = sum(a >= rd for a, b in B.elems)
    nodes_out = sum(r > rd for r in B.nodes)
    assert nout == sum(B.p[e]-5 for e in range(len(B.elems)) if B.elems[e][0] >= rd) + 3*nodes_out
