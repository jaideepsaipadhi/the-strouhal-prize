"""P7 (ENRICH_SPEC acceptance 10): border rows have exactly-zero enrichment columns; drag unchanged for zero enr coeffs."""
import os, sys
import numpy as np
import pytest
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(1, os.path.abspath(os.path.join(os.path.dirname(__file__), "../../..")))
import gal_bc

NP, NE = 12, 5


class Mock:
    """poly basis with random node values; enrichment cols = leak (0 by default) at nodes, random elsewhere."""
    def __init__(self, enr=True, leak=0.0):
        rng = np.random.default_rng(1)
        self.P = rng.standard_normal((4, NP))
        self.n_poly, self.n_enr = NP, (NE if enr else 0)
        self.n = NP + self.n_enr
        self.enr_slice = slice(NP, self.n)
        self.nodes = np.array([1.0, 50.0, 300.0])
        self.trace_idx = np.array([NP - 3, NP - 2, NP - 1])
        self.leak = leak

    def eval(self, r, d=0, k=None):
        out = np.zeros((1, self.n), complex)
        out[0, :NP] = self.P[d] * (1 + 0.1 * r[0] / 300)
        if self.n_enr and k not in (None, 0):
            out[0, NP:] = self.leak * np.exp(1j * k)
        return out if self.n_enr else out.real


def _c(b, K=2, M=3, enr_zero=True):
    rng = np.random.default_rng(2)
    c = rng.standard_normal((2 * K + 1, 2 * M + 1, b.n)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, b.n))
    if enr_zero and b.n_enr:
        c[..., b.n_poly:] = 0
    return c


def test_trace_matches_poly_and_drag_unchanged():
    be, bp = Mock(True), Mock(False)
    ce = _c(be, enr_zero=False)
    cp = ce[..., :NP]
    for r0 in (1.0, 300.0):
        np.testing.assert_allclose(gal_bc.trace_coeffs(be, ce, r0), gal_bc.trace_coeffs(bp, cp, r0), rtol=1e-14, atol=1e-14)
    Fe, Fp = gal_bc.drag_functional(be, ce), gal_bc.drag_functional(bp, cp)
    np.testing.assert_allclose(Fe[0], Fp[0], rtol=1e-14)


def test_leak_asserts():
    b = Mock(True, leak=1e-6)
    with pytest.raises(AssertionError):
        gal_bc.trace_coeffs(b, _c(b), 300.0)


def test_border_vectors_zero():
    b = Mock(True, leak=1e-16)
    row = gal_bc._node_row(b, 1.0, 3, k=1)
    assert not np.any(row[b.enr_slice])
    U = np.zeros((3, b.n)); U[:, NP + 1] = 1
    with pytest.raises(AssertionError):
        gal_bc.assert_border_enr_zero(U, b)


def test_real_basis_if_available():
    p1 = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../P1"))
    sys.path.insert(0, p1)
    try:
        import gal_basis
        import inspect
        if "k" not in inspect.signature(gal_basis.RadialBasis.eval).parameters:
            pytest.skip("P1 eval(k) not landed")
    finally:
        sys.path.remove(p1)
    pytest.skip("integration covered by P1/P4 tests once merged")
