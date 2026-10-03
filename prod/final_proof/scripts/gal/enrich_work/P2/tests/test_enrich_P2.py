"""P2 tests: gal_oscquad nodes / qerr_bound, RadialBasis.quad enriched path (ENRICH_SPEC v90 acceptance #4)."""
import os, sys
import numpy as np, mpmath as mp, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(1, os.path.join(HERE, "..", "..", ".."))
import gal_oscquad as oq
from gal_basis import RadialBasis

mp.mp.dps = 40


def exact(q, om):
    """closed form: I_q = [x^q e^{iwx}/(iw)]_{-1}^{1} - q/(iw) I_{q-1}, at 120 digits."""
    if om == 0:
        return 0.0 if q % 2 else 2.0 / (q + 1)
    with mp.workdps(120):
        w = mp.mpf(om); iw = mp.mpc(0, w)
        I = (mp.expj(w) - mp.expj(-w)) / iw
        for k in range(1, q + 1):
            I = (mp.expj(w) - (-1) ** k * mp.expj(-w)) / iw - k / iw * I
        return complex(I)


@pytest.mark.parametrize("p,h,kmax", [(6, 10.0, 0.42), (11, 40.0, 1.26), (20, 60.0, 1.68), (11, 120.0, 2.1)])
def test_monomials(p, h, kmax):
    x, w = oq.nodes(7, 0.0, h, p, kmax)
    for om in (0.0, 0.5 * 1.5 * kmax * h, 1.5 * kmax * h):
        for q in range(0, 2 * p + 7):
            num = np.sum(w * x ** q * np.exp(1j * om * x))
            assert abs(num - exact(q, om)) <= 1e-14 * 2 / (q + 1), (q, om)


def _exact_mp(q, om):
    w = mp.mpf(om); iw = mp.mpc(0, w)
    I = (mp.expj(w) - mp.expj(-w)) / iw
    out = [I]
    for k in range(1, q + 1):
        I = (mp.expj(w) - (-1) ** k * mp.expj(-w)) / iw - k / iw * I
        out.append(I)
    return out


def cheb_exact(c, om):
    """int P e^{i om x}, P = sum c_i T_i, exact integer monomial coeffs of T_i, 120 digits."""
    T = [[1], [0, 1]]
    while len(T) < len(c):
        a, b = T[-1], T[-2]
        n = [0] + [2 * v for v in a]
        for i, v in enumerate(b):
            n[i] -= v
        T.append(n)
    with mp.workdps(120):
        I = _exact_mp(len(c), om)
        return complex(sum(mp.mpf(float(ci)) * sum(t * I[q] for q, t in enumerate(T[i]) if t) for i, ci in enumerate(c)))


def test_bound_dominates():
    rng = np.random.default_rng(1)
    for p, om in [(6, 5.0), (11, 30.0), (16, 80.0)]:
        D = 2 * p + 6
        for n in range(D // 2 + 1, D // 2 + 40, 4):
            xg, wg = np.polynomial.legendre.leggauss(n)
            c = rng.standard_normal(D + 1)
            P = np.polynomial.Chebyshev(c)
            sup = np.max(np.abs(P(np.linspace(-1, 1, 20001))))
            num = np.sum(wg * P(xg) * np.exp(1j * om * xg))
            ex = cheb_exact(c, om)
            assert abs(num - ex) <= oq.qerr_bound(n=n, D=D, w=om) * sup + 100 * 2.2e-16 * sup


def test_qerr_arb_and_tol():
    x, w = oq.nodes(3, 300.0, 340.0, 11, 1.26)
    B = oq.qerr_bound(3)
    assert 0 < B <= oq.TOL
    n, D, om = oq._REC[3]
    assert oq.qerr_bound(n=n - 1, D=D, w=om) > oq.TOL      # minimality
    from flint import arb
    r = arb(oq._rho_opt(n, D, om))
    v = arb(64) / 15 * r ** (D - 2 * n) * (arb(om) * (r - 1 / r) / 2).exp() / (r * r - 1)
    assert B >= float(v.upper())


def test_quad_basis_enriched_and_identity():
    b = RadialBasis([(1, 2), (2, 50), (50, 100), (100, 150)], [8, 8, 10, 9])
    r0, w0 = b.quad()
    # stub P1 attributes
    b.enrich = (40.0, {1: 0.42, 2: 0.84 + 0.01j}, 1.0); b.enr_elems = [2, 3]
    r1, w1 = b.quad()
    n = b.deg + 3
    assert np.array_equal(r1[:2 * n], r0[:2 * n])           # non-enriched elements unchanged bit-for-bit
    kmax = abs(0.84 + 0.01j)
    for f in (lambda r: r ** 3 * np.exp(1j * 1.5 * kmax * r), lambda r: np.exp(-1j * 0.42 * r) * r):
        m = (r1 >= 50)
        num = np.sum(w1[m] * f(r1[m]))
        F = lambda t: complex(f(np.array([float(t)]))[0])
        ex = complex(mp.quad(lambda t: mp.mpc(F(t)), mp.linspace(50, 150, 60)))
        assert abs(num - ex) <= 1e-12 * max(1, abs(ex))
    b.enr_elems = []
    r2, w2 = b.quad()
    assert np.array_equal(r2, r0) and np.array_equal(w2, w0)
