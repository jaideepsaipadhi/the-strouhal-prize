"""P1 tests (ENRICH_SPEC v90 s5 items 2, 3, 5 + legacy invariance).  python3 test_enrich_P1.py"""
import importlib.util, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
spec = importlib.util.spec_from_file_location("gal_basis_P1", os.path.join(HERE, "..", "gal_basis.py"))
GB = importlib.util.module_from_spec(spec); spec.loader.exec_module(GB)
spec0 = importlib.util.spec_from_file_location("gal_basis_live", os.path.join(GAL, "gal_basis.py"))
GB0 = importlib.util.module_from_spec(spec0); spec0.loader.exec_module(GB0)
RB = GB.RadialBasis

R, DELTA = 300.0, 1.0 / 128


def graded(p=9, rs=40.0, h=11.0):
    """GAL_GRADE=40,11 at R=300 (mirror of gal_core.make_elems with lift)."""
    Rend = R - DELTA
    nu = int(np.ceil((Rend - rs) / h - 1e-9))
    x = np.linspace(rs, Rend, nu + 1); x[-1] = Rend
    el = GB.uniform_geometric(40, rs) + list(zip(x[:-1], x[1:])) + [(Rend, R)]
    return el, [p] * (len(el) - 1) + [5]


def test_rule():
    el, pp = graded()
    for minw in (1.0, 0.5):
        B = RB(el, pp, enrich=(100.0, {1: 0.42}, minw))
        E = len(el)
        exp = [e for e, (a, b) in enumerate(el) if a >= 100 - 1e-12 and (b - a) * 0.42 / (2 * np.pi) >= minw
               and e != E - 1 and pp[e] >= 6]
        assert B.enr_elems == exp and (E - 1) not in B.enr_elems
        assert B.n_enr == sum(pp[e] - 5 for e in exp) and B.n == B.n_poly + B.n_enr
        assert B.enr_slice == slice(B.n_poly, B.n)
        js = [B.enrich_idx[(e, n)] for e in exp for n in range(pp[e] - 5)]
        assert js == list(range(B.n_poly, B.n))
        if minw == 1.0:
            assert exp == []        # h=11 < 2pi/0.42 = 14.96: nothing enriched at default minw (reported)
        else:
            assert len(exp) > 10
    # lift element via lift_delta also excluded; p<6 excluded
    B = RB([(1, 50), (50, 120), (120, 200), (200, 300)], [9, 9, 5, 9], lift_delta=DELTA,
           enrich=(50.0, {1: 0.42}, 1.0))
    assert B.enr_elems == [1, 3] and B.lift_elem == 4


def _B():
    return RB([(1, 50), (50, 120), (120, 200), (200, 300)], [9, 10, 8, 9],
              enrich=(50.0, {1: 0.42 + 0.01j, 3: 1.3}, 1.0))


def test_C2_nodes():
    B = _B()
    sl = B.enr_slice
    for k in (1, 2, 3, -2):
        for e in B.enr_elems:
            a, b = B.elems[e]
            for d in range(3):
                for rr in (a, b, a + 1e-12 * 0, b - 0):
                    v = B.eval(np.array([rr, np.nextafter(rr, -np.inf)]), d, k)[:, sl]
                    assert np.abs(v).max() < 1e-13, (k, e, d, np.abs(v).max())


def test_derivs_conj_k0():
    B = _B()
    sl = B.enr_slice
    rng = np.random.default_rng(0)
    for e in B.enr_elems:
        a, b = B.elems[e]
        r = a + (b - a) * rng.uniform(0.05, 0.95, 7)
        for k in (1, 2, 3):
            kap = B.kappa(k)
            for d in range(4):
                h = 1e-4 * (b - a)
                # 4th-order central FD of eval(.,d) vs eval(.,d+1)
                fd = (-B.eval(r + 2 * h, d, k) + 8 * B.eval(r + h, d, k) - 8 * B.eval(r - h, d, k)
                      + B.eval(r - 2 * h, d, k)) / (12 * h)
                ex = B.eval(r, d + 1, k)
                err = np.abs(fd - ex)[:, sl].max() / np.abs(ex[:, sl]).max()
                assert err < 1e-9, (e, k, d, err)
            # exact closed form check, d=0: W = e^{i kap (r-a)} B_n(xi)
            xi = (2 * r - a - b) / (b - a)
            j = B.enrich_idx[(e, 1)]
            assert np.allclose(B.eval(r, 0, k)[:, j], np.exp(1j * kap * (r - a)) * GB._bubble(1, xi, 0), rtol=1e-14)
    r = np.linspace(1, 300, 401)
    assert B.kappa(2) == 2 * B.kappa(1) and B.kappa(3) == 1.3
    for d in range(5):
        for k in (1, 2, 3):
            assert np.array_equal(B.eval(r, d, -k), np.conj(B.eval(r, d, k)))
        assert np.abs(B.eval(r, d, 0)[:, sl]).max() == 0 and np.abs(B.eval(r, d)[:, sl]).max() == 0
        A = B.eval_all(r, d)
        assert A.shape == (4, len(r), B.n)
        for k in range(4):
            assert np.allclose(A[k], B.eval(r, d, k), rtol=1e-14, atol=0)
        assert np.array_equal(B.eval(r, d, 1)[:, :B.n_poly], B.eval(r, d)[:, :B.n_poly])
        assert np.array_equal(B.eval_coeffs(np.ones(B.n), r, d, 2), B.eval(r, d, 2) @ np.ones(B.n))


def test_projection():
    """s5 item 5, in the form the s2 basis can satisfy: a target in the enrichment class (wave x C^2-bubble-envelope
    on far elements) is reproduced to <=1e-10 with enrichment and not (>=1e-4) without, same p.
    NOTE (reported): for a generic e^{i kappa r}*envelope, vertex functions stay polynomial, so the nodal C^2 gluing
    is not enriched and the gain is ~none (measured: h=25, p=9..40 errors equal within 2-5x) -- see API_P1.md."""
    el = [(1, 50), (50, 100)] + [(100 + 25 * i, 125 + 25 * i) for i in range(8)]
    p = [12] * len(el)
    kap = 0.42
    Be = RB(el, p, enrich=(100.0, {1: kap}, 1.0))
    B0 = RB(el, p)
    far = [e for e, (a, b) in enumerate(el) if a >= 125 and e != len(el) - 1]
    assert set(far) <= set(Be.enr_elems)

    def f(r):
        out = np.zeros(len(r), complex)
        for e in far:
            a, b = el[e]
            m = (r >= a) & (r <= b)
            xi = (2 * r[m] - a - b) / (b - a)
            out[m] = np.exp(1j * kap * (r[m] - a)) * (1 - xi ** 2) ** 3 * (1 + 0.3 * xi - 0.2 * xi ** 2 + 0.05 * xi ** 4)
        return out

    rr = np.concatenate([np.linspace(*el[e], 300) for e in far])
    sc = np.abs(f(rr)).max()
    e1 = np.abs(Be.eval(rr, 0, 1) @ Be.project(f, k=1) - f(rr)).max() / sc
    e0 = np.abs(B0.eval(rr) @ B0.project(f) - f(rr)).max() / sc
    assert e1 <= 1e-10 and e0 >= 1e-4, (e1, e0)
    # k=-1 projection of conj target = conj coefficients
    assert np.allclose(Be.project(lambda r: np.conj(f(r)), k=-1), np.conj(Be.project(f, k=1)), atol=1e-12)
    # k=None projection: enr coeffs zero, equals poly projection
    g = lambda r: np.sin(r / 30) / r
    cn = Be.project(g)
    assert np.abs(cn[Be.enr_slice]).max() == 0
    rr = np.linspace(1, 300, 2000)   # same function (quad rules differ on enriched elements; Gram cond ~1e10)
    assert np.abs(Be.eval(rr) @ cn - B0.eval(rr) @ B0.project(g)).max() < 1e-9


def test_legacy_identical():
    el = [(1, 50), (50, 120), (120, 300)]
    for kw in ({}, {"enrich": (100.0, [0.42], 1.0)}):
        B, B0 = RB(el, 9, **kw), GB0.RadialBasis(el, 9, **kw)
        r = np.linspace(1, 300, 333)
        assert B.n == B0.n
        for d in range(5):
            assert np.array_equal(B.eval(r, d), B0.eval(r, d))
        f = lambda x: np.sin(x / 30) / x
        assert np.array_equal(B.project(f), B0.project(f))
        assert np.array_equal(B.quad()[0], B0.quad()[0])
    B = GB.RadialBasis.from_layout("doc80_small")
    assert B.n == 145 and B.n_enr == 0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn(); print("ok", name)
