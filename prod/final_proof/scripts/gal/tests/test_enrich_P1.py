"""P1 tests (ENRICH_SPEC v91: PU enrichment, global phase, boundary ramps; s5 items 2, 3, 5 + legacy invariance).
python3 tests/test_enrich_P1.py"""
import importlib.util, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.dirname(HERE)
sys.path.insert(0, GAL)
import gal_basis as GB
spec0 = importlib.util.spec_from_file_location("gal_basis_ref", os.path.join(HERE, "enrich_ref", "gal", "gal_basis.py"))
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


def _slots(B):
    """expected v91 slot order: per enriched e ascending: [shared left vertex (3) | left ramp (3)], bubbles, [right ramp]"""
    es = set(B.enr_elems); out = []
    for e in B.enr_elems:
        if e - 1 in es:
            out += [B.enrich_vidx[(e, q)] for q in range(3)]
        else:
            out += [B.enrich_ridx[(e, q)] for q in range(3)]
        out += [B.enrich_idx[(e, n)] for n in range(B.p[e] - 5)]
        if e + 1 not in es:
            out += [B.enrich_ridx[(e + 1, q)] for q in range(3)]
    return out


def test_rule():
    el, pp = graded()
    for kap in (0.42, -0.42):                           # v91 (c): width rule uses |Re kappa_1|
        for minw in (1.0, 0.5):
            B = RB(el, pp, enrich=(100.0, {1: kap}, minw, None))
            E = len(el)
            exp = [e for e, (a, b) in enumerate(el) if a >= 100 - 1e-12 and (b - a) * 0.42 / (2 * np.pi) >= minw
                   and e != E - 1 and pp[e] >= 6]
            assert B.enr_elems == exp and (E - 1) not in B.enr_elems
            nv = sum(1 for e in exp if e - 1 in exp)
            nruns = sum(1 for e in exp if e - 1 not in exp)
            assert B.n_enr == sum(pp[e] - 5 for e in exp) + 3 * nv + 6 * nruns and B.n == B.n_poly + B.n_enr
            assert B.enr_slice == slice(B.n_poly, B.n)
            assert _slots(B) == list(range(B.n_poly, B.n))
            Bd = RB(el, pp, enrich=(100.0, {1: kap}, minw))        # default bubble cap nb = 0 (v91 (b))
            assert Bd.enr_nb == 0 and Bd.n_enr == 3 * nv + 6 * nruns and not Bd.enrich_idx
            if minw == 1.0:
                assert exp == []        # h=11 < 2pi/0.42 = 14.96: nothing enriched at default minw
            else:
                assert len(exp) > 10
    B = RB([(1, 50), (50, 120), (120, 200), (200, 300)], [9, 9, 5, 9], lift_delta=DELTA,
           enrich=(50.0, {1: 0.42}, 1.0))
    assert B.enr_elems == [1, 3] and B.lift_elem == 4


def _B():
    return RB([(1, 50), (50, 120), (120, 200), (200, 300)], [9, 10, 8, 9], lift_delta=DELTA,
              enrich=(50.0, {1: -0.42 + 0.01j, 3: -1.3}, 1.0, None))


def test_C2_nodes():
    """region-boundary vertices: every enrichment column vanishes with 2 derivatives; interior (shared) vertices:
    each enrichment column is C^2 across the node; trace node untouched."""
    B = _B()
    sl = B.enr_slice
    es = set(B.enr_elems)
    for k in (1, 2, 3, -2):
        for i in range(1, len(B.nodes)):
            x = B.nodes[i]
            for d in range(3):
                L = B.eval(np.array([np.nextafter(x, -np.inf)]), d, k)[0, sl]
                R_ = B.eval(np.array([x]), d, k)[0, sl]
                sc = max(1.0, np.abs(B.eval(np.linspace(x - 5, min(x + 5, 300), 50), d, k)[:, sl]).max())
                assert np.abs(L - R_).max() < 1e-11 * sc, (k, i, d, np.abs(L - R_).max())
                if not ((i - 1) in es and i in es):              # not interior to the region
                    assert np.abs(R_).max() < 1e-12 * sc and np.abs(L).max() < 1e-12 * sc, (k, i, d)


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
                fd = (-B.eval(r + 2 * h, d, k) + 8 * B.eval(r + h, d, k) - 8 * B.eval(r - h, d, k)
                      + B.eval(r - 2 * h, d, k)) / (12 * h)
                ex = B.eval(r, d + 1, k)
                cols = [j for j, _ in B.enr_local[e]]
                err = (np.abs(fd - ex)[:, cols].max(0) / np.abs(ex[:, cols]).max(0)).max()
                assert err < 1e-8, (e, k, d, err)
            # closed form, d=0: bubble slot = e^{i kap (r - r_e)} B_n(xi)  (GLOBAL phase, v91)
            xi = (2 * r - a - b) / (b - a)
            j = B.enrich_idx[(e, 1)]
            assert np.allclose(B.eval(r, 0, k)[:, j], np.exp(1j * kap * (r - B.enr_r0)) * GB._bubble(1, xi, 0), rtol=1e-13)
    r = np.linspace(1, 300, 401)
    assert B.kappa(2) == 2 * B.kappa(1) and B.kappa(3) == -1.3
    for d in range(5):
        for k in (1, 2, 3):
            assert np.array_equal(B.eval(r, d, -k), np.conj(B.eval(r, d, k)))
        assert np.abs(B.eval(r, d, 0)[:, sl]).max() == 0 and np.abs(B.eval(r, d)[:, sl]).max() == 0
        A = B.eval_all(r, d)
        assert A.shape == (4, len(r), B.n)
        for k in range(4):
            assert np.allclose(A[k], B.eval(r, d, k), rtol=1e-13, atol=0)
        assert np.array_equal(B.eval(r, d, 1)[:, :B.n_poly], B.eval(r, d)[:, :B.n_poly])
        assert np.array_equal(B.eval_coeffs(np.ones(B.n), r, d, 2), B.eval(r, d, 2) @ np.ones(B.n))
    # trace rows: enrichment columns exactly zero at R (lift element unenriched)
    for d in range(3):
        assert np.abs(B.eval(np.array([300.0]), d, 1)[0, sl]).max() == 0


def test_projection():
    """s5 item 5 (v91, now attainable): generic e^{i kappa r} * smooth envelope on the far region (graded h=25 elements,
    lift element): <=1e-10 with PU enrichment vs >=1e-4 without, same p."""
    el = [(1, 50), (50, 100)] + [(100 + 25 * i, 125 + 25 * i) for i in range(8)]
    kap = -0.42
    B0 = RB(el, 10, lift_delta=DELTA)

    def f(r):
        x = np.clip((r - 100) / 30, 0, None)
        return np.exp(1j * kap * r) * (1 + 0.5 * np.sin(r / 40)) / np.sqrt(r) * (1 - np.exp(-x * x)) ** 3

    rr = np.linspace(100, 300, 4000)
    sc = np.abs(f(rr)).max()
    e0 = np.abs(B0.eval(rr) @ B0.project(f) - f(rr)).max() / sc
    assert e0 >= 1e-4, e0
    # nb = None (all bubbles): <= 1e-10 (spec target);  default nb = 0 (stable, v91 (b)): >= 1e3x better than poly
    for nb, tol in ((None, 1e-10), (0, 1e-3 * e0)):
        Be = RB(el, 10, lift_delta=DELTA, enrich=(100.0, {1: kap}, 1.0, nb))
        for st in (False, True):
            e1 = np.abs(Be.eval(rr, 0, 1) @ Be.project(f, k=1, stable=st) - f(rr)).max() / sc
            print("nb", nb, "stable", st, "err %.1e (poly %.1e)" % (e1, e0))
            assert e1 <= tol, (nb, st, e1, e0)
    Be = RB(el, 10, lift_delta=DELTA, enrich=(100.0, {1: kap}, 1.0, None))
    assert np.allclose(Be.project(lambda r: np.conj(f(r)), k=-1), np.conj(Be.project(f, k=1)), atol=1e-9 * np.abs(Be.project(f, k=1)).max())
    g = lambda r: np.sin(r / 30) / r
    cn = Be.project(g)
    assert np.abs(cn[Be.enr_slice]).max() == 0
    rr = np.linspace(1, 300, 2000)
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
