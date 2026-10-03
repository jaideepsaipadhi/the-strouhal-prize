"""v89 radial wave enrichment (ENRICH.md).  python3 -m pytest tests/test_enrich.py"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import numpy as np
from gal_basis import RadialBasis

KAP = 0.4391


def _fit_err(B, f):
    rq, wq = B.quad(2 * B.deg + 6)
    V = B.eval(rq, 0); W = np.sqrt(wq * rq)
    c = np.linalg.lstsq(V * W[:, None], f(rq) * W, rcond=None)[0]
    rt = np.linspace(B.nodes[0], B.nodes[-1], 4001)
    return np.max(np.abs(B.eval(rt, 0) @ c - f(rt))) / np.max(np.abs(f(rt)))


def test_manufactured_wave():
    """e^{i kappa r} * smooth on ONE wide element [100, 300] (~14 wavelengths): with/without enrichment.
    (i) amplitude = degree-6 polynomial x (r-100)^3 (300-r)^3 (in the enriched span at p = 12): ~1e-13;
    (ii) smooth non-polynomial amplitude r^-1/2 e^{-((r-200)/400)^2} (r-100)^3 (300-r)^3: spectral in p."""
    el = [(100.0, 300.0)]
    bub = lambda r: ((r - 100) * (300 - r) / 1e4) ** 3
    f1 = lambda r: np.exp(1j * KAP * r) * bub(r) * np.polyval([0.3, -1, 0.5, 2, -0.7, 1.1, 0.2], (r - 200) / 100)
    f2 = lambda r: np.exp(1j * KAP * r) * bub(r) * (r / 300.0) ** -0.5 * np.exp(-((r - 200) / 400) ** 2)
    e0, e1 = _fit_err(RadialBasis(el, 12), f1), _fit_err(RadialBasis(el, 12, enrich=(100.0, [KAP], 1.0)), f1)
    print(f"(i) p=12: plain {e0:.2e}  enriched {e1:.2e}")
    assert e1 < 1e-11 and e0 > 1e-2
    prev = 1.0
    for p in (12, 16, 20, 24):
        e0 = _fit_err(RadialBasis(el, p), f2)
        e1 = _fit_err(RadialBasis(el, p, enrich=(100.0, [KAP], 1.0)), f2)
        print(f"(ii) p={p}: plain {e0:.2e}  enriched {e1:.2e}")
        assert e1 < prev and e0 > 1e-3
        prev = e1
    assert prev < 1e-11
    e0 = _fit_err(RadialBasis(el, 2 * 24 - 5), f2); print(f"(ii) plain p=43 (same dofs as enriched p=24): {e0:.2e}"); assert e0 > 1e3 * prev


def test_derivs_and_c2():
    B = RadialBasis([(1, 50), (50, 120), (120, 300)], 9, enrich=(40.0, [KAP, 2 * KAP + 0.02j], 1.0))
    assert B.enrich_idx and B.n > RadialBasis([(1, 50), (50, 120), (120, 300)], 9).n
    js = sorted(B.enrich_idx.values())
    r = np.array([60.0, 77.7, 200.3]); h = 1e-4
    for d in range(3):
        fd = (B.eval(r + h, d) - B.eval(r - h, d)) / (2 * h)
        an = B.eval(r, d + 1)
        assert np.max(abs(fd - an)[:, js]) < 1e-6 * max(1, np.max(abs(an[:, js])))
    for d in range(3):   # C^2: vanish with 2 derivatives at every node
        assert np.max(abs(B.eval(np.array(B.nodes), d)[:, js])) < 1e-12


def test_quadrature_converged():
    B = RadialBasis([(1, 40), (40, 300)], 10, enrich=(40.0, [KAP], 1.0))
    def gram(n):
        rq, wq = B.quad(n); V = B.eval(rq, 2); return (V.T * (wq * rq)) @ V
    G1, G2 = gram(2 * B.deg + 6), gram(2 * B.deg + 40)
    assert np.max(abs(G1 - G2)) < 1e-11 * np.max(abs(G2))


def test_short_elements_skipped():
    B = RadialBasis([(1, 40), (40, 45), (45, 300)], 9, enrich=(40.0, [KAP], 1.0))
    assert {e for e, *_ in B.enrich_idx} == {2}


def test_jac_consistency_enriched():
    """gal_jac vs FD of gal_core.residual on an enriched tiny size (incl. boundary rows + dOmega column)."""
    import gal_core as gc, gal_jac as J, gal_fourier as gf
    S = "3,8,3,2,W10:0.4391:0.9+0.02j"
    C = gc._core_for(S)
    assert C.basis.enrich_idx, "tiny size must actually be enriched"
    rng = np.random.default_rng(1)
    def rc(amp=0.3):
        sh = (2 * C.K + 1, 2 * C.M + 1, C.n)
        return gf.P_S(gf.make_real(amp * (rng.standard_normal(sh) + 1j * rng.standard_normal(sh))))
    gc.set_phase_ref(S, rc())
    x = gc.pack_x(rc(), 0.83); v = gc.pack_x(rc(), -0.4)
    for h in (1e-2, 1e-4):
        e = J.fd_check(x, v, S, h=h); print(f"enriched FD h={h:g}: {e:.1e}"); assert e < 1e-8
    vO = np.zeros_like(v); vO[-1] = 1.0
    e = J.fd_check(x, vO, S, h=1e-4); print(f"enriched dOmega: {e:.1e}"); assert e < 1e-8
    # residual of a real packed x stays consistent under pack/unpack (P_S / reality symmetry of the basis)
    c, Om = gc.unpack_x(x, S); assert np.allclose(gc.pack_x(c, Om), x)


def test_pc_enriched():
    """gal_pc per-k / packed blocks include the enriched dofs: coupled bm=full is J^{-1}; oseen PC builds and helps."""
    import gal_core as gc, gal_jac as J, gal_pc, gal_fourier as gf
    S = "3,8,3,2,W10:0.4391"
    C = gc._core_for(S); rng = np.random.default_rng(3)
    sh = (2 * C.K + 1, 2 * C.M + 1, C.n)
    c = gf.P_S(gf.make_real(0.05 * (rng.standard_normal(sh) + 1j * rng.standard_normal(sh))))
    gc.set_phase_ref(S, c); x = gc.pack_x(c, 0.8); N = len(x)
    assert gal_pc._nj(gc.size_str(S)) == C.n
    P = gal_pc.make_pc(x, S, memcap_gb=2, bm='full', verbose=False)
    v = rng.standard_normal(N)
    e = np.linalg.norm(P.apply(J.jac_action(x, v, S)) - v) / np.linalg.norm(v)
    print(f"enriched coupled PC bm=full: |PJv - v|/|v| = {e:.1e}"); assert e < 1e-8
    Po = gal_pc.make_pc(x, S, memcap_gb=2, mode='oseen', verbose=False)
    y = Po.apply(J.jac_action(x, v, S)); assert np.all(np.isfinite(y))


def test_transfer_into_enriched():
    """radial_transfer / prolong_gal: plain -> enriched (same nodes) is the exact key embedding; different
    nodes uses the C^2 least-squares fit (enriched dst basis)."""
    import gal_core as gc, gal_newton as gn, gal_fourier as gf
    s0, s1 = "3,8,3,2", "3,8,3,2,W10:0.4391"
    b0, b1 = gc.make_basis(s0), gc.make_basis(s1)
    T = gn.radial_transfer(b0, b1); r = np.linspace(1, 100, 777)
    cc = np.random.default_rng(0).standard_normal(b0.n)
    assert np.max(abs(b1.eval(r) @ (T @ cc) - b0.eval(r) @ cc)) < 1e-12
    b2 = gc.make_basis("4,12,3,2,W10:0.4391")         # different partition: smooth far-wave field survives the C^2 lsq fit
    f = lambda r: np.cos(0.4391 * r) * (1 - np.exp(-(r - 1) ** 2 / 50)) ** 3 * np.exp(-r / 80)
    rq, wq = b1.quad(30); c1 = np.linalg.lstsq(b1.eval(rq), f(rq), rcond=None)[0]
    e1 = np.max(abs(b1.eval(r) @ c1 - f(r)))
    e2 = np.max(abs(b2.eval(r) @ (gn.radial_transfer(b1, b2) @ c1) - f(r)))
    print(f"transfer partition change: fit on src {e1:.1e}, after transfer {e2:.1e}")
    assert e2 < 2 * e1 + 1e-6
    C0 = gc._core_for(s0); sh = (2 * C0.K + 1, 2 * C0.M + 1, C0.n)
    c = gf.P_S(gf.make_real(np.random.default_rng(1).standard_normal(sh) + 0j))
    y = gn.prolong_gal(gc.pack_x(c, 0.8), s0, s1)
    assert len(y) == gc.x_len(s1)
    c1_, _ = gc.unpack_x(y, s1)
    assert np.max(abs(c1_ @ b1.eval(r).T - c @ b0.eval(r).T)) < 1e-10


def test_size_spec_and_env(monkeypatch):
    import gal_core as gc
    assert gc.size_str("3,8,3,2") == "3,8,3,2"           # default: unchanged
    # v90/v91: GAL_ENRICH now produces the X token (ENRICH_SPEC); the v89 W token stays readable as an explicit spec
    s = "3,8,3,2,W10.0:0.4391:0.9+0.02j:w1.5"
    assert gc.size_str(gc.size_meta(s)) == s and gc.enrich_args(gc.parse_size(s)["enrich"]) == (10.0, [0.4391, 0.9 + 0.02j], 1.5)
    monkeypatch.setenv("GAL_ENRICH", "10,0.4391,2:0.9+0.02j,w=1.5")
    sx = gc.size_str("3,8,3,2"); assert sx == "3,8,3,2,X10.0:0.4391:2@0.9+0.02j:w1.5", sx
    assert gc.size_str(s) == s and gc.size_str("3,8,3,2,W0") == "3,8,3,2,X0"
    monkeypatch.delenv("GAL_ENRICH")
    assert gc.size_str(s) == s and gc.size_str("3,8,3,2,W0") == "3,8,3,2"
