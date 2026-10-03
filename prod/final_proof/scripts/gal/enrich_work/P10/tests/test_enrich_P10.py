import os, sys, numpy as np, pytest
P10 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GAL = os.path.abspath(os.path.join(P10, "..", ".."))
sys.path[:0] = [P10, GAL]
import defect_dd as DD
sys.path.insert(0, P10)
import dd_bounds as DB, kappa as KP
assert DB.__file__.startswith(P10)
from gal_basis import _bubble


class FakeBasis:                                   # v90 enrichment fields only (P1 API)
    def __init__(self, kd):
        self.elems = [(40.0, 51.0), (51.0, 62.0)]; self.p = [8, 7]
        self.enrich = (40.0, kd, 0.7); self.enr_elems = [0, 1]


def W_float(r, a, b, n, kap, d):
    from math import comb
    xi = (2 * r - a - b) / (b - a); g = np.exp(1j * kap * (r - a))
    return g * sum(comb(d, k) * (1j * kap) ** k * (2 / (b - a)) ** (d - k) * _bubble(n, xi, d - k) for k in range(d + 1))


def test_dd_exp_sincos_mpmath():
    import mpmath as mp
    mp.mp.dps = 40
    x = np.array([-3.7, 0.1, 1e-3, 5.3, 25.0]); xl = x * 1e-17
    (sh, sl), (ch, cl) = DD.dd_sincos(x, xl); eh, el = DD.dd_exp(-x, -xl)
    for i in range(len(x)):
        X = mp.mpf(x[i]) + mp.mpf(xl[i])
        assert abs(mp.mpf(sh[i]) + sl[i] - mp.sin(X)) < 1e-30
        assert abs(mp.mpf(ch[i]) + cl[i] - mp.cos(X)) < 1e-30
        assert abs((mp.mpf(eh[i]) + el[i]) / mp.exp(-X) - 1) < 1e-29


@pytest.mark.parametrize("kap", [-0.42, -0.42 + 0.01j, 0.88 - 0.02j])
def test_dd_W_matches_float(kap):                   # spec test 13a
    a, b = 40.0, 51.0; r = np.linspace(a, b, 777)
    for n in (0, 2):
        for d in range(5):
            Wd = DD.dd_enrich_W(r, a, b, n, kap, d); Wf = W_float(r, a, b, n, kap, d)
            z = (Wd.rh + Wd.rl) + 1j * (Wd.ih + Wd.il)
            assert np.max(np.abs(z - Wf)) <= 1e-15 * np.max(np.abs(Wf)) * 4


def test_sup_bounds_dominate():                     # spec test 13b (10^4 pts / element)
    B = FakeBasis({1: -0.42 + 0.005j, 2: -0.42 + 0j})
    msg = DB.sec_enrich(B, nsamp=10000); print(msg)
    bd = DB.cert_enrich_bounds(B)
    assert set(bd) == {0, 1} and all(len(v) == 5 for v in bd.values())


def test_kappa_oseen_and_string():
    z = KP.oseen_kappa(1); assert abs(z.real + 0.4391) < 1e-3 and z.imag > 0
    assert abs(KP.oseen_kappa(2).real - 2 * z.real) < 0.01
    _, s = KP.recommend({k: -0.42 + 0j for k in range(1, 5)})
    assert s == "40,-0.42,2:-0.42,3:-0.42,4:-0.42,w=0.73"


def test_gal_checks_hook():
    import importlib.util
    spec = importlib.util.spec_from_file_location("gc_p10", os.path.join(P10, "gal_checks.py"))
    gc = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc)
    rep = gc.Report(); gc.check_enrich(rep, FakeBasis({1: -0.42 + 0j}), nsamp=500)
    assert any(t == "enrich" and st == "PASS" for t, st, _ in rep.rows)
