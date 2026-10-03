"""v91 integration tests: the merged live P1..P10 code with the REAL PU-enriched basis (no stubs).
Run: cd scripts/gal && python3 -m pytest -q tests/test_enrich_integration.py"""
import os, sys, time
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.dirname(HERE)
sys.path[:0] = [GAL, HERE]
for v in ("GAL_ENRICH",):
    os.environ.pop(v, None)
import gal_core as gc, gal_fourier as gf, gal_newton as gn, gal_bc, dd_bounds as DB, defect_dd as DD
from gal_basis import RadialBasis

NU = 2.0 / 65
K, M = 2, 2
SIZE = "4,8,3,1,G10:12,X10.0:-0.6:w0.5"          # small enriched size (R from GAL_R / default)
PROD_ENV = "40,-0.396,2:-0.446,3:-0.441,4:-0.435,5:-0.441,6:-0.465,7:-0.442,8:-0.445"


EL = [(1, 2), (2, 4), (4, 10)] + [(10 + 12 * i, 22 + 12 * i) for i in range(4)]


def _basis(enr=True):
    kw = dict(enrich=(10.0, {1: -0.6 + 0.01j, 2: -0.65}, 1.0, 1)) if enr else {}   # nb=1: all slot kinds
    return RadialBasis(EL, 8, lift_delta=1 / 128, **kw)


def _rand_c(n, seed=0, scale=1e-2):
    g = np.random.default_rng(seed)
    c = (g.standard_normal((2 * K + 1, 2 * M + 1, n)) + 1j * g.standard_normal((2 * K + 1, 2 * M + 1, n))) * scale
    return gf.P_S(gf.make_real(c), -1)


def test_layout():
    b = _basis()
    assert b.enr_elems == [3, 4, 5, 6] and b.lift_elem == 7
    assert sorted(b.enrich_vidx) == [(i, q) for i in (4, 5, 6) for q in range(3)]
    assert sorted(b.enrich_ridx) == [(i, q) for i in (3, 7) for q in range(3)]


def test_core_zero_enr_reality_k0():          # acceptance 6, 7 on the real basis
    b = _basis(); b0 = _basis(False)
    assert b0.n == b.n_poly
    C, C0 = gc.Core(b, K, M, nu=NU, use_bc_rows=False), gc.Core(b0, K, M, nu=NU, use_bc_rows=False)
    c = _rand_c(b.n); c[:, :, b.enr_slice] = 0
    Re, Rp = C.residual(c, 0.83), C0.residual(c[:, :, :b.n_poly], 0.83)
    assert np.max(abs(Re[:, :, :b.n_poly] - Rp)) <= 1e-12 * np.max(abs(Rp))
    c = _rand_c(b.n, 3)
    R = C.residual(c, 0.83)
    assert np.array_equal(R[K, :, C.enr_slice], c[K, :, C.enr_slice])
    assert gf.realness_defect(R) <= 1e-13 * np.max(abs(R))
    assert np.max(abs(gf.P_S(R, -1) - R)) <= 1e-13 * np.max(abs(R))


def test_border_rows_zero():                   # acceptance 10 (P7 assert on the real basis)
    b = _basis()
    for k in (1, 2, -1):
        for d in range(3):
            for r0 in (1.0, b.nodes[-1]):
                row = gal_bc._node_row(b, r0, d, k=k)
                assert not np.any(row[b.enr_slice])


def test_transfer_poly_to_enriched():          # acceptance 11 (embedding exact)
    b = _basis(); b0 = _basis(False)
    T = gn.radial_transfer(b0, b)
    c = np.random.default_rng(0).standard_normal((3, b0.n))
    ce = c @ T.T
    r = np.linspace(1, b.nodes[-1], 777)
    for k in (0, 1, -2):
        assert np.max(np.abs(b.eval(r, 0, k) @ ce.T - b0.eval(r, 0) @ c.T)) < 1e-12


def test_cert_bounds_and_dd():                 # acceptance 13 on PU slots incl. ramps
    b = _basis()
    print(DB.sec_enrich(b, nsamp=2000))
    worst = 0.0
    for e in b.enr_elems:
        a, bb = b.elems[e]
        r = np.linspace(a, bb, 301)[1:-1]
        for k in (1, 2):
            for d in range(5):
                V = b.eval(r, d, k)
                for j, spec in b.enr_local[e]:
                    W = DD.dd_enrich_W(r, a, bb, spec, b.kappa(k), d, r0=b.enr_r0)
                    z = (W.rh + W.rl) + 1j * (W.ih + W.il)
                    worst = max(worst, np.abs(z - V[:, j]).max() / np.abs(V[:, j]).max())
    assert worst < 1e-12, worst
    assert all(DD.enrich_qerr(b, e) < 1e-15 for e in b.enr_elems)


def test_production_token(monkeypatch):
    monkeypatch.setenv("GAL_ENRICH", PROD_ENV); monkeypatch.setenv("GAL_GRADE", "40,30")
    monkeypatch.setenv("GAL_R", "300"); monkeypatch.setenv("GAL_LIFT", "1")
    s = gc.size_str(gc.parse_size("40,12,30,8"))
    assert s.endswith(",X40.0:-0.396:2@-0.446:3@-0.441:4@-0.435:5@-0.441:6@-0.465:7@-0.442:8@-0.445")
    r_e, kd, minw = gc.enrich_args(s.split(",")[-1], 8)
    assert kd[6] == -0.465 and minw == 1.0
    b = gc.make_basis(s)
    assert b.n_enr > 0 and len(b.enr_elems) >= 2 and b.lift_elem not in b.enr_elems


def test_diagnostics_enr_key():                # acceptance 12
    x = np.r_[1e-3 * np.random.default_rng(1).standard_normal(gc.x_len(SIZE) - 1), 0.8]
    d = gc.diagnostics(gc.residual(x, SIZE), SIZE)
    assert "enr" in d and np.isfinite(d["enr"])


def test_newton_smoke_enriched():              # acceptance 14 (smoke): manufactured shift, real PC, converges
    import contextlib
    re_old, ph_old = gc.RE, dict(gc.PHASE_REF)
    gc.PHASE_REF.clear(); gn.set_re(10.0)
    try:
        C = gc._core_for(SIZE)
        assert C.basis.n_enr > 0
        rng = np.random.default_rng(2)
        xs = np.r_[3e-2 * rng.standard_normal(gc.x_len(SIZE) - 1), 0.8]
        gc.set_phase_ref(SIZE, gc.unpack_x(xs, SIZE)[0])
        prob = gn.load_galerkin_problem(SIZE)
        r0 = gc.residual(xs, SIZE); base = prob.residual
        prob.residual = lambda x: base(x) - r0
        x, info = gn.newton_krylov(prob, xs + 3e-3 * rng.standard_normal(xs.size), tol=1e-10, maxit=12,
                                   log=lambda s: None)
        print("enriched Newton |R|:", ["%.1e" % v for v in info["hist"]])
        assert info["converged"]
    finally:
        gn.set_re(re_old); gc.PHASE_REF.clear(); gc.PHASE_REF.update(ph_old)
