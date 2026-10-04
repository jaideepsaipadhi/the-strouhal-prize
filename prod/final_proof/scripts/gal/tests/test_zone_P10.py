"""ZONE_SPEC v93 P10 tests: certification (defect_dd / dd_bounds / dd_tables / gal_checks / b8_orbit) zone-aware;
GAL_ZONE off => bit-identical to the live tree.  Run: python3 -m pytest -q zone_work/P10/tests/test_zone_P10.py"""
import os, sys, importlib.util, py_compile
import numpy as np, pytest
# v93 integration: P10 copies == live gal/; off reference = tests/zone_ref (pre-merge); real zone Core (zone= at init)
H = os.path.dirname(os.path.abspath(__file__)); P10 = os.path.dirname(H)
GAL = os.path.join(H, "zone_ref"); SC = os.path.dirname(P10)
sys.path[:0] = [P10]
for _m in ("defect_dd", "dd_bounds", "dd_tables", "gal_checks"):
    sys.modules.pop(_m, None)
import defect_dd as DD
sys.path.insert(0, P10)
for _m in ("dd_bounds", "dd_tables", "gal_checks"):
    sys.modules.pop(_m, None)
import dd_bounds as DB, dd_tables as DT, gal_checks as GC
assert all(m.__file__.startswith(P10) for m in (DD, DB, DT, GC)), [m.__file__ for m in (DD, DB, DT, GC)]
from gal_core import Core
from gal_basis import RadialBasis, uniform_geometric
from gal_zone import ZoneLayout


def _live(name):
    s = importlib.util.spec_from_file_location(name + "_live", os.path.join(GAL, name + ".py"))
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def core_of(K=1, M=6, E=5, p=6):
    return Core(RadialBasis(uniform_geometric(E, R=100.0), p), K, M)


@pytest.fixture(scope="module")
def zc():
    c0 = core_of()
    core = Core(c0.basis, c0.K, c0.M, zone=ZoneLayout(c0.basis, c0.K, c0.basis.nodes[2], 3, c0.M))
    ch, cl = DD.make_state(core)
    A = core.zone.act[None]
    return core, ch * A, cl * A


def test_off_identical():
    core = core_of(); ch, cl = DD.make_state(core); Om = (0.8, 0.0)
    L = _live("defect_dd")
    c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    a = DD.DDDefect(core, conv="fft").residual_vec(c, Om)
    b = L.DDDefect(core, conv="fft").residual_vec(L.CD(ch.real, cl.real, ch.imag, cl.imag), Om)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))
    assert DT._key(core, 200, 65.0) == _live("dd_tables")._key(core, 200, 65.0)
    assert GC.zone_dof_keys(core.basis, None) is None and DD.interface_consistency(ch, None)["abs"] == 0.0


def test_dd_zone_equals_float_restricted(zc):
    core, ch, cl = zc; z = core.zone; Om = (0.8, 0.0)
    c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    Rz, _ = DD.DDDefect(core, conv="fft").residual(c, Om)
    zone, core.zone = core.zone, None
    Rs, _ = DD.DDDefect(core, conv="fft").residual(c, Om)
    Rf = core.residual(ch + cl, Om[0]) if hasattr(core, "residual") else None
    core.zone = zone
    A = z.act[None]
    for a, b in ((Rz.rh, Rs.rh), (Rz.rl, Rs.rl), (Rz.ih, Rs.ih), (Rz.il, Rs.il)):
        assert np.array_equal(a, np.where(A, b, 0.0))              # exact restriction (alias-free, §3)
    assert np.all(Rz.rh[:, ~z.act] == 0) and np.all(Rz.ih[:, ~z.act] == 0)
    hi, lo = DD.DDDefect(core, conv="fft").residual_vec(c, Om)
    assert len(hi) == z.x_len
    assert np.shape(Rf) == Rz.rh.shape
    if True:
        zd = (Rz.rh + Rz.rl) + 1j * (Rz.ih + Rz.il)
        assert np.max(np.abs(zd - np.where(A, Rf, 0))) <= 1e-12 * np.max(np.abs(Rf))


def test_inactive_exact_zero(zc):
    core, ch, cl = zc; z = core.zone
    DD.assert_inactive_zero(ch, z); GC.zone_check(ch, z)
    bad = ch.copy(); j = int(np.nonzero(~z.act[z.M_out + z.M_in + 1])[0][0]); bad[1, z.M_out + z.M_in + 1, j] = 1e-300
    with pytest.raises(ValueError):
        DD.assert_inactive_zero(bad, z)
    with pytest.raises(ValueError):
        DD.DDDefect(core, conv="fft").residual(DD.CD(bad.real, None, bad.imag, None), (0.8, 0.0))


def test_runtime_bound_zone(zc):
    core, ch, cl = zc; z = core.zone
    Dd = DD.DDDefect(core, conv="fft"); c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    Rdd, _ = Dd.residual(c, (0.8, 0.0))
    b = DB.runtime_bound(Dd, c, (0.8, 0.0))
    assert np.all(b["R"][:, ~z.act] == 0) and b["zone"]["M_in"] == 3
    # dominates the dd-vs-arb difference (sampled active rows)
    Ra, _ = DD.arb_reference(core, ch, cl, (0.8, 0.0))
    from flint import acb, arb
    worst = 0.0
    for idx in list(zip(*np.nonzero(z.act[None].repeat(3, 0))))[::7]:
        v = acb(Ra[idx]); w = acb(arb(float(Rdd.rh[idx])) + arb(float(Rdd.rl[idx])), arb(float(Rdd.ih[idx])) + arb(float(Rdd.il[idx])))
        e = float(abs(w - v).upper()); worst = max(worst, e / max(b["R"][idx], 1e-300))
    assert worst <= 1.0
    Me = DB.elem_bands(core); assert list(Me) == list(z.elem_M)
    assert np.all(DB.zone_tail_bounds(core, ch) == 0)


def test_interface_consistency_and_keys(zc):
    core, ch, cl = zc; z = core.zone
    full, _ = DD.make_state(core)
    ic = DD.interface_consistency(full, z)
    cut = np.where(~z.act[None], full, 0)
    assert ic["abs"] == pytest.approx(np.linalg.norm(cut)) and ic["h3_bound"] >= ic["abs"]
    assert DD.interface_consistency(ch, z)["abs"] == 0.0
    keys = GC.zone_dof_keys(core.basis, z)
    assert len(keys) == int(z.act.sum())
    assert all(k[0] == 'zo' for (m, j), k in keys.items() if abs(m) > z.M_in)


def test_b8_orbit_compiles_and_zone_keep():
    py_compile.compile(os.path.join(SC, "b8_orbit.py"), doraise=True)
    src = open(os.path.join(SC, "b8_orbit.py")).read()
    assert "zone_keep(0)" in src and "zone_keep(1)" in src and "',Z' in" in src
