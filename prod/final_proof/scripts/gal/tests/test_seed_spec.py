"""tests for gal_seed_spec (sandbox orbits + synthetic exact case).  python3 tests/test_seed_spec.py  (~1-2 min)"""
import os, sys, json, tempfile, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.append('/root/cyl/prod')
warnings.simplefilter('ignore')
import gal_seed_spec as g
import gal_fourier as gf
import spec_core as sc

ORB24 = '/root/cyl/prod/orbit65_N24_Np25_K2.npy'
ORB40 = '/root/cyl/prod/orbit65_N40_Np49_K3.npy'
_cache = {}


def orbit(which=24):
    if which not in _cache:
        S = sc.Spec(24, 25, 2) if which == 24 else sc.Spec(40, 49, 3)
        _cache[which] = (S, np.load(ORB24 if which == 24 else ORB40))
    return _cache[which]


def test_synthetic_exact():
    """field in the span: psi = base + (r-1)^2/r^3 [sin 2th + cos(tau) cos th]; plain and interior-wall projections."""
    S = sc.Spec(48, 33, 1)
    r, th = S.r[:, None], S.theta
    fr = (r - 1)**2 / r**3
    tau = 2 * np.pi * np.arange(S.NT) / S.NT
    fb, _ = g.get_base()
    psi = fb(r) * np.sin(th) + fr * (np.sin(2 * th) + np.cos(tau)[:, None, None] * np.cos(th))
    x = S.pack(psi, np.zeros_like(psi), 0.0, 0.3, 65.0)
    B = g.target_basis('geom', 20, 14)
    out = g.project(S, x, B, 8, wall='psi')
    assert out['proj_err'] < 1e-8 and g.roundtrip(S, x, out) < 1e-8
    out = g.project(S, x, B, 8, wall='interior', nw=6)
    assert out['proj_err'] < 1e-5 and g.roundtrip(S, x, out) < 1e-5


def test_wall_mechanism():
    """the 28x: spec_core drops the wall Poisson row; interior rows hold (-Lap psi = omega to 1e-9, same sign/units);
    psi-only interior extrapolation recovers the stored wall omega; the seed's wall -Lap psi equals that extrapolation."""
    for which, ratio_min, tol in ((24, 20, 0.12), (40, 8, 5e-3)):
        S, x = orbit(which)
        psi, om = S.unpack(x)[:2]
        L = -S.L2(psi) / S.E2
        assert np.linalg.norm(om[:, 1:-1] - L[:, 1:-1]) / np.linalg.norm(om) < 1e-9
        G = S.resid(x, phiref=np.zeros(S.Nx * S.Np), parts=True)[0]
        assert np.abs(G[:, 1:-1]).max() < 1e-7 * np.abs(G[:, 0]).max()
        out = g.project(S, x, g.target_basis('geom', 16, 10), 16)
        w = g.wall_report(S, x, out)
        print(which, w)
        assert w['colloc_ratio'] > ratio_min and w['interior'] < tol
        assert abs(w['seed'] - w['interior']) < 1e-9 * max(1, w['interior']) + 1e-12


def test_psi_only():
    """the stored omega never enters the seed."""
    S, x = orbit(24)
    x2 = x.copy(); nf = S.nf
    x2[nf:2 * nf] = np.random.default_rng(1).standard_normal(nf)
    B = g.target_basis('geom', 8, 8)
    for wall in ('interior', 'psi'):
        a, b = g.project(S, x, B, 10, wall=wall)['c'], g.project(S, x2, B, 10, wall=wall)['c']
        assert np.array_equal(a, b)


def test_bc_symmetry():
    S, x = orbit(24)
    out = g.project(S, x, g.target_basis('geom', 16, 10), 24)
    B = out['basis']
    for d in (0, 1):
        assert np.max(np.abs(out['c'] @ B.eval(np.array([1.0]), d)[0])) < 1e-12
    cm = np.abs(out['c']).max()
    assert out['sym_defect_raw'][0] < 1e-6 and gf.S_defect(out['c']) < 1e-15 * cm and gf.realness_defect(out['c']) < 1e-15 * cm
    assert out['proj_err'] < 1e-3


def test_lift_hermite():
    """thin lift element: its vertex dofs are Hermite-fixed.  An L2 fit there leaves psi_rrr ~ 1/delta^3 errors that
    the lift-element test functions (derivatives ~ (hnode/delta)^q) amplify: measured 1e13 vs 1e7-1e8 here.  The
    remaining lift-row residual is the pairing's own amplification of the (unconverged, Re=50) orbit's momentum defect
    near r = 100 (R(c=0) there is ~1e-5), i.e. the known LIFT conditioning (gal_core: GAL_LIFT off by default)."""
    S, x = orbit(40)
    res = {}
    for lift, herm in ((False, True), (True, True), (True, False)):
        B = g.target_basis('geom', 10, 8, lift=lift)
        out = g.project(S, x, B, 12, hermite=herm)
        xx, _ = g.to_packed(out['c'], out['Omega'], B, 3, 12, 'geom', '10,8,12,3')
        v = g.verify(xx, B, 3, 12, ref=False)
        res[lift, herm] = v['total']
        assert v['len_ok'] and v['R_finite']
        assert out['hermite_nodes'] == ([10, 11] if lift and herm else [])
        if not lift:   # interior rows unchanged by the lift element
            base = v['el']['el0']
    print('residual no-lift %.2e | lift+Hermite %.2e | lift+L2 %.2e' % (res[False, True], res[True, True], res[True, False]))
    assert res[True, True] < 1e-3 * res[True, False]


def test_pfit():
    """--pfit: bubbles of degree >= pfit are exactly 0; a field of degree < pfit per element is still reproduced."""
    B = g.target_basis('geom', 6, 14)
    rq, _ = B.quad()
    f = ((rq - 1) ** 2 * np.exp(-(rq - 1) / 10))[:, None] * np.ones((1, 3))
    c0 = g.Projector(B).solve(f)[0]
    c1 = g.Projector(B, pfit=9).solve(f)[0]
    hi = [j for (e, nb), j in B.bubble_idx.items() if nb > 3]
    assert hi and np.all(c1[hi] == 0) and np.abs(c0[hi]).max() > 0
    Bp = g.target_basis('geom', 6, 9)                                   # same mesh, degree 9
    fp = (Bp.eval(rq) @ np.arange(1, Bp.n + 1.0))[:, None]
    assert np.abs(B.eval(rq) @ g.Projector(B, pfit=9).solve(fp)[0] - fp).max() < 1e-9 * np.abs(fp).max()


def test_cli_packed_core_and_doc80():
    import gal_core
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, 'x0.npz')
        g.main([ORB24, '24', '25', '2', '--size', '6,7,8,3', '--out', f, '--verify'])
        x, meta = g.load_packed(f)
        c, Om = gal_core.unpack_x(x, '6,7,8,3')
        assert c.shape[0] == 7 and np.allclose(gal_core.pack_x(c, Om), x) and meta['layout'] == 'core'
        assert np.all(np.isfinite(gal_core.residual(x, '6,7,8,3')))
        g.main([ORB24, '24', '25', '2', '--M', '8', '--E', '6', '--p', '7', '--out', f])   # legacy run_gal form
        x2, meta2 = g.load_packed(f)
        assert meta2['size']['K'] == 2 and x2.size == gf.fixS_dim(2, 8) * meta2['n_radial'] + 1
        g.main([ORB24, '24', '25', '2', '--layout', 'doc80_small', '--M', '10', '--K', '4', '--out', f,
                '--verify', '2,6'])
        x, meta = g.load_packed(f)
        B = g.basis_from_meta(meta)
        assert B.n == 145 and meta['lift'] and x.size == gf.fixS_dim(4, 10) * 145 + 1
        assert meta['size']['K'] == 4 and meta['size']['M'] == 10
        B80 = g.target_basis('doc80')
        assert B80.n == 1452 and len(B80.elems) == 29 and g.target_basis('doc80', lift=False).n == 1449


def test_cli_errors():
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, 'x0.npz')
        for args, needle in (([ORB24, '24', '25', '3', '--size', '6,7,8,3'], 'check N Np K'),
                             (['/nope.npy', '24', '25', '2', '--size', '6,7,8,3'], 'not found'),
                             ([ORB24, '24', '25', '2', '--size', '6,7,8,3', '--lift'], 'GAL_LIFT'),
                             ([ORB24, '24', '25', '2', '--M', '8'], 'needs E and p')):
            try:
                g.main(args + ['--out', f]); raise AssertionError(args)
            except SystemExit as e:
                assert needle in str(e), (needle, str(e))
        c = os.path.join(d, 'c.npy'); np.save(c, np.load('/root/cyl/prod/orbit_Re50_64x48_R100_K3.npy'))
        try:
            g.main([c, '24', '25', '2', '--size', '6,7,8,3', '--out', f]); raise AssertionError
        except SystemExit as e:
            assert 'check N Np K' in str(e) or 'complex' in str(e)


if __name__ == '__main__':
    import time
    for n, fn in list(globals().items()):
        if n.startswith('test_'):
            t = time.time(); fn(); print(f'{n} ok {time.time() - t:.1f}s')
    print('OK')
