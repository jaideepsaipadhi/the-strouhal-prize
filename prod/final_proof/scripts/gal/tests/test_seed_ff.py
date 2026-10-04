"""gal_seed_ff tests on synthetic FreeFEM-format snapshot series of a known periodic field (psi and velocity inputs).
Run: python3 scripts/gal/tests/test_seed_ff.py  (or pytest).  ~1-2 min."""
import os, sys, io, json, tempfile, contextlib, warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
warnings.simplefilter('ignore')
import gal_seed_ff as GS
import gal_seed_spec as SP
import gal_fourier as GF

OM, PH0, CD0 = 0.4321, 0.7, 1.335


def g(r, s=4.0):
    return (r - 1) ** 2 * np.exp(-(r - 1) / s)


def pert(r, th, tau):
    """known Fix(S) perturbation: even k <-> sin(m th), odd k <-> cos(m th)."""
    return (0.3 * g(r) * np.sin(th) + 0.1 * g(r, 2) * np.sin(3 * th)
            + g(r) * (np.cos(tau) * np.cos(th) + 0.5 * np.sin(tau) * np.cos(2 * th))
            + 0.2 * g(r, 3) * np.cos(2 * tau + 0.3) * np.sin(2 * th)
            + 0.05 * g(r, 2) * np.cos(3 * tau) * np.cos(th))


def total_psi(r, th, tau):
    return GS.psi_base(r, th) + pert(r, th, tau)


def velocity(x, y, tau, h=1e-3):
    """u = psi_y, v = -psi_x of the total field: u_r = psi_th/r, u_th = -psi_r (4th-order central differences)."""
    r, th = np.hypot(x, y), np.arctan2(y, x)
    d = lambda f: (8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h)
    ur = d(lambda e: total_psi(r, th + e, tau)) / r
    ut = -d(lambda e: total_psi(r + e, th, tau))
    return ur * np.cos(th) - ut * np.sin(th), ur * np.sin(th) + ut * np.cos(th)


def make_synthetic(d, Rff=60.0, nring=90, Np=41, nt=240, dts=0.25, Tend=300.0, W=60.0, sheared=True, vel=False,
                   header=False, xycols=False):
    xi = np.linspace(0, np.log(Rff), nring); r = np.exp(xi); r[0] = 1.0005
    phi = 2 * np.pi * np.arange(Np) / Np
    th = phi[None, :] - (0.15 * np.sin(phi)[None, :] * np.exp(-xi)[:, None] if sheared else 0)
    R, T = r[:, None] * np.ones(Np), th * np.ones((nring, 1))
    X, Y = (R * np.cos(T)).ravel(), (R * np.sin(T)).ravel()
    if not xycols:
        with open(os.path.join(d, 'nodes.txt'), 'w') as f:
            f.write('%d\n' % X.size); np.savetxt(f, np.c_[X, Y])
    for n in range(nt):
        tau = OM * (Tend - W + dts * n) + PH0
        if vel:
            u, v = velocity(X, Y, tau)
            cols = [u, v, np.zeros_like(u)]; names = 'u v p'
        else:
            cols = [total_psi(R, T, tau).ravel(), np.zeros(X.size)]; names = 'psi omega'
        if xycols:
            cols = [X, Y] + cols; names = 'x y ' + names
        np.savetxt(os.path.join(d, 'nodal_D_%d.txt' % n), np.c_[tuple(cols)], header=names if header else '',
                   comments='')
    tc = np.arange(Tend - 150, Tend, 0.01)
    with open(os.path.join(d, 'cdcl_D.csv'), 'w') as f:
        f.write('t,cd,cl\n'); np.savetxt(f, np.c_[tc, CD0 + 0.01 * np.cos(2 * (OM * tc + PH0)), np.sin(OM * tc + PH0)],
                                         delimiter=',')
    return dict(Tend=Tend, W=W, dts=dts)


def exact_seed(B, K, M, Rff=None):
    """direct projection of the analytic perturbation (same taper), then the same phase anchor."""
    rq, wq = B.quad(); nth, nt = 2 * M + 2, 2 * K + 2
    tau = 2 * np.pi * np.arange(nt) / nt; th = 2 * np.pi * np.arange(nth) / nth
    f = pert(rq[None, None, :], th[None, :, None], tau[:, None, None])
    F = GF.from_grid(f, K, M)
    if Rff is not None:
        F = F * np.where(rq > Rff, 0.0, GS.taper(rq, 0.8 * Rff, Rff))
    c = np.zeros((2 * K + 1, 2 * M + 1, B.n), complex)
    P = SP.Projector(B)
    for i in range(2 * K + 1):
        c[i] = P.solve(F[i].T)[0].T
    return GS.align_phase(GF.make_real(GF.P_S(c)), B)[0]


def l2rel(c, ce, B):
    rq, wq = B.quad(); V = B.eval(rq)
    n = lambda a: np.sqrt(np.sum(np.abs(a @ V.T) ** 2 * wq * rq))
    return n(c - ce) / n(ce)


def run(d, K, M, B, pr, **kw):
    data = GS.read_series(d, 'D', pr['Tend'], pr['W'], pr['dts'], cols=kw.pop('cols', None))
    return GS.build_seed(data, K, M, B, pr=lambda *a: None, **kw)


def test_psi_end_to_end():
    K, M = 4, 8
    B = SP.target_basis('geom', 16, 10)
    for sheared in (True, False):
        with tempfile.TemporaryDirectory() as d:
            pr = make_synthetic(d, sheared=sheared)
            c, rep = run(d, K, M, B, pr)
        ce = exact_seed(B, K, M, 60.0)
        err = l2rel(c, ce, B)
        print('psi sheared=%s: Omega err %.1e, Cd err %.1e, field rel err %.1e' % (sheared, abs(rep['Omega'] - OM),
                                                                                   abs(rep['Cd'] - CD0), err))
        assert abs(rep['Omega'] - OM) < 1e-7 and abs(rep['Cd'] - CD0) < 1e-3 and rep['fit_resid'] < 1e-8
        assert GF.S_defect(c) < 1e-14 and GF.realness_defect(c) < 1e-14 and rep['S_defect_before'] < 1e-3
        assert err < 1e-5, err
        a1 = GS.anchor(c, B)
        assert abs(np.angle(a1)) < 1e-10 and a1.real > 0                # phase convention
        c2, _ = GS.align_phase(GS.shift_tau(c, 1.234), B, ref=c)          # --ref path
        assert np.abs(c2 - c).max() < 1e-8 * np.abs(c).max()


def test_velocity_input():
    """u,v,p snapshots (header line) -> psi: same seed as the psi series."""
    K, M = 4, 8
    B = SP.target_basis('geom', 16, 10)
    with tempfile.TemporaryDirectory() as d:
        pr = make_synthetic(d, vel=True, header=True)
        c, rep = run(d, K, M, B, pr)
    err = l2rel(c, exact_seed(B, K, M, 60.0), B)
    print('velocity: mode %s Omega err %.1e field rel err %.1e' % (rep['mode'], abs(rep['Omega'] - OM), err))
    assert rep['mode'] == 'vel' and abs(rep['Omega'] - OM) < 1e-7 and err < 1e-5, err


def test_velocity_xycols_lift():
    """x,y,u,v,p columns via --cols (no nodes.txt); lift element dofs Hermite-fixed (0 beyond R_ff)."""
    K, M = 3, 6
    with tempfile.TemporaryDirectory() as d:
        pr = make_synthetic(d, nring=60, Np=31, nt=120, vel=True, xycols=True)
        for lift in (False, True):
            B = SP.target_basis('geom', 12, 9, lift=lift)
            c, rep = run(d, K, M, B, pr, cols='x,y,u,v,p')
            err = l2rel(c, exact_seed(B, K, M, 60.0), B)
            print('xycols lift=%s: err %.1e hermite nodes %s' % (lift, err, rep['hermite_nodes']))
            assert err < 1e-4 and (rep['hermite_nodes'] == ([12, 13] if lift else []))
            if lift:
                for q in range(3):
                    assert np.abs(c[:, :, B.vertex_idx[(13, q)]]).max() < 1e-14


def test_npz_scattered_psi_and_velocity():
    """unstructured nodes (Clough-Tocher path) via .npz, psi and u,v."""
    K, M = 3, 6
    rng = np.random.default_rng(0)
    n = 20000; r = 1 + (100 - 1) * rng.random(n) ** 2; th = 2 * np.pi * rng.random(n)
    r = np.r_[r, np.full(200, 1.0), np.full(600, 100.0)]
    th = np.r_[th, np.linspace(0, 2 * np.pi, 200, endpoint=False), np.linspace(0, 2 * np.pi, 600, endpoint=False)]
    x, y = r * np.cos(th), r * np.sin(th)
    t = 100 + 0.3 * np.arange(160)
    psi = np.array([total_psi(r, th, OM * s + PH0) for s in t])
    uv = [velocity(x, y, OM * s + PH0) for s in t]
    B = SP.target_basis('geom', 12, 9)
    ce = exact_seed(B, K, M)
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, 's.npz')
        np.savez(f, x=x, y=y, t=t, psi=psi, u=np.array([a for a, _ in uv]), v=np.array([b for _, b in uv]))
        for field in ('psi', 'vel'):
            c, rep = GS.build_seed(GS.read_series(f), K, M, B, field=field, pr=lambda *a: None)
            err = l2rel(c, ce, B)
            print('scattered %s: Omega err %.1e, rel err %.1e' % (field, abs(rep['Omega'] - OM), err))
            assert abs(rep['Omega'] - OM) < 1e-6 and err < 1e-3


def _raises(fn, needle):
    try:
        fn()
    except SystemExit as e:
        assert needle in str(e), str(e)
        return
    raise AssertionError('no error raised (wanted %r)' % needle)


def test_probe_and_errors():
    with tempfile.TemporaryDirectory() as d:
        make_synthetic(d, nring=12, Np=11, nt=20)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            GS.main([d, '--probe', '--tag', 'X'])
        txt = buf.getvalue(); print(txt)
        assert 'tag D' in txt and '20, index 0..19' in txt and '132 nodes' in txt and 'rings' in txt
        assert 'cdcl_D.csv' in txt and '--tag X NOT FOUND' in txt and "['psi', 'omega'] (default)" in txt
        _raises(lambda: GS.read_series(d, 'X'), "tags present: ['D']")
        _raises(lambda: GS.read_series(d + '/nope', 'D'), 'does not exist')
        _raises(lambda: GS.read_series(d, 'D', cols='u,v,p'), 'has 2 columns but column names')
        _raises(lambda: GS.read_series(d, 'D', cols='psi,bogus'), 'unknown column name')
        os.remove(os.path.join(d, 'nodal_D_3.txt'))
        open(os.path.join(d, 'times_D.txt'), 'w').write('\n'.join(map(str, range(20))))
        _raises(lambda: GS.read_series(d, 'D'), '20 times but 19 nodal files')
        os.remove(os.path.join(d, 'times_D.txt')); np.savetxt(os.path.join(d, 'nodal_D_4.txt'), np.zeros((5, 2)))
        _raises(lambda: GS.read_series(d, 'D'), 'differing shapes')
    with tempfile.TemporaryDirectory() as d:                              # velocity, no header, 3 cols: ambiguous
        make_synthetic(d, nring=12, Np=11, nt=20, vel=True)
        _raises(lambda: GS.read_series(d, 'D'), 'pass --cols')
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            GS.main([d, '--probe', '--cols', 'u,v,p'])
        assert 'velocity (u,v)' in buf.getvalue(), buf.getvalue()
        os.remove(os.path.join(d, 'nodes.txt'))
        _raises(lambda: GS.read_series(d, 'D', cols='u,v,p'), 'nodes file')
    with tempfile.TemporaryDirectory() as d:                              # npz problems
        f = os.path.join(d, 'a.npz'); np.savez(f, x=np.ones(3) * 2, y=np.ones(3), t=np.arange(4.0), omega=np.ones((4, 3)))
        _raises(lambda: GS.read_series(f), 'neither psi nor (u, v)')
        np.savez(f, x=np.full(3, 0.5), y=np.zeros(3), t=np.arange(4.0), psi=np.ones((4, 3)))
        _raises(lambda: GS.read_series(f), 'inside the cylinder')
        np.savez(f, x=np.full(3, 2.0), y=np.zeros(3), t=np.arange(4.0), psi=np.ones((4, 3)) * np.nan)
        _raises(lambda: GS.read_series(f), 'non-finite psi')


def test_packed_output_and_verify():
    """--size (core) and --layout doc80_small: x is exactly the packed layout; gal_core residual via --verify."""
    import gal_core
    with tempfile.TemporaryDirectory() as d:
        pr = make_synthetic(d, nring=40, Np=25, nt=120)
        base = [d, '--Tend', str(pr['Tend']), '--W', str(pr['W']), '--dts', str(pr['dts'])]
        out = os.path.join(d, 'x0.npz')
        GS.main(base + ['--size', '8,7,6,3', '--out', out, '--verify'])
        x, meta = SP.load_packed(out)
        assert meta['size']['elems'] == 8 and meta['layout'] == 'core' and meta['field'] == 'psi'
        c, Om = gal_core.unpack_x(x, '8,7,6,3')
        assert c.shape == (7, 13, gal_core.make_basis(8, 7).n) and abs(Om - OM) < 1e-5
        assert np.allclose(gal_core.pack_x(c, Om), x, atol=1e-14)
        assert np.all(np.isfinite(gal_core.residual(x, '8,7,6,3')))
        GS.main(base + ['--layout', 'doc80_small', '--M', '6', '--K', '2', '--out', out, '--verify'])
        x, meta = SP.load_packed(out)
        B = SP.basis_from_meta(meta)
        assert B.n == 145 and x.size == GF.fixS_dim(2, 6) * 145 + 1 and meta['lift']
        v = SP.verify(x, B, 2, 6)
        assert v['len_ok'] and v['R_finite'] and np.isfinite(v['total'])


if __name__ == '__main__':
    import time
    for n, f in list(globals().items()):
        if n.startswith('test_'):
            t = time.time(); f(); print(f'{n} ok {time.time() - t:.1f}s')
    print('OK')
