"""tests for gal_dns (IMEX DNS on the gal_core discretisation).  python3 tests/test_dns.py  (~1 min)"""
import os, sys, tempfile, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
warnings.simplefilter('ignore')
import gal_dns as g
import gal_core as gc
import gal_fourier as gf

_D = {}


def dns(lift=False, M=8, dt=1e-2, order=3):
    key = (lift, M, dt, order)
    if key not in _D:
        _D[key] = g.DNS(g.make_basis('doc80_small', lift), M, 65.0, dt, order)
    return _D[key]


def rnd(d, seed=0, scale=1e-2):
    rng = np.random.default_rng(seed)
    c = (rng.standard_normal((d.nm, d.n)) + 1j * rng.standard_normal((d.nm, d.n))) * scale
    c[0] = c[0].real
    return c


def test_rows_match_core():
    """explicit + viscous rows == gal_core.Core.residual (K = 0, no border rows), with and without lift."""
    for lift in (False, True):
        d = dns(lift)
        c = rnd(d)
        R = gc.Core(d.B, 0, d.M, nu=d.nu).residual(d.full(c)[None], 0.3, bc_rows=False)[0]
        err = np.abs(R[d.M:] - d.rows_of(c)).max() / np.abs(R).max()
        assert err < 1e-12, (lift, err)


def test_mass_matches_core():
    """Omega-derivative of gal_core's k = 1 rows == i * mass (the time-derivative operator of the DNS)."""
    d = dns(False)
    c = rnd(d, 1)
    M = d.M
    core = gc.Core(d.B, 1, M, nu=d.nu, base=False)
    C = np.zeros((3, 2 * M + 1, d.n), complex)
    C[2] = d.full(c); C[0] = np.conj(d.full(c)[::-1])
    dR = core.residual(C, 1.0, bc_rows=False) - core.residual(C, 0.0, bc_rows=False)
    Mc = d.apply_mass_full(c)
    assert np.abs(dR[2][M:] - 1j * Mc).max() < 1e-10 * np.abs(Mc).max()


def test_step_satisfies_implicit_system():
    """one SBDF step solves  g0 Mass c + dt Visc c = rhs  on dynamic rows and gal_bc rows A (lagged D), B exactly."""
    d = dns(False, M=12, dt=1e-2, order=2)
    c = rnd(d, 2, 1e-3)
    N = d.explicit_split(c)
    D = 0.9
    cn = d.step([c, c], [N, N], D)
    g0, a, b = g.SBDF[2]
    lhs = g0 * d.apply_mass_full(cn) + d.dt_f * (d.rows_of(cn) - d.explicit(cn))
    rhs = d.apply_mass_full(c) * sum(a) - d.dt_f * N * sum(b)
    res = (lhs - rhs)[d.keep]
    assert np.abs(res).max() < 1e-9 * np.abs(rhs).max(), np.abs(res).max()
    # boundary rows through gal_bc itself (k = 0); row A needs D = drag(c): compare with the lagged D
    core = gc.Core(d.B, 0, d.M, nu=d.nu)
    R = core.residual(d.full(cn)[None], 0.44)[0]
    ti = d.B.trace_idx
    Dnow = d.forces(cn)[0]
    rowA_shift = np.abs(d.rowA_dD * (D - Dnow))
    nz = np.arange(2 * d.M + 1) != d.M
    assert np.allclose(np.abs(R[nz, ti[0]]), rowA_shift[nz], atol=1e-9)
    assert np.abs(R[:, ti[1]]).max() < 1e-8 * np.abs(R).max()


def test_lift_set_linearisation():
    """the implicit lift-set block LS equals the exact base-advection linearisation on S (lift basis)."""
    d = g.DNS(g.make_basis('doc80_small', True), 6, 65.0, 1e-2, 3, lift_set=True)
    rng = np.random.default_rng(3)
    v = np.zeros((d.nm, d.n), complex)
    ti = d.B.trace_idx
    v[:, ti[2]] = rng.standard_normal(d.nm) + 1j * rng.standard_normal(d.nm)
    v[0, ti[2]] = v[0, ti[2]].real
    v[0, ti[0]] = 0.7
    lin = (d.explicit(v) - d.explicit(-v)) / 2
    L = d.LS_rows(v)
    pos = d._mS >= d.M
    a, b = lin[d._mS[pos] - d.M, d._jS[pos]], L[d._mS[pos] - d.M, d._jS[pos]]
    assert np.abs(a - b).max() < 1e-12 * np.abs(a).max()


def test_fit_harmonics_exact():
    """DFT of exact samples of a trigonometric orbit recovers c[k, m] (Hermitian), and Fix(S) is preserved."""
    K, M, n, Ns = 3, 4, 5, 32
    rng = np.random.default_rng(4)
    c = rng.standard_normal((2 * K + 1, 2 * M + 1, n)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, n))
    c = gf.P_S(gf.make_real(c), -1)
    tau = 2 * np.pi * np.arange(Ns) / Ns
    samp = np.einsum('kmj,kl->lmj', c[:, M:], np.exp(1j * np.outer(gf.kvec(K), tau)))
    c2 = g.fit_harmonics(samp, K)
    assert np.abs(c2 - c).max() < 1e-12
    assert gf.S_defect(c2, -1) < 1e-12


def test_resume_bitwise():
    """run to t = 0.2 straight == run to 0.1, checkpoint, resume to 0.2."""
    with tempfile.TemporaryDirectory() as tmp:
        base = ['--layout', 'doc80_small', '--M', '8', '--dt', '0.01', '--K', '2', '--status', '1000',
                '--out', os.path.join(tmp, 'x.npz')]
        ck1, ck2 = os.path.join(tmp, 'a.npz'), os.path.join(tmp, 'b.npz')
        g.main(base + ['--t_end', '0.2', '--checkpoint', ck1])
        g.main(base + ['--t_end', '0.1', '--checkpoint', ck2])
        g.main(base + ['--t_end', '0.2', '--checkpoint', ck2])
        a, b = np.load(ck1), np.load(ck2)
        assert np.array_equal(a['hc'], b['hc']) and np.array_equal(a['lift'], b['lift'])


def test_lift_dae_unstable_nolift_stable():
    """documents WHY the DNS runs without the lift split: a short run on the lift basis grows, the no-lift one not."""
    out = {}
    for lift in (False, True):
        d = g.DNS(g.make_basis('doc80_small', lift), 16, 65.0, 1e-2, 3)
        c = np.zeros((d.nm, d.n), complex)
        c[1, d.B.vertex_idx[(int(np.argmin(np.abs(np.asarray(d.B.nodes) - 3))), 0)]] = 0.05
        hc, hN = [c] * 3, [d.explicit_split(c)] * 3
        for _ in range(250):
            cn = d.step(hc, hN, 0.58)
            hc, hN = [cn] + hc[:2], [d.explicit_split(cn)] + hN[:2]
        out[lift] = np.linalg.norm(hc[0])
    assert out[False] < 2 and (not np.isfinite(out[True]) or out[True] > 2 * out[False]), out


def test_chunked_explicit_matches_reference():
    """radially chunked advection (serial and any chunking) == the unchunked reference to rounding."""
    d = dns(False, M=12)
    c = rnd(d, 5)
    ref = d.explicit_ref(c)
    assert np.abs(d.explicit(c) - ref).max() < 1e-13 * np.abs(ref).max()
    cr = np.concatenate([c.real, c.imag], 0)
    R = np.zeros_like(ref); sA = np.zeros(d.nm, complex); sB = np.zeros(d.nm, complex)
    for ch in d.make_chunks(37):
        loc, a, b = d.nl_chunk(cr, ch)
        R[:, ch[2]] += loc; sA += a; sB += b
    assert np.abs(d._nl_finish(R, sA, sB) - ref).max() < 1e-13 * np.abs(ref).max()


def _serial_steps(d, c, k, D=0.9):
    hc, hN = [c], [d.explicit_split(c)]
    for _ in range(k):
        o = d.order_f
        H = hc + [hc[-1]] * (o - len(hc)); HN = hN + [hN[-1]] * (o - len(hN))
        cn = d.step(H, HN, D)
        hc, hN = ([cn] + hc)[:o], ([d.explicit_split(cn)] + hN)[:o]
    return hc[0]


def test_pool_matches_serial():
    """DNSPool (forked workers: radial NL chunks, per-m LU, fused step) == serial stepper, with and without
    the --rowb-dt closure; also the pooled explicit / mass / block solve."""
    for rowb_dt in (False, True):
        d = g.DNS(g.make_basis('doc80_small', False), 10, 65.0, 1e-2, 3, rowb_dt=rowb_dt)
        c = rnd(d, 6)
        N, Ma, S = d.explicit(c), d.apply_mass(c), d.solve_blocks(c)
        ref = _serial_steps(d, c, 5)
        d.enable_parallel(3)
        try:
            assert np.abs(d.explicit(c) - N).max() < 1e-13 * np.abs(N).max()
            assert np.abs(d.apply_mass(c) - Ma).max() < 1e-13 * np.abs(Ma).max()
            assert np.abs(d.solve_blocks(c) - S).max() < 1e-9 * np.abs(S).max()
            d.pool.set_history([c], [d.explicit_split(c)])
            for _ in range(5):
                cn = d.pool.advance(0.9)
            assert np.abs(cn - ref).max() < 1e-9 * np.abs(ref).max(), (rowb_dt, np.abs(cn - ref).max())
        finally:
            d.pool.close()


def test_rowb_dt_row():
    """--rowb-dt: after a step, B(0)T + lambda_e-derivative term (SBDF d/dt of the traces) vanishes."""
    d = g.DNS(g.make_basis('doc80_small', False), 8, 65.0, 1e-2, 2, rowb_dt=True)
    c1 = rnd(d, 7, 1e-3); c0 = rnd(d, 8, 1e-3)
    N1, N0 = d.explicit_split(c1), d.explicit_split(c0)
    cn = d.step([c1, c0], [N1, N0], 0.9)
    g0, a, _ = g.SBDF[2]
    T = [d.traces_full(x) for x in (cn, c1, c0)]
    dT = (g0 * T[0] - a[0] * T[1] - a[1] * T[2]) / d.dt_f
    row = d.Bcat @ T[0][:3].ravel() - T[0][3] + d.rowB_const + d.Bdtcat @ dT[:3].ravel()
    assert np.abs(row).max() < 1e-9 * np.abs(T[0]).max(), np.abs(row).max()


def test_init_prolong_and_pooled_cli():
    """--init prolongs a small-M checkpoint (m zero-padded, same radial basis => exact copy) and the pooled CLI
    (--workers 2) continues it; the pooled run tracks the serial one."""
    with tempfile.TemporaryDirectory() as tmp:
        ck1 = os.path.join(tmp, 'a.npz')
        base = ['--layout', 'doc80_small', '--dt', '0.01', '--K', '2', '--status', '1000', '--out', os.path.join(tmp, 'x.npz')]
        g.main(base + ['--M', '8', '--t_end', '0.1', '--checkpoint', ck1])
        c1 = np.load(ck1)['hc'][0]
        d = dns(False, M=12)
        class A:  # noqa
            Ns = 8
        r = g.Runner(d, A())
        r.init_from(ck1)
        assert np.abs(r.hc[0][:9] - c1).max() < 1e-12 * np.abs(c1).max() and not np.any(r.hc[0][9:])
        out = {}
        for w in ('0', '2'):
            ck = os.path.join(tmp, 'b%s.npz' % w)
            g.main(base + ['--M', '12', '--init', ck1, '--t_end', '0.3', '--checkpoint', ck, '--workers', w])
            z = np.load(ck)
            out[w] = z['hc'][0]
            assert np.isclose(json_t(z), 0.3, atol=1e-9)
        assert np.abs(out['0'] - out['2']).max() < 1e-9 * np.abs(out['0']).max()


def test_package_size_spec_roundtrip():
    """B1: doc80-layout output is labelled 'doc80[_small],M,K,Lx' (never '28,64,...') and round-trips through
    gal_core: length, unpack, residual finite; doc80 (production nodes) length check for both lift flags."""
    M, K = 6, 2
    d = dns(False, M=M)
    c0 = rnd(d, 1)
    c = np.zeros((2 * K + 1, 2 * M + 1, d.n), complex)
    c[K, M:] = c0[:M + 1]
    c[K, :M] = np.conj(c0[M:0:-1])
    c[K + 1, M:] = 0.3 * c0[:M + 1]
    c[K - 1] = np.conj(c[K + 1, ::-1])
    for lift in (False, True):
        cc = c if not lift else c @ g.hermite_transfer(d.B, g.make_basis('doc80_small', True)).T
        x, meta, size = g.package(cc, 0.88, 'doc80_small', M, K, lift, Re=65.0)
        assert size == 'doc80_small,%d,%d,L%d' % (M, K, lift) and meta['size_spec'] == size
        assert meta['size']['elems'] == -1 and meta['n_radial'] == gc._core_for(size).n
        assert x.size == gc.x_len(size)
        gc.check_meta(meta, size)
        c2, Om = gc.unpack_x(x, meta['size'])
        assert Om == 0.88 and c2.shape == (2 * K + 1, 2 * M + 1, meta['n_radial'])
        r = gc.residual(x, size)
        assert np.all(np.isfinite(r)) and r.size == x.size
    for lift, n in ((False, 1449), (True, 1452)):
        B = g.make_basis('doc80', lift)
        assert B.n == n
        cz = np.zeros((3, 5, n), complex)
        x, meta, size = g.package(cz, 0.9, 'doc80', 2, 1, lift, Re=65.0)
        assert size == 'doc80,2,1,L%d' % lift and x.size == gc.x_len(size) == gf.fixS_dim(1, 2, -1) * n + 1
        assert gc.unpack_x(x, size)[0].shape == (3, 5, n)
    assert g.out_size_spec('16,10', 48, 16, False) == gc.size_str('16,10,48,16,L0')


def test_lift_output_residual_is_row_scaling():
    """S3 smoke finding: the raw gal_core residual of the lift-basis output is ~1e3x the DNS-basis one only in the
    lift-element rows (test functions with ||A y|| ~ 1e7-1e8); the test-norm-scaled residual agrees."""
    M, K = 6, 1
    d = dns(False, M=M)
    f = d.B.project(lambda r: 0.3 * (r - 1) ** 2 * np.exp(-(r - 1) / 3.0))     # smooth orbit-like state
    c = np.zeros((2 * K + 1, 2 * M + 1, d.n), complex)
    c[K, M + 1], c[K, M - 1] = f / 2j, -f / 2j
    c[K + 1, M + 2] = c[K - 1, M - 2] = 0.3 * f
    Bl = g.make_basis('doc80_small', True)
    cl = c @ g.hermite_transfer(d.B, Bl).T
    o1, _ = g.verify_core(d.B, c, 0.9, 65.0, K, M, log=lambda *a: None)
    o2, _ = g.verify_core(Bl, cl, 0.9, 65.0, K, M, log=lambda *a: None)
    assert o2['total'] > 10 * o1['total'] and o2['lift rows'] > 0.99 * o2['total']   # the raw blow-up: lift rows
    assert abs(o2['non-lift rows'] - o1['interior']) < 1e-6 * o1['interior']       # same function, same rows
    assert abs(o2['scaled interior'] - o1['scaled interior']) < 1e-6 * o1['scaled interior']
    assert o2['scaled trace'] < o1['scaled trace']                 # lift traces are not worse once scaled


def test_pool_worker_death_aborts():
    """M1: a SIGKILLed worker -> PoolDead promptly (no barrier hang), all workers reaped."""
    import signal, time
    d = g.DNS(g.make_basis('doc80_small', False), 8, 65.0, 1e-2, 3, workers=2)
    pool = d.pool
    c = rnd(d, 3)
    pool.set_history([c], [d.explicit_split(c)])
    pool.advance(0.0)
    os.kill(pool.procs[1].pid, signal.SIGKILL)
    t = time.time()
    try:
        pool.advance(0.0)
    except g.PoolDead:
        pass
    else:
        raise AssertionError('no PoolDead')
    assert time.time() - t < 60 and not pool.procs


def _cli(tmp, extra, **kw):
    import subprocess
    cmd = [sys.executable, os.path.join(os.path.dirname(HERE), 'gal_dns.py'), '--layout', 'doc80_small', '--M', '8',
           '--dt', '0.01', '--K', '2', '--status', '100000', '--out', os.path.join(tmp, 'x.npz'),
           '--checkpoint', os.path.join(tmp, 'ck.npz')] + extra
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, **kw)


def test_sigterm_checkpoint_and_resume_guard():
    """M2/M5: group-wide SIGTERM with --workers 2 -> master checkpoints, stops the pool, exit 7, no orphans;
    resume refuses a different --Re / --rowb-dt / --M (exit 6) and accepts the same physics."""
    import signal, time, subprocess
    with tempfile.TemporaryDirectory() as tmp:
        p = _cli(tmp, ['--t_end', '1e6', '--workers', '2', '--ck_every', '50'], start_new_session=True)
        ck = os.path.join(tmp, 'ck.npz')
        t0 = time.time()
        while not os.path.exists(ck) and time.time() - t0 < 120 and p.poll() is None:
            time.sleep(0.2)
        assert os.path.exists(ck), p.communicate()[0]
        os.killpg(p.pid, signal.SIGTERM)
        out = p.communicate(timeout=120)[0]
        assert p.returncode == 7, (p.returncode, out)
        assert 'SIGTERM: checkpoint' in out, out
        time.sleep(0.5)
        left = subprocess.run(['pgrep', '-g', str(p.pid)], capture_output=True, text=True).stdout.split()
        assert not left, left
        import json as _j
        meta = _j.loads(str(np.load(ck)['meta']))
        assert meta['Re'] == 65.0 and meta['rowb_dt'] is False and meta['dtn'] == 'symbol'
        for extra in (['--Re', '60'], ['--rowb-dt'], ['--M', '10']):
            q = _cli(tmp, ['--t_end', '0.01'] + extra)
            o = q.communicate(timeout=120)[0]
            assert q.returncode == 6 and 'REFUSING' in o, (extra, q.returncode, o)
        t_ck = meta['t']
        q = _cli(tmp, ['--t_end', '%.4f' % (t_ck + 0.05)])
        o = q.communicate(timeout=120)[0]
        assert q.returncode == 2 and 'resumed' in o, o


def test_worker_kill_cli_exit9():
    """M1 end to end: SIGKILL one worker mid-run -> checkpoint of the last complete step, exit 9, resumable."""
    import signal, time, subprocess
    with tempfile.TemporaryDirectory() as tmp:
        p = _cli(tmp, ['--t_end', '1e6', '--workers', '2', '--ck_every', '50'], start_new_session=True)
        ck = os.path.join(tmp, 'ck.npz')
        t0 = time.time()
        while not os.path.exists(ck) and time.time() - t0 < 120 and p.poll() is None:
            time.sleep(0.2)
        kids = subprocess.run(['pgrep', '-P', str(p.pid)], capture_output=True, text=True).stdout.split()
        me = open('/proc/%d/cmdline' % p.pid, 'rb').read()
        kids = [k for k in kids if open('/proc/%s/cmdline' % k, 'rb').read() == me]   # forked workers only
        assert kids, 'no workers'
        os.kill(int(kids[0]), signal.SIGKILL)
        try:
            out = p.communicate(timeout=180)[0]
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            raise
        assert p.returncode == 9 and 'ABORT' in out, (p.returncode, out)
        time.sleep(0.5)
        assert not subprocess.run(['pgrep', '-g', str(p.pid)], capture_output=True, text=True).stdout.split()
        z = np.load(ck)
        assert np.all(np.isfinite(z['hc'])) and len(z['hN']) >= 1
        q = _cli(tmp, ['--t_end', '%.4f' % (json_t(z) + 0.03)])
        o = q.communicate(timeout=120)[0]
        assert q.returncode == 2 and 'resumed' in o, o


def json_t(z):
    import json
    return json.loads(str(z['meta']))['t']


def test_dns_memory_model():
    """dns_memory_gb: monotone in workers and M, conservative vs the sandbox PSS calibration, production < 55 GB."""
    f = g.dns_memory_gb
    assert f('16,14,160', 4) >= 0.24 and f('doc80,100', 2) >= 0.61          # measured PSS (process tree)
    assert f('16,14,160', 32) > f('16,14,160', 4) > f('16,14,160', 0) > 0
    assert f('doc80,603', 120) > f('doc80,270', 120) > f('doc80_small,10', 0)
    assert f('doc80,603', 120) < 55 and f('16,10,48', 8) < 2
    assert f('16,14,160', 1) == f('16,14,160', 0)
    for bad in ('16,160', '16'):
        try:
            f(bad, 1)
        except Exception:
            pass
        else:
            raise AssertionError(bad)


def test_run_gal_dns_memcheck_exit12():
    """run_gal aborts with exit 12 BEFORE starting a DNS whose model exceeds MEMCAP_GB."""
    import subprocess
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, GAL_SMOKE='1', STAGES='0', MEMCAP_GB='0.01', WORK=tmp)
        p = subprocess.run(['bash', os.path.join(os.path.dirname(HERE), 'run_gal.sh')], env=env,
                           capture_output=True, text=True, timeout=120)
        assert p.returncode == 12, (p.returncode, p.stdout[-800:], p.stderr[-800:])
        assert 'NOT starting DNS' in p.stdout and not os.path.exists(os.path.join(tmp, 'logs', 's0_dns.log'))


if __name__ == '__main__':
    import time
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            t = time.time()
            f()
            print('ok', name, '%.1fs' % (time.time() - t), flush=True)
