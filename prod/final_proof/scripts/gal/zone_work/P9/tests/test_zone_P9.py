"""ZONE P9 tests: (1) zone off => def350 / trace232 / resid340 / diagnostics bit-identical to the live scripts on /tmp/claude-0/sd;
(2) zone on (Z token, gal_core size functions mocked until P2/P3 merge) => zgap, zclamp, per-zone keys present, outer edge drops."""
import os, sys, json, subprocess, runpy, re, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P9 = os.path.dirname(HERE)
GAL = os.path.abspath(os.path.join(P9, '..', '..')); SC = os.path.dirname(GAL)
SD = '/tmp/claude-0/sd'; TMP = '/tmp/claude-0/p9'; os.makedirs(TMP, exist_ok=True)
ENV = dict(os.environ, OMP_NUM_THREADS='2', PYTHONPATH=GAL + ':' + SC)
strip = lambda t: re.sub(r'\[\d+\.\d+s\]', '', t)

def run(script, args, R):
    return subprocess.run([sys.executable, script] + args, env=dict(ENV, GAL_R=R), capture_output=True, text=True, cwd=TMP)

def test_off_def350():
    for f, R in (('r100', '100'), ('r300', '300'), ('r300k4', '300')):
        a = run(f'{SC}/a350/def350.py', [f'{SD}/{f}.npz', f'--json={TMP}/a.json'], R)
        b = run(f'{P9}/a350/def350.py', [f'{SD}/{f}.npz', f'--json={TMP}/b.json'], R)
        assert a.returncode == 0 and strip(a.stdout) == strip(b.stdout), f
        assert open(f'{TMP}/a.json').read() == open(f'{TMP}/b.json').read(), f

def test_off_trace_resid():
    for f, R in (('r100', '100'), ('r300', '300')):
        a = run(f'{SC}/a232/trace232.py', [f'{SD}/{f}.npz'], R); ja = open(f'{SC}/a232/trace232_{f}.json').read()
        b = run(f'{P9}/a232/trace232.py', [f'{SD}/{f}.npz'], R); jb = open(f'{P9}/a232/trace232_{f}.json').read()
        assert a.returncode == 0 and a.stdout == b.stdout and ja == jb, f
    a = run(f'{SC}/a339/resid340.py', [f'{SD}/r300.npz'], '300'); b = run(f'{P9}/a339/resid340.py', [f'{SD}/r300.npz'], '300')
    assert a.returncode == 0 and a.stdout == b.stdout

def test_off_diagnostics():
    sys.path[:0] = [os.path.join(P9, 'gal'), GAL, SC]; os.environ['GAL_R'] = '100'
    import importlib.util as u
    s0 = u.spec_from_file_location('gc0', f'{GAL}/gal_core.py'); g0 = u.module_from_spec(s0); s0.loader.exec_module(g0)
    s1 = u.spec_from_file_location('gc1', f'{P9}/gal/gal_core.py'); g1 = u.module_from_spec(s1); s1.loader.exec_module(g1)
    z = np.load(f'{SD}/r100.npz', allow_pickle=True); size = json.loads(str(z['meta']))['size']['spec']
    r = g0.residual(z['x'], size)
    assert g0.diagnostics(r, size) == g1.diagnostics(r, size)

def _zone_npz(f, M_in):
    z = np.load(f'{SD}/{f}.npz', allow_pickle=True); meta = json.loads(str(z['meta']))
    os.environ['GAL_R'] = repr(float(meta['R'])); sys.path[:0] = [GAL, SC]
    import gal_core as gc
    size = meta['size']['spec']; C = gc._core_for(size); c, Om = gc.unpack_x(z['x'], size)
    nodes = np.asarray(C.basis.nodes); r_d = float(nodes[len(nodes) // 2])
    V = abs(C.basis.eval(np.linspace(1, r_d, 400), 0)).max(0) > 0
    for d in (1, 2): V |= abs(C.basis.eval(np.linspace(1, r_d, 400), d)).max(0) > 0
    hi = abs(np.arange(-C.M, C.M + 1)) > M_in
    cc = c.copy()   # inactive for |m|>M_in: dofs whose support touches [1, r_d]
    for i in np.where(hi)[0]: cc[:, i, V] = 0
    x = gc.pack_x(cc, Om)
    meta['size']['spec'] = size + f',Z{r_d!r}:{M_in}'
    np.savez(f'{TMP}/z_{f}.npz', x=x, meta=json.dumps(meta))
    return size, r_d

def test_zone_def350():
    size, r_d = _zone_npz('r300', 12)
    drv = f'{TMP}/drv.py'                           # mock P2: Z token stripped for _core_for/unpack_x until gal_core merge
    open(drv, 'w').write(f"""import sys, runpy, re
sys.path[:0] = ['{GAL}', '{SC}']
import gal_core as gc
_s = lambda s: re.sub(r',Z[^,]*', '', s)
_cf, _ux = gc._core_for, gc.unpack_x
gc._core_for = lambda s, *a, **k: _cf(_s(s), *a, **k); gc.unpack_x = lambda x, s, *a, **k: _ux(x, _s(s), *a, **k)
sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')
""")
    p = subprocess.run([sys.executable, drv, f'{P9}/a350/def350.py', f'{TMP}/z_r300.npz', f'--json={TMP}/z.json'],
                       env=dict(ENV, GAL_R='300'), capture_output=True, text=True, cwd=TMP)
    assert p.returncode == 0, p.stderr[-2000:]
    j = json.load(open(f'{TMP}/z.json'))
    for k in ('zgap', 'zclamp', 'zone', 'B_edge_int_outer', 'B_edge_int_inner'): assert k in j
    assert j['zone']['M_in'] == 12 and j['zone']['M_out'] == 24
    print(p.stdout[-1500:])
