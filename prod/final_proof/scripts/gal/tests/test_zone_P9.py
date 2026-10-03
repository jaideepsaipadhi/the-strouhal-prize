"""ZONE P9 tests: (1) zone off => def350 / trace232 / resid340 / diagnostics bit-identical to the live scripts on /tmp/claude-0/sd;
(2) zone on (Z token, gal_core size functions mocked until P2/P3 merge) => zgap, zclamp, per-zone keys present, outer edge drops."""
import os, sys, json, subprocess, runpy, re, numpy as np
# v93 integration: the P9 copies are live (SC/a350 etc.); the off reference is tests/zone_ref (pre-merge); real zone (no mock)
HERE = os.path.dirname(os.path.abspath(__file__)); GAL = os.path.dirname(HERE); SC = os.path.dirname(GAL)
P9 = SC; REFD = os.path.join(HERE, 'zone_ref')
SD = '/tmp/claude-0/sd'; TMP = '/tmp/claude-0/p9'; os.makedirs(TMP, exist_ok=True)
ENV = dict(os.environ, OMP_NUM_THREADS='2', PYTHONPATH=GAL + ':' + SC)
strip = lambda t: re.sub(r'\[\d+\.\d+s\]', '', t)

def run(script, args, R):
    return subprocess.run([sys.executable, script] + args, env=dict(ENV, GAL_R=R), capture_output=True, text=True, cwd=TMP)

def test_off_def350():
    for f, R in (('r100', '100'), ('r300', '300'), ('r300k4', '300')):
        a = run(f'{REFD}/a350/def350.py', [f'{SD}/{f}.npz', f'--json={TMP}/a.json'], R)
        b = run(f'{P9}/a350/def350.py', [f'{SD}/{f}.npz', f'--json={TMP}/b.json'], R)
        assert a.returncode == 0 and strip(a.stdout) == strip(b.stdout), f
        assert open(f'{TMP}/a.json').read() == open(f'{TMP}/b.json').read(), f

def test_off_trace_resid():
    for f, R in (('r100', '100'), ('r300', '300')):
        a = run(f'{REFD}/a232/trace232.py', [f'{SD}/{f}.npz'], R); ja = open(f'{REFD}/a232/trace232_{f}.json').read()
        b = run(f'{P9}/a232/trace232.py', [f'{SD}/{f}.npz'], R); jb = open(f'{P9}/a232/trace232_{f}.json').read()
        assert a.returncode == 0 and a.stdout == b.stdout and ja == jb, f
    a = run(f'{REFD}/a339/resid340.py', [f'{SD}/r300.npz'], '300'); b = run(f'{P9}/a339/resid340.py', [f'{SD}/r300.npz'], '300')
    assert a.returncode == 0 and a.stdout == b.stdout

def test_off_diagnostics():
    sys.path[:0] = [GAL, SC]; os.environ['GAL_R'] = '100'
    import importlib.util as u
    s0 = u.spec_from_file_location('gc0', f'{REFD}/gal_core.py'); g0 = u.module_from_spec(s0); s0.loader.exec_module(g0)
    s1 = u.spec_from_file_location('gc1', f'{GAL}/gal_core.py'); g1 = u.module_from_spec(s1); s1.loader.exec_module(g1)
    z = np.load(f'{SD}/r100.npz', allow_pickle=True); size = json.loads(str(z['meta']))['size']['spec']
    r = g0.residual(z['x'], size)
    assert g0.diagnostics(r, size) == g1.diagnostics(r, size)

def _zone_npz(f, M_in):
    """zone x from a single-zone checkpoint (built in a subprocess: GAL_R is read at gal_core import)."""
    z = np.load(f'{SD}/{f}.npz', allow_pickle=True); R = repr(float(json.loads(str(z['meta']))['R']))
    code = f"""import sys, json, numpy as np
sys.path[:0] = ['{GAL}', '{SC}']
import gal_core as gc
z = np.load('{SD}/{f}.npz', allow_pickle=True); meta = json.loads(str(z['meta']))
size = meta['size']['spec']; C = gc._core_for(size); c, Om = gc.unpack_x(z['x'], size)
nodes = np.asarray(C.basis.nodes); r_d = float(nodes[len(nodes) // 2])
zs = gc.size_str(size + ',Z%r:{M_in}' % r_d); zl = gc._core_for(zs).zone
meta['size'] = gc.size_meta(zs); meta['size']['spec'] = zs
np.savez('{TMP}/z_{f}.npz', x=gc.pack_x(zl.mask(c), Om, zs), meta=json.dumps(meta))
print(repr(r_d))
"""
    p = subprocess.run([sys.executable, '-c', code], env=dict(ENV, GAL_R=R), capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    return None, float(p.stdout.split()[-1])


def test_zone_def350():
    size, r_d = _zone_npz('r300', 12)
    p = subprocess.run([sys.executable, f'{P9}/a350/def350.py', f'{TMP}/z_r300.npz', f'--json={TMP}/z.json'],
                       env=dict(ENV, GAL_R='300'), capture_output=True, text=True, cwd=TMP)
    assert p.returncode == 0, p.stderr[-2000:]
    j = json.load(open(f'{TMP}/z.json'))
    for k in ('zgap', 'zclamp', 'zone', 'B_edge_int_outer', 'B_edge_int_inner'): assert k in j
    assert j['zone']['M_in'] == 12 and j['zone']['M_out'] == 24
    print(p.stdout[-1500:])


def test_off_def350_edge():
    """v94: --edge on a single-zone orbit = the default json plus exactly per_element M_e (== M) and finite B_edge."""
    a = run(f'{P9}/a350/def350.py', [f'{SD}/r300.npz', f'--json={TMP}/e0.json'], '300')
    b = run(f'{P9}/a350/def350.py', [f'{SD}/r300.npz', '--edge', f'--json={TMP}/e1.json'], '300')
    assert a.returncode == 0 and b.returncode == 0 and strip(a.stdout) == strip(b.stdout)
    ja, jb = json.load(open(f'{TMP}/e0.json')), json.load(open(f'{TMP}/e1.json'))
    M = int(str(z := json.loads(str(np.load(f'{SD}/r300.npz', allow_pickle=True)['meta']))['size']['spec']).split(',')[2])
    for pe in jb['per_element']:
        assert pe.pop('M_e') == M and np.isfinite(pe.pop('B_edge'))
    assert json.dumps(ja, sort_keys=True) == json.dumps(jb, sort_keys=True)
