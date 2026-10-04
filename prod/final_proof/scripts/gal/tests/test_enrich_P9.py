"""P9 (ENRICH_SPEC v90): off => outputs identical to live; on => diagnostics/def350 field path run with a stubbed basis."""
import os, sys, re, json, subprocess, importlib.util, types
import numpy as np, pytest
P9 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GAL = P9; REFT = os.path.join(GAL, 'tests', 'enrich_ref')  # v91: live; refs = pre-merge
SC = os.path.dirname(GAL); P9 = GAL
SD = '/tmp/claude-0/sd'
NPZ = [os.path.join(SD, f) for f in ('s100.npz', 'r100.npz')]
ENV = dict(os.environ, OMP_NUM_THREADS='1', PYTHONPATH=os.pathsep.join([GAL, SC, os.path.join(SC, 'a232')])); ENV.pop('GAL_ENRICH', None)


def _load(path, name):
    sys.path.insert(0, GAL)
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m


def _meta(f):
    z = np.load(f, allow_pickle=True); return z['x'], json.loads(str(z['meta']))


def _strip(t): return re.sub(r'\[\d+\.\d+s\]', '', t)


@pytest.mark.parametrize('f', NPZ)
def test_diagnostics_off_identical(f):
    live = _load(os.path.join(REFT, 'gal', 'gal_core.py'), 'gc_live'); new = _load(os.path.join(GAL, 'gal_core.py'), 'gc_p9')
    x, meta = _meta(f); size = meta['size']['spec'] if isinstance(meta['size'], dict) else meta['size']
    for m in (live, new):
        m.set_re(float(meta.get('Re', 65.0)))
    r = live.residual(x, size)
    assert live.diagnostics(r, size) == new.diagnostics(r, size)


def _run(script, *a, cwd=None):
    return subprocess.run([sys.executable, script, *a], capture_output=True, text=True, env=dict(ENV, GAL_R=repr(_meta(a[0])[1].get('R', 100.0))),
                          cwd=cwd, timeout=1200)


@pytest.mark.parametrize('rel', ['a350/def350.py', 'a232/trace232.py', 'a339/resid340.py'])
def test_scripts_off_identical(rel):
    f = NPZ[1]
    a, b = _run(os.path.join(REFT, rel), f, cwd=GAL), _run(os.path.join(SC, rel), f, cwd=GAL)
    assert a.returncode == b.returncode
    assert _strip(a.stdout) == _strip(b.stdout), (a.stderr[-2000:], b.stderr[-2000:])


class StubBasis:
    """poly part = a live basis; n_enr extra slots on element 3 with W = e^{i kap_k (r-a)} * bubble(n) of the live basis."""
    def __init__(self, base, e=3, kap=0.42, ne=2):
        self.b0, self.n_poly = base, base.n
        jb = sorted(j for (ee, n), j in base.bubble_idx.items() if ee == e)[:ne]
        self.jb, self.a, self.kap = jb, float(base.elems[e][0]), kap
        self.n_enr = len(jb); self.n = self.n_poly + self.n_enr
        self.enr_slice = slice(self.n_poly, self.n); self.enr_elems = (e,)
        self.enrich_idx = {(e, i): self.n_poly + i for i in range(self.n_enr)}
        for k in ('nodes', 'elems', 'bubble_idx', 'vertex_idx', 'deg', 'trace_idx', 'quad'):
            if hasattr(base, k): setattr(self, k, getattr(base, k))
        self.dof_elem = getattr(base, 'dof_elem', None)

    def eval(self, r, d=0, k=None):
        from math import comb
        P = self.b0.eval(r, d).astype(complex); E = np.zeros((len(r), self.n_enr), complex)
        if k:
            kk = self.kap * abs(k); ph = np.exp(1j * kk * (np.asarray(r) - self.a))
            for j in range(d + 1):
                E += comb(d, j) * (1j * kk) ** (d - j) * ph[:, None] * self.b0.eval(r, j)[:, self.jb]
            if k < 0: E = E.conj()
        return np.concatenate([P, E], 1)


def test_diagnostics_on_stub():
    gc = _load(os.path.join(GAL, 'gal_core.py'), 'gc_p9b')
    x, meta = _meta(NPZ[1]); size = meta['size']['spec']
    gc.set_re(float(meta.get('Re', 65.0)))
    C = gc._core_for(size); base_d = gc.diagnostics(gc.residual(x, size), size)
    sb = StubBasis(C.basis); n = sb.n
    C2 = types.SimpleNamespace(K=C.K, M=C.M, n=n, mv=C.mv, basis=sb)
    nk = gc.gf.fixS_dim(C.K, C.M, -1)
    R0 = gc.gf.unpack(np.asarray(gc.residual(x, size)[:-1]).reshape(-1, C.n), C.K, C.M, -1)
    R = np.zeros(R0.shape[:2] + (n,), complex); R[..., :C.n] = R0; R[..., C.n:] = 1e-3
    r = np.concatenate([gc.gf.pack(R, -1).reshape(-1), [gc.residual(x, size)[-1]]])
    orig = gc._core_for; gc._core_for = lambda s: C2
    try:
        d = gc.diagnostics(r, size)
    finally:
        gc._core_for = orig
    assert 'enr' in d and d['enr'] > 0
    assert np.isclose(d['enr'], np.linalg.norm(gc.gf.unpack(gc.gf.pack(R, -1), C.K, C.M, -1)[:, :, sb.enr_slice]))
    for kk, v in base_d.items():          # per-element keys unchanged (enr slots never assigned to an element)
        if kk.startswith('el=') or kk == 'trace': assert np.isclose(d[kk], v, rtol=1e-12)
    # stub eval contract used by def350.psi_derivs: k<0 conj, k=0 enr cols zero, d=1 vs FD
    rr = np.linspace(*sb.elems[3], 7)[1:-1]
    assert np.allclose(sb.eval(rr, 2, -1), sb.eval(rr, 2, 1).conj()); assert not sb.eval(rr, 0, 0)[:, sb.enr_slice].any()
    h = 1e-6; fd = (sb.eval(rr + h, 0, 2) - sb.eval(rr - h, 0, 2)) / (2 * h)
    assert np.allclose(fd, sb.eval(rr, 1, 2), atol=1e-6)
