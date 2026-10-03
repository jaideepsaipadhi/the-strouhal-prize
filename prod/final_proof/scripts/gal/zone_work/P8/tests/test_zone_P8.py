"""ZONE P8 tests: prolong_gal zone cut, round trip, meta refusal, DNS/seed refusal (exit 6), tiny orbit (integration).
Run: python3 zone_work/P8/tests/test_zone_P8.py   (from gal/).  Mocks the P1/P2/P3 API where it is not yet merged."""
import os, sys, types, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P8 = os.path.dirname(HERE); GAL = os.path.dirname(os.path.dirname(P8))
sys.path[:0] = [P8, GAL]
import importlib.util
def _load(name):           # staged copies (some gal module re-prepends gal/ to sys.path)
    sp = importlib.util.spec_from_file_location(name, os.path.join(P8, name + ".py"))
    mod = importlib.util.module_from_spec(sp); sys.modules[name] = mod; sp.loader.exec_module(mod); return mod
import gal_core as gc, gal_fourier as gf
gn = _load("gal_newton")

class MockZone:
    """Minimal ZoneLayout (ZONE_SPEC sec.2): act[m,j] for M_in<|m| only on functions supported in [r_d, R]."""
    def __init__(self, basis, M_in, M_out, i_d):
        r_d = basis.nodes[i_d]; n = basis.n
        outer = np.array([basis.support(j)[0] >= r_d - 1e-12 for j in range(n)]) if hasattr(basis, "support") else \
            np.arange(n) >= 3 * (i_d + 1)                     # fallback: vertex-major ordering stand-in
        self.act = np.ones((2 * M_out + 1, n), bool)
        for m in range(-M_out, M_out + 1):
            if abs(m) > M_in:
                self.act[m + M_out] = outer
        self.n_out = int(outer.sum())

SIZE = "4,6,6,1"
def _rand_c(C, seed=0):
    rng = np.random.default_rng(seed)
    c = rng.standard_normal((2 * C.K + 1, 2 * C.M + 1, C.n)) + 1j * rng.standard_normal((2 * C.K + 1, 2 * C.M + 1, C.n))
    return gf.P_S(gf.make_real(c), -1)

def test_zone_cut_and_roundtrip():
    C = gc._core_for(gc.size_str(SIZE))
    zl = MockZone(C.basis, 3, C.M, 2)
    assert (~zl.act).any() and zl.act.any()
    c = _rand_c(C)
    cz = gn.zone_cut(c, zl, log=lambda *a: None)
    assert np.all(cz[:, ~zl.act] == 0) and np.array_equal(cz[:, zl.act], c[:, zl.act])
    assert gn.LAST_ZCUT["abs"] > 0 and abs(gn.LAST_ZCUT["rel"] - np.linalg.norm(c[:, ~zl.act]) / np.linalg.norm(c)) < 1e-14
    # cut of a zone field is a no-op (zone -> zone same layout; zone -> single embedding exact)
    cz2 = gn.zone_cut(cz, zl, log=lambda *a: None)
    assert np.array_equal(cz2, cz) and gn.LAST_ZCUT["abs"] == 0
    # reality / Fix(S) preserved by the cut (act is k-independent, symmetric in m)
    assert np.allclose(gf.P_S(gf.make_real(cz), -1), cz, atol=1e-14)

def test_prolong_gal_single_to_zone_to_single():
    """single(M_s=4) -> 'zone'(M_out=6) via prolong_gal with a zone dst core (mocked Core.zone), then -> single(M_out)."""
    src, dst = gc.size_str("4,6,4,1"), gc.size_str(SIZE)
    Cs, Cd = gc._core_for(src), gc._core_for(dst)
    zl = MockZone(Cd.basis, 3, Cd.M, 2)
    x = gc.pack_x(_rand_c(Cs, 1), 0.7).real
    real_cf = gc._core_for
    zcore = types.SimpleNamespace(**{k: getattr(Cd, k) for k in ("K", "M", "basis", "n")}, zone=zl)
    gc._core_for = lambda s: zcore if s == dst else real_cf(s)
    msgs = []
    try:
        xz = gn.prolong_gal(x, src, dst, log=msgs.append)
    finally:
        gc._core_for = real_cf
    cz, Om = gc.unpack_x(xz, dst)
    assert Om == 0.7 and np.all(cz[:, ~zl.act] == 0)
    assert msgs and "WARNING" in msgs[0]                        # random seed has O(1) inner content above M_in
    xs = gn.prolong_gal(xz, dst, dst)                             # zone -> single(M_out): exact embedding
    assert np.array_equal(xs, xz)
    # modes |m| <= M_in identical to the plain single-zone prolongation
    xp, _ = gc.unpack_x(gn.prolong_gal(x, src, dst), dst)
    M = Cd.M
    assert np.allclose(cz[:, M - 3:M + 4], xp[:, M - 3:M + 4], atol=1e-14)

def test_check_zone_meta():
    real = gn.zone_tok
    gn.zone_tok = lambda s: (s.get("zone") if isinstance(s, dict) else None) and tuple(s["zone"])
    try:
        gn.check_zone_meta({"size": {"zone": [60.0, 12]}}, {"zone": [60.0, 12]})
        for bad in ({"size": {"zone": [60.0, 10]}}, {"size": {}}):
            try: gn.check_zone_meta(bad, {"zone": [60.0, 12]}); raise AssertionError("no refusal")
            except ValueError: pass
    finally:
        gn.zone_tok = real

def _run(args, env_extra):
    env = dict(os.environ, **env_extra); env["PYTHONPATH"] = P8 + os.pathsep + GAL
    return subprocess.run([sys.executable] + args, cwd=GAL, env=env, capture_output=True, text=True, timeout=300)

def test_dns_refuses_zone():
    gal_dns = _load("gal_dns")
    assert gal_dns.zone_refusal("6,10") is None or os.environ.get("GAL_ZONE")
    assert gal_dns.zone_refusal("6,10,24,2,Z60.0:12") and gal_dns.zone_refusal("6,10", "6,10,24,2,Z0") is None or os.environ.get("GAL_ZONE")
    base = [os.path.join(P8, "gal_dns.py"), "--size", "6,10", "--M", "12", "--dt", "1e-3", "--t_end", "1"]
    r = _run(base, {"GAL_ZONE": "~60,12,24"})
    assert r.returncode == 6 and "single-zone only" in (r.stdout + r.stderr), (r.returncode, r.stderr[-400:])
    r = _run(base + ["--prolong", "6,10,24,2,Z60.0:12"], {"GAL_ZONE": ""})
    assert r.returncode == 6, r.stderr[-400:]

def test_seed_refuses_zone():
    r = _run([os.path.join(P8, "gal_seed_hopf.py"), "--size", "6,10,24,2", "--out", "/dev/null"], {"GAL_ZONE": "~60,12,24"})
    assert r.returncode == 6, r.stderr[-400:]

def test_tiny_orbit_quadratic():
    """sec.11 #7 -- needs merged P1-P3 (Core.zone) and the single-zone M=12 tiny orbit; skipped otherwise."""
    seed = os.environ.get("ZONE_P8_SEED")
    if not (hasattr(gc, "zone_env") and seed and os.path.exists(seed)):
        print("  SKIP tiny orbit (needs integration + ZONE_P8_SEED=<R300 6,10,12,2,G40:15 orbit>)"); return
    out = os.path.join(HERE, "_tiny_zone.npz")
    if os.path.exists(out): os.remove(out)
    r = _run([os.path.join(P8, "gal_newton.py"), "--seed", seed, "--size", "6,10,24,2,G40:15,Z~60:12", "--out", out,
              "--tol", "1e-10", "--maxit", "15"], {"GAL_R": "300", "GAL_RE": "65", "GAL_ZONE": "~60,12,24"})
    assert r.returncode == 0, r.stdout[-1500:]
    import re
    R = [float(v) for v in re.findall(r"\|R\|=([0-9.eE+-]+)", r.stdout)]
    assert R[-1] <= 1e-10
    t = R[-4:]
    for a, b in zip(t[:-1], t[1:]):
        assert b <= max(10 * a * a / t[0], 1e-10), t       # quadratic: ratios at least squares (up to constant)

if __name__ == "__main__":
    fails = 0
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            try: f(); print("PASS", k)
            except Exception as e: fails += 1; print("FAIL", k, type(e).__name__, e)
    sys.exit(1 if fails else 0)
