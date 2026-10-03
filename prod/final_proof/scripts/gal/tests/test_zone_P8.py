"""ZONE P8 tests: prolong_gal zone cut, round trip, meta refusal, DNS/seed refusal (exit 6), tiny orbit (integration).
Run: python3 zone_work/P8/tests/test_zone_P8.py   (from gal/).  Mocks the P1/P2/P3 API where it is not yet merged."""
import os, sys, types, subprocess
import numpy as np
# v93 integration: P8 copies == live gal/; MockZone replaced by the real gal_zone.ZoneLayout / zone Core
HERE = os.path.dirname(os.path.abspath(__file__)); GAL = os.path.dirname(HERE); P8 = GAL
sys.path[:0] = [P8, GAL]
import importlib.util
def _load(name):           # staged copies (some gal module re-prepends gal/ to sys.path)
    sp = importlib.util.spec_from_file_location(name, os.path.join(P8, name + ".py"))
    mod = importlib.util.module_from_spec(sp); sys.modules[name] = mod; sp.loader.exec_module(mod); return mod
import gal_core as gc, gal_fourier as gf
gn = _load("gal_newton")

def MockZone(basis, M_in, M_out, i_d, K=1):
    import gal_zone
    return gal_zone.ZoneLayout(basis, K, basis.nodes[i_d], M_in, M_out)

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
    """single(M_s=4) -> zone(M_out=6, M_in=3, r_d = node 2) via prolong_gal (real zone Core), then -> single(M_out)."""
    src, sgl = gc.size_str("4,6,4,1"), gc.size_str(SIZE)
    Cs, C1 = gc._core_for(src), gc._core_for(sgl)
    dst = gc.size_str(SIZE + ",Z%r:3" % float(C1.basis.nodes[2]))
    Cd = gc._core_for(dst); zl = Cd.zone
    x = gc.pack_x(_rand_c(Cs, 1), 0.7).real
    msgs = []
    xz = gn.prolong_gal(x, src, dst, log=msgs.append)
    assert len(xz) == zl.x_len
    cz, Om = gc.unpack_x(xz, dst)
    assert Om == 0.7 and np.all(cz[:, ~zl.act] == 0)
    assert msgs and "WARNING" in msgs[0]                        # random seed has O(1) inner content above M_in
    xs = gn.prolong_gal(xz, dst, sgl)                             # zone -> single(M_out): exact embedding
    cs, _ = gc.unpack_x(xs, sgl)
    assert np.array_equal(cs, cz)
    xz2 = gn.prolong_gal(xs, sgl, dst)                            # and back: exact
    assert np.array_equal(xz2, xz)
    xp, _ = gc.unpack_x(gn.prolong_gal(x, src, sgl), sgl)        # |m| <= M_in identical to plain prolongation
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

def _run(args, env_extra, timeout=300):
    env = dict(os.environ, **env_extra); env["PYTHONPATH"] = P8 + os.pathsep + GAL
    return subprocess.run([sys.executable] + args, cwd=GAL, env=env, capture_output=True, text=True, timeout=timeout)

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
    """sec.11 #7 -- single-zone M=12 R300 orbit (6,10,12,2,G40:15) -> two-zone 6,10,16,2,G40:15,Z~60:12 (Fix A3:
    M_out 16, not 24; zcut is exactly 0 since M_in = 12 = seed M; ~4-5 min on 2 idle cores, 4 Newton steps
    9.5e-2 -> 3.2e-3 -> 2.7e-5 -> 1.5e-9).  Seed: ZONE_P8_SEED, else /tmp/claude-0/zv/s12.npz (recipe: gal_newton
    from an R300 single-zone orbit to 6,10,12,2,G40:15).  Subprocess timeout ZONE_P8_TIMEOUT s (default 1200)."""
    seed = os.environ.get("ZONE_P8_SEED") or "/tmp/claude-0/zv/s12.npz"
    if not (hasattr(gc, "zone_env") and seed and os.path.exists(seed)):
        print("  SKIP tiny orbit (needs integration + ZONE_P8_SEED=<R300 6,10,12,2,G40:15 orbit>)"); return
    out = os.path.join(HERE, "_tiny_zone.npz")
    for f in (out, out + ".status"):
        if os.path.exists(f): os.remove(f)
    r = _run([os.path.join(P8, "gal_newton.py"), "--seed", seed, "--size", "6,10,16,2,G40:15,Z~60:12", "--out", out,
              "--tol", "1e-8", "--maxit", "8"], {"GAL_R": "300", "GAL_RE": "65", "GAL_ZONE": "~60,12,16"},
             timeout=float(os.environ.get("ZONE_P8_TIMEOUT", "1200")))
    assert r.returncode == 0, (r.stdout + r.stderr)[-1500:]
    log = r.stdout + r.stderr
    assert "zone cut: removed |dc| = 0.000e+00" in log, log[-1500:]
    import re
    R = [float(v) for v in re.findall(r"\|R\|=([0-9.eE+-]+)", r.stdout)] or \
        [float(v) for v in re.findall(r"\|R\|=([0-9.eE+-]+)", r.stderr)]
    R = [v for i, v in enumerate(R) if i == 0 or v != R[i - 1]]      # the final 'done' line repeats |R|
    assert R[-1] <= 1e-8 and len(R) >= 4, R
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
