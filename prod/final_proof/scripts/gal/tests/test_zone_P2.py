"""ZONE P2 tests (ZONE_SPEC v93 s1, s11.1): size/env tokens, refusals, off => identical, PC cache key."""
import os, sys, importlib.util, types
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
# v93 integration: staged copy -> live gal/, "live" reference -> tests/zone_ref (pre-merge originals)
P2 = os.path.dirname(HERE)
LIVE = os.path.join(HERE, "zone_ref")
sys.path.insert(0, P2)


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


live = _load("gal_core_live", os.path.join(LIVE, "gal_core.py"))
gc = _load("gal_core_p2", os.path.join(P2, "gal_core.py"))
ENV = ("GAL_ZONE", "GAL_GRADE", "GAL_ENRICH", "GAL_LIFT")
PROD = "8,14,400,8,G8:4.5:40:11"   # canonical (GAL_LIFT unset => L0 dropped)


@pytest.fixture(autouse=True)
def env(monkeypatch):
    for k in ENV:
        monkeypatch.delenv(k, raising=False)
    for m in (gc, live):
        monkeypatch.setattr(m, "RDOM", 300.0)
    return monkeypatch


SIZES = ["6,10,24,2", "6,10,24,2,L1", "6,10,24,2,G40:15", "8,14,400,8,G8:4.5:40:11", "6,10,24,2,X0", "6,10,24,2,G0",
         "doc80_small,8,2", "6,10,24,2,X60:-0.3", "6,10,24,2,Z0"]
ENVS = [{}, {"GAL_GRADE": "8,4.5,40,11"}, {"GAL_GRADE": "40,15"}, {"GAL_ENRICH": "60,-0.3"}, {"GAL_LIFT": "1"},
        {"GAL_ZONE": "0"}, {"GAL_ZONE": ""}]


@pytest.mark.parametrize("e", ENVS)
@pytest.mark.parametrize("s", SIZES)
def test_off_identical(env, s, e):
    for k, v in e.items():
        env.setenv(k, v)
    if s.endswith("Z0"):                           # Z0 is new syntax: equals the no-Z spec
        assert gc.size_str(s) == live.size_str(s[:-3]); return
    try:
        ref = live.size_str(s)
    except ValueError:
        with pytest.raises(ValueError):
            gc.size_str(s)
        return
    assert gc.size_str(s) == ref
    assert gc.parse_size(s) == live.parse_size(s)
    assert gc.size_meta(s) == live.size_meta(s)
    assert "zone" not in gc.parse_size(s)


def test_production_tilde(env):
    env.setenv("GAL_GRADE", "8,4.5,40,11")
    env.setenv("GAL_ZONE", "~70,192,400")
    assert gc.size_str("8,14,400,8,L0") == PROD + ",Z72.5:192"
    d = gc.parse_size("8,14,400,8,L0")
    assert d["zone"] == (72.5, 192)
    assert gc.zone_env(gc.size_str("8,14,400,8,L0")) == "72.5,192,400"
    assert gc.zone_env("Z72.5:192", 400) == "72.5,192,400"


def test_roundtrip(env):
    s = PROD + ",Z72.5:192"
    assert gc.size_str(s) == s
    m = gc.size_meta(s)
    assert m["zone"] == [72.5, 192] and m["spec"] == s
    assert gc.size_str(m) == s
    dm = {k: v for k, v in m.items() if k != "spec"}
    assert gc.size_str(dm) == s
    import json
    assert gc.size_str(json.loads(json.dumps(m))) == s
    env.setenv("GAL_ZONE", gc.zone_env(s))
    env.setenv("GAL_GRADE", "8,4.5,40,11")
    assert gc.size_str("8,14,400,8,L0") == s
    assert gc.zone_args("Z0") is None and gc.zone_args("Z72.5:192") == (72.5, 192)


def test_env_with_z0_and_meta_no_env(env):
    env.setenv("GAL_GRADE", "8,4.5,40,11"); env.setenv("GAL_ZONE", "~70,192,400")
    assert gc.size_str("8,14,400,8,L0,Z0") == PROD + ",Z0"
    m = gc.size_meta("8,14,400,8,L0,Z0")
    assert "zone" not in m
    assert gc.size_str({k: v for k, v in m.items() if k != "spec"}) == PROD + ",Z0"   # meta dicts never take env


@pytest.mark.parametrize("bad,env_", [
    (PROD + ",Z70:192", {}),                      # not a node
    (PROD + ",Z72.5:400", {}),                    # M_in == M_out
    (PROD + ",Z72.5:0", {}),
    (PROD + ",Z1.0:192", {}),                     # r = 1
    (PROD + ",Z300.0:192", {}),                   # r = R
#v97 (zone+X now allowed):     (PROD + ",X60:-0.3,Z72.5:192", {}),           # X + Z
    ("doc80_small,8,2,Z72.5:4", {}),
    ("doc80_small,8,2", {"GAL_ZONE": "~70,4,8"}),
    ("8,14,400,8,L0", {"GAL_GRADE": "8,4.5,40,11", "GAL_ZONE": "~70,192,300"}),   # M_out != M
    ("8,14,400,8,L0", {"GAL_GRADE": "8,4.5,40,11", "GAL_ZONE": "70,192,400"}),    # plain non-node
    ("8,14,400,8,L0", {"GAL_GRADE": "8,4.5,40,11", "GAL_ZONE": "~295,192,400"}),  # 1 outer element
    ("8,14,400,8,L0", {"GAL_GRADE": "8,4.5,40,11", "GAL_ZONE": "72.5,192"}),      # malformed
    ("8,14,400,8,L0", {"GAL_GRADE": "8,4.5,40,11", "GAL_ZONE": "~70,192,400", "GAL_ENRICH": "60,-0.3"}),
])
def test_refusals(env, bad, env_):
    for k, v in env_.items():
        env.setenv(k, v)
    with pytest.raises(ValueError):
        gc.size_str(bad)


def test_lift_node_refused(env):
    el = gc.make_elems(6, True, (40, 15))
    with pytest.raises(ValueError):
        gc._zone_tok(300 - gc.LIFT_DELTA, 4, el, 12, lift=True)
    assert gc._zone_tok("~60", 4, el, 12, lift=True).startswith("Z")


def test_multistage_grade_coexist(env):
    env.setenv("GAL_GRADE", "8,4.5,40,11")
    env.setenv("GAL_ZONE", "~61,192,400")
    s = gc.size_str("8,14,400,8,L0")
    assert s.startswith(PROD + ",Z61.66") and gc.parse_size(s)["grade"] == (8, 4.5, 40, 11)
    env.setenv("GAL_ENRICH", "60,-0.3")
    assert gc.size_str("8,14,400,8,L0,Z0").endswith(",X60.0:-0.3,Z0")   # enrich alone, zone off: allowed
    env.delenv("GAL_ZONE")
    assert gc.size_str("8,14,400,8,L0") == live.size_str("8,14,400,8,L0")


class _C:  # minimal Core stand-in
    def __init__(self, s, enrich=None):
        d = gc.parse_size(s); self.K, self.M, self.n = d["K"], d["M"], 7; self.enrich_tok = enrich


def _key(mod_pc, s):
    pc = types.SimpleNamespace(size=s, bm=1, dtype="complex128", order="natural")
    return mod_pc.cache_key(pc, _C(s), np.zeros(3), 0.1)[0]


def test_cache_key(env):
    env.setitem(sys.modules, "gal_core", gc)          # v93 integration: restored after the test (no cross-test leak)
    pl = _load("gal_pc_par_live", os.path.join(LIVE, "gal_pc_par.py"))
    pz = _load("gal_pc_par_p2", os.path.join(P2, "gal_pc_par.py"))
    for m in (pl, pz):
        env.setattr(m, "HERE", "/nonexistent")       # compare the logic, not the source hashes
    assert "GAL_ZONE" not in pz._ENV_IGNORE and pz._ENV_IGNORE == pl._ENV_IGNORE
    k0 = _key(pz, PROD)
    assert k0 == _key(pl, PROD)                      # off => identical key
    kz = _key(pz, PROD + ",Z72.5:192")
    assert kz != k0 and kz != _key(pz, PROD + ",Z61.666666666666664:192") and kz != _key(pz, PROD + ",Z72.5:191")
