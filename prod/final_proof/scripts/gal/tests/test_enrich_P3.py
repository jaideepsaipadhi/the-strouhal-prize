"""P3 (ENRICH_SPEC v90): size-token / cache-key tests.  Run: python3 enrich_work/P3/tests/test_enrich_P3.py"""
import os, sys, types, importlib
HERE = os.path.dirname(os.path.abspath(__file__))
P3 = GAL = os.path.dirname(HERE); REF = os.path.join(GAL, "tests", "enrich_ref", "gal")  # v91: merged live tree, refs = pre-merge
sys.path[:0] = [P3, GAL]
for v in ("GAL_ENRICH", "GAL_GRADE", "GAL_LIFT"):
    os.environ.pop(v, None)
import importlib.util
import numpy as np
import gal_core as gc
_p3 = importlib.util.spec_from_file_location("gal_pc_par", os.path.join(P3, "gal_pc_par.py"))
pp = importlib.util.module_from_spec(_p3); _p3.loader.exec_module(pp)
live = importlib.util.spec_from_file_location("gc_live", os.path.join(REF, "gal_core.py"))
gcl = importlib.util.module_from_spec(live); live.loader.exec_module(gcl)
_lp = importlib.util.spec_from_file_location("pp_live", os.path.join(REF, "gal_pc_par.py"))
ppl = importlib.util.module_from_spec(_lp); _lp.loader.exec_module(ppl)
assert os.path.dirname(os.path.abspath(gc.__file__)) == P3 and os.path.dirname(os.path.abspath(pp.__file__)) == P3, (gc.__file__, pp.__file__)


class Env:
    def __init__(self, **kw): self.kw = kw
    def __enter__(self):
        self.old = {k: os.environ.get(k) for k in self.kw}
        for k, v in self.kw.items():
            os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)
    def __exit__(self, *a):
        for k, v in self.old.items():
            os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)


SIZES = ["16,10,8,4", "16,10,8,4,L1", "16,10,8,4,G40:11", "doc80,8,4", "doc80_small,8,4,L0", "16,10,8,4,7"]


def test_unset_bit_identical():
    for s in SIZES:
        assert gc.size_str(s) == gcl.size_str(s), s
        assert gc.parse_size(s) == gcl.parse_size(s), s
        assert gc.size_meta(s) == gcl.size_meta(s), s
    with Env(GAL_GRADE="40,11"):
        for s in SIZES:
            assert gc.size_str(s) == gcl.size_str(s), s
    assert gc.x_len("6,8,4,2") == gcl.x_len("6,8,4,2")


def test_roundtrip():
    with Env(GAL_ENRICH="200, 0.42+0.01j, 3:1.3-0.02j, 2:0.84+0.02j, w=1.5"):
        t = gc._env_enrich()
        assert t == "X200.0:0.42+0.01j:3@1.3-0.02j:w1.5", t       # 2:… equals default 2κ1 -> dropped
        s = gc.size_str("16,10,8,4")
        assert s.endswith("," + t), s
    for s2 in [s, "16,10,8,4,G40:11," + t, "16,10,8,4,X200:0.42"]:
        assert gc.size_str(gc.size_str(s2)) == gc.size_str(s2)
        assert gc.size_str(gc.size_meta(s2)) == gc.size_str(s2)          # meta dict round trip
        d = dict(gc.parse_size(s2)); d.pop("spec", None)
        assert gc.size_str(d) == gc.size_str(s2)
    r, kap, w = gc.enrich_args(t, K=4)
    assert (r, w) == (200.0, 1.5) and kap == {1: 0.42 + 0.01j, 2: 0.84 + 0.02j, 3: 1.3 - 0.02j, 4: 1.68 + 0.04j}
    assert gc.enrich_args("X300.0:0.42") == (300.0, {1: 0.42 + 0j}, 1.0)
    # v91: bubble cap token b=N|all (default 0 omitted), negative kappa (street sign), env round trip
    for env, tok in (("40,-0.396,2:-0.446", "X40.0:-0.396:2@-0.446"), ("40,-0.4,b=all", "X40.0:-0.4:ball"),
                     ("40,-0.4,b=1,w=0.7", "X40.0:-0.4:w0.7:b1"), ("40,-0.4,b=0", "X40.0:-0.4")):
        assert gc._enrich_tok(env.split(",")) == tok and gc._enrich_tok(gc.enrich_env(tok).split(",")) == tok
    assert gc.enrich_nb("X40.0:-0.4:ball") is None and gc.enrich_nb("X40.0:-0.4:w0.7:b1") == 1 and gc.enrich_nb("X40.0:-0.4") == 0
    assert gc._enrich_tok(["300", "0.42", "w=1"]) == "X300.0:0.42"
    for bad in (["300"], ["300", "1:0.4"], ["300", "0.4", "1:0.5"], ["-1", "0.4"]):
        try:
            gc._enrich_tok(bad); assert False, bad
        except ValueError:
            pass
    try:
        gc.parse_size("doc80,8,4,X300:0.42"); assert False
    except ValueError:
        pass


def test_env_default_and_X0():
    with Env(GAL_ENRICH="300,0.42"):
        assert gc.size_str("16,10,8,4") == "16,10,8,4,X300.0:0.42"
        assert gc.size_str("16,10,8,4,X0") == "16,10,8,4,X0"            # explicitly off
        assert "enrich" not in gc.parse_size("16,10,8,4,X0")
        assert "enrich" not in gc.parse_size({"spec": "16,10,8,4"})      # meta dicts never take env default
    assert gc.size_str("16,10,8,4,X0") == "16,10,8,4"
    assert gc.size_str("16,10,8,4,X300:0.42") == "16,10,8,4,X300.0:0.42"   # explicit token without env


def test_grade_interplay():
    with Env(GAL_GRADE="40,11", GAL_ENRICH="300,0.42"):
        s = gc.size_str("16,10,8,4")
        assert s == "16,10,8,4,G40:11,X300.0:0.42", s
        d = gc.parse_size(s)
        assert d["grade"] == (40.0, 11.0) and d["enrich"] == "X300.0:0.42"
        assert gc.size_str("16,10,8,4,G0") == "16,10,8,4,G0,X300.0:0.42"
    assert gc.size_str("16,10,8,4,X300:0.42,G40:11") == "16,10,8,4,G40:11,X300.0:0.42"   # order-free


def test_legacy_W():
    for s in ["16,10,8,4,W300:0.42", "16,10,8,4,W300.0:0.42:0.84:w2.0"]:
        assert gc.size_str(s) == gcl.size_str(s), (gc.size_str(s), gcl.size_str(s))
        assert gc.enrich_args(gc.parse_size(s)["enrich"]) == gcl.enrich_args(gcl.parse_size(s)["enrich"])
    assert gc.size_str("16,10,8,4,W300:0.42") != gc.size_str("16,10,8,4,X300:0.42")
    assert isinstance(gc.enrich_args("W300.0:0.42")[1], list)


def test_make_basis_passes_kdict():
    seen = {}
    class FakeRB:
        def __init__(self, el, p, enrich=None): seen["enrich"] = enrich
    old = gc.RadialBasis; gc.RadialBasis = FakeRB
    try:
        gc.make_basis("16,10,8,3,X300:0.42")
        assert seen["enrich"] == (300.0, {1: 0.42, 2: 0.84, 3: 0.42 * 3}, 1.0, 0), seen   # v91: + bubble cap nb (default 0)
        gc.make_basis("16,10,8,3"); assert seen["enrich"] is None
    finally:
        gc.RadialBasis = old


class _PC:
    def __init__(self, size): self.size, self.bm, self.dtype, self.order = size, 4, "complex128", "k"


class _C:
    K, M, n = 2, 4, 50
    def __init__(self, tok=None): self.enrich_tok = tok


def test_cache_key():
    x = np.arange(5.0)
    k0, m0 = pp.cache_key(_PC("6,8,4,2"), _C(), x, 0.8)
    assert "enrich" not in m0
    kl, ml = ppl.cache_key(_PC("6,8,4,2"), _C(), x, 0.8)
    assert m0 == ml   # key hex differs only via hashed source files (_SRC) of the edited copy
    with Env(GAL_PC_THREADS="3", GAL_PC_CORES="15", GAL_PC_THR_GB="0.5"):
        assert pp.cache_key(_PC("6,8,4,2"), _C(), x, 0.8)[0] == k0            # threads never in key
    k1, m1 = pp.cache_key(_PC("6,8,4,2,X300:0.42"), _C("X300.0:0.42"), x, 0.8)
    k2, _ = pp.cache_key(_PC("6,8,4,2,X300:0.5"), _C("X300.0:0.5"), x, 0.8)
    assert m1["enrich"] == "X300.0:0.42" and len({k0, k1, k2}) == 3


def test_check_meta_refuses():
    class FakeCore:
        n = 10; K = 2; M = 4
    old = gc._core_for; gc._core_for = lambda s: FakeCore()
    try:
        meta = {"size": gc.size_meta("16,10,8,4,X300:0.42")}
        gc.check_meta(meta, "16,10,8,4,X300:0.42")
        for other in ("16,10,8,4", "16,10,8,4,X300:0.5", "16,10,8,4,W300:0.42", "16,10,8,4,X300:0.42:w2"):
            try:
                gc.check_meta(meta, other); assert False, other
            except ValueError:
                pass
        try:
            gc.check_meta({"size": {"elems": 16, "p": 10, "M": 8, "K": 4, "enrich": "X300:0.5"}}, "16,10,8,4,X300:0.42")
            assert False
        except ValueError:
            pass
        with Env(GAL_ENRICH="300,0.42"):     # old un-enriched checkpoint vs env-enriched run: refused
            try:
                gc.check_meta({"size": gc.size_meta("16,10,8,4,X0")}, "16,10,8,4"); assert False
            except ValueError:
                pass
    finally:
        gc._core_for = old


if __name__ == "__main__":
    n = 0
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f(); n += 1; print("ok", k)
    print("P3: %d tests passed" % n)
