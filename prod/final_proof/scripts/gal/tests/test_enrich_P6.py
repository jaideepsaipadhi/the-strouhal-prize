"""ENRICH_SPEC P6 (PC threads + enriched per-k blocks).  Run: python3 -m pytest -q enrich_work/P6/tests/test_enrich_P6.py
P6 modules (gal_pc, gal_pc_par, gal_pcmf in enrich_work/P6) shadow the live ones; the live tree supplies the rest."""
import os, sys, time, subprocess, json
import numpy as np
import pytest

P6 = GAL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # v91: live tree
REFG = os.path.join(GAL, "tests", "enrich_ref", "gal")
sys.path.insert(0, GAL); sys.path.insert(0, P6)
import gal_pc_par as PP  # noqa: E402

PROD = dict(lu=26.40, woodbury=3.71, assembly=2.74, work=0.0)          # graded-run log, K = 8
K_PROD = 8


def _prod_d():
    d = dict(PROD); d["lu"] = 2.93 * (K_PROD + 1); return d             # LU_k = lu/(K+1) = 2.93


# ------------------------------------------------------------------ guard
def test_guard_production_15_cores_66GB():
    lim = 0.85 * 66
    P, T, conc, use = PP.choose_PT(_prod_d(), K_PROD, 15, lim, rss=0.0, ovh=1.0, thr_gb=0.25)
    assert P * T == 15 and use <= lim and conc == 1, (P, T, conc, use)


@pytest.mark.parametrize("cores", [1, 2, 4, 8, 15, 16, 32])
@pytest.mark.parametrize("cap", [40, 66, 128, 512])
def test_guard_bounds(cores, cap):
    lim = 0.85 * cap
    P, T, conc, use = PP.choose_PT(_prod_d(), K_PROD, cores, lim, rss=1.0)
    assert 1 <= P <= K_PROD + 1 and T >= 1 and P * T <= cores and 1 <= conc <= T
    if P * T > 1:
        assert use <= lim
    # larger P preferred: no feasible (P', T') with P'T' > PT
    d = _prod_d(); per = d["assembly"] + d["lu"] / 9 + 1.0
    base = 1.0 + d["lu"] + d["woodbury"]
    for P2 in range(1, min(cores, 9) + 1):
        T2 = cores // P2
        if base + P2 * (per + T2 * 0.25) <= lim:
            assert P2 * T2 <= P * T


def test_guard_small_size_uses_concurrency():
    d = dict(lu=0.09, woodbury=0.01, assembly=0.02, work=0.0)
    P, T, conc, use = PP.choose_PT(d, 3, 2, 50.0, rss=0.5)
    assert P == 2 and T == 1
    P, T, conc, use = PP.choose_PT(d, 3, 4, 50.0, rss=0.5, procs=1)
    assert P == 1 and T == 4 and conc == 4


def test_threads_env_alias(monkeypatch):
    monkeypatch.delenv("GAL_PC_THREADS", raising=False)
    monkeypatch.setenv("GAL_PC_PROCS_THREADS", "2")
    assert PP._threads_env() == 2
    monkeypatch.setenv("GAL_PC_THREADS", "3")
    assert PP._threads_env() == 3
    monkeypatch.setenv("GAL_PC_CORES", "15")
    assert PP._cores() == 15 and PP.procs_request("auto") == 15


# ------------------------------------------------------------------ threads speed a block factorisation
def _band(n=30000, bw=60, seed=0):
    import scipy.sparse as sp
    rng = np.random.default_rng(seed)
    offs = list(range(-bw, bw + 1))
    return sp.diags([rng.random(n - abs(o)) + (10.0 if o == 0 else 0) + 1j * rng.random(n - abs(o)) for o in offs],
                    offs).tocsc()


@pytest.mark.skipif(PP._cores() < 2, reason="needs >= 2 cores")
def test_threads_speed_block_factorisation():
    import scipy.sparse.linalg as spla
    As = [_band(seed=s) for s in range(2)]
    fac = lambda A: spla.splu(A, permc_spec="NATURAL", diag_pivot_thresh=1.0, options=dict(SymmetricMode=False))
    best = lambda f: min((lambda t: (f(), time.time() - t)[1])(time.time()) for _ in range(2))
    t1 = best(lambda: PP.tmap(fac, As, 1))
    t2 = best(lambda: PP.tmap(fac, As, 2))
    lu = fac(As[0]); B = np.random.default_rng(1).standard_normal((As[0].shape[0], 128)) + 0j
    s1 = best(lambda: PP.lu_solve_cols(lu, B, 1))
    s2 = best(lambda: PP.lu_solve_cols(lu, B, 2))
    assert np.array_equal(PP.lu_solve_cols(lu, B, 2), lu.solve(B))          # bitwise
    print(f"factor x2: T=1 {t1:.2f}s T=2 {t2:.2f}s; Woodbury solve: {s1:.2f}s / {s2:.2f}s")
    # threads really overlap inside gstrf (GIL released): the two factor intervals intersect
    iv = []
    PP.tmap(lambda A: (lambda t0: (fac(A), iv.append((t0, time.time()))))(time.time()), As, 2)
    assert max(a for a, _ in iv) < min(b for _, b in iv)
    if os.getloadavg()[0] < PP._cores() - 0.5:                         # idle box: wall-clock speedup
        assert t2 < 0.8 * t1 and s2 < 0.95 * s1
    else:
        print(f"load {os.getloadavg()[0]:.1f} >= cores: wall-clock assertion skipped (overlap asserted)")


# ------------------------------------------------------------------ off => PC identical to the live code
_RUN = r"""
import sys, os, json, numpy as np
sys.path.insert(0, %(gal)r); sys.path.insert(0, os.path.join(%(gal)r, 'tests'))
if %(p6)r: sys.path.insert(0, %(p6)r)
import gal_pc_par, gal_pcmf, gal_pc  # gal_bc puts gal/ first on sys.path: P6 modules first
import warnings; warnings.simplefilter('ignore')
import test_pc as T, gal_pc
size = %(size)r
if os.environ.get('GAL_ENRICH'):   # wake_state's plain projection is singular on enriched bases -> fixed random state
    import gal_core as gc
    x = 0.05 * np.random.default_rng(3).standard_normal(gc.x_len(size)); x[-1] = 0.49
else:
    x = T.wake_state(size, a1=0.6)
P = gal_pc.make_pc(x, size, memcap_gb=30, mode='oseen', verbose=False)
V = np.random.default_rng(7).standard_normal((2, len(x)))
np.save(%(out)r, np.array([P.apply(v) for v in V])); P.close()
print(gal_pc.__file__)
"""


def _pc_action(tmp_path, tag, p6, env, size="4,8,12,2"):
    out = str(tmp_path / f"{tag}.npy")
    e = {k: v for k, v in os.environ.items() if not k.startswith(("GAL_PC_", "GAL_ENRICH"))}
    e.update(env)
    r = subprocess.run([sys.executable, "-c", _RUN % dict(gal=GAL, p6="" if p6 else REFG, size=size, out=out)],
                       env=e, capture_output=True, text=True, timeout=1200)
    assert r.returncode == 0, r.stderr[-3000:]
    assert (REFG in r.stdout) == (not p6)
    return np.load(out)


def test_off_identical_and_threaded_equal(tmp_path):
    ref = _pc_action(tmp_path, "live", False, {})
    off = _pc_action(tmp_path, "p6off", True, {})
    assert np.array_equal(ref, off)                                         # off => bitwise identical
    pool = _pc_action(tmp_path, "p6pool", True, {"GAL_PC_PROCS": "2", "GAL_PC_THREADS": "0"})
    assert np.array_equal(ref, pool)                                        # legacy inherit => bitwise
    thr = _pc_action(tmp_path, "p6thr", True, {"GAL_PC_THREADS": "2"})
    auto = _pc_action(tmp_path, "p6auto", True, {"GAL_PC_PROCS": "auto"})
    for Y in (thr, auto):
        assert np.array_equal(Y, ref)                                       # Fix A2: T never touches BLAS -> bitwise


ENR = "40,-0.396,2:-0.446"


def test_enriched_T_independent_bitwise(tmp_path):
    """Fix A2: enriched PC action bitwise identical across P, T (incl. T=1 vs T=2)."""
    base = {"GAL_ENRICH": ENR, "GAL_R": "300", "GAL_RE": "65", "GAL_GRADE": "40,30"}   # n_enr = 27 at 6,6,8,2
    ref = _pc_action(tmp_path, "eoff", True, dict(base), size="6,6,8,2")
    for tag, env in [("p2t1", {"GAL_PC_PROCS": "2", "GAL_PC_THREADS": "1"}),
                     ("p1t2", {"GAL_PC_THREADS": "2"}),
                     ("p2t2", {"GAL_PC_PROCS": "2", "GAL_PC_THREADS": "2"}),
                     ("p2", {"GAL_PC_PROCS": "2"}),
                     ("auto", {"GAL_PC_PROCS": "auto"})]:
        Y = _pc_action(tmp_path, "e" + tag, True, dict(base, **env), size="6,6,8,2")
        assert np.array_equal(Y, ref), (tag, np.max(np.abs(Y - ref)) / np.max(np.abs(ref)))


@pytest.mark.parametrize("cores,treq", [(2, 2), (2, 1), (4, 3), (15, 4), (1, 2)])
def test_guard_explicit_T_respects_cores(cores, treq):
    d = dict(lu=0.09, woodbury=0.01, assembly=0.02, work=0.0)
    P, T, conc, use = PP.choose_PT(d, 8, cores, 50.0, rss=0.5, procs=8, T_req=treq)
    assert T == treq and (P * T <= cores or P == 1)
