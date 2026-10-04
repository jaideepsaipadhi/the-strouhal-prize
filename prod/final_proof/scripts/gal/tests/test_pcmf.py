"""gal_pcmf tests (small sizes, ~1-3 min on an idle 2-core box).
    python3 tests/test_pcmf.py
1. OseenK.matvec == the operator gal_pc.OseenPC inverts (per k): OseenPC._solve_k(OseenK.matvec(v)) = v.
2. Element-ring Schwarz with ONE block (group = #elements) is an exact solve -> 1 FGMRES iteration.
3. fgmres solves a random nonsymmetric system; flexible PC path exercised.
4. OseenMFPC (tight inner tol) reproduces OseenPC.apply to ~inner tol.
5. memory model: rebuild mode is O(N_k) (independent of K), stored mode grows with K."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.append('/root/cyl/prod')
import warnings; warnings.simplefilter('ignore')
import numpy as np
import gal_pc, gal_pcmf as mf
import gal_core as gc

SIZE = os.environ.get("PCMF_TEST_SIZE", "4,6,6,1")


def _state(size):
    sys.path.insert(0, HERE)
    from test_pc import random_state
    return random_state(size, amp=0.05)


def test_operator_matches_oseenpc():
    x = _state(SIZE)
    P = gal_pc.OseenPC(x, SIZE, bm=1, verbose=False)
    C = gc._core_for(SIZE); c, Om = gc.unpack_x(x, SIZE)
    rng = np.random.default_rng(1)
    with gal_pc._ProbeMemo():
        for k in range(C.K + 1):
            op = mf.OseenK(C, c, Om, k, 1)
            v = rng.standard_normal(op.N) + 1j * rng.standard_normal(op.N)
            Bv = op.matvec(v) / op.dr                         # unscaled B_k v
            e = np.linalg.norm(P._solve_k(k, Bv) - v) / np.linalg.norm(v)
            print(f"  k={k}: |OseenPC^-1 B_k v - v|/|v| = {e:.1e}")
            assert e < 1e-8


def test_single_block_exact():
    x = _state(SIZE)
    C = gc._core_for(SIZE); c, Om = gc.unpack_x(x, SIZE)
    with gal_pc._ProbeMemo():
        op = mf.OseenK(C, c, Om, 1, 1)
    P = mf.ElemRingSchwarz(op, C.basis, group=len(C.basis.elems))
    b = np.random.default_rng(2).standard_normal(op.N).astype(complex)
    xs, its, h = mf.inner_solve(op, P, b, tol=1e-10, maxit=20)
    print(f"  one-block ring: its {its}, rel {h[-1]:.1e} (low-rank DtN part left to FGMRES)")
    assert its <= 1 + (0 if op.lr is None else op.lr[1].shape[0]) and h[-1] < 1e-10


def test_fgmres():
    rng = np.random.default_rng(0)
    A = np.eye(60) * 4 + rng.standard_normal((60, 60)) * 0.3 + 0.3j * rng.standard_normal((60, 60))
    b = rng.standard_normal(60)
    x, its, h = mf.fgmres(lambda v: A @ v, b, lambda v: v / 4, tol=1e-12, maxit=60)
    assert np.linalg.norm(A @ x - b) / np.linalg.norm(b) < 1e-10


def test_mfpc_matches_oseen():
    x = _state(SIZE)
    P = gal_pc.OseenPC(x, SIZE, bm=1, verbose=False)
    Q = mf.OseenMFPC(x, SIZE, inner_tol=1e-11, inner_maxit=300, verbose=False)
    v = np.random.default_rng(4).standard_normal(len(x))
    e = np.linalg.norm(P.apply(v) - Q.apply(v)) / np.linalg.norm(P.apply(v))
    print(f"  |P_mf v - P_oseen v|/|P v| = {e:.1e}; inner its per k {Q.inner_its[-1]}")
    assert e < 1e-6


def test_memory_model():
    a = mf.mf_memory_gb("doc80,270,28,L1", store="rebuild")
    b = mf.mf_memory_gb("doc80,270,10,L1", store="rebuild")
    s = mf.mf_memory_gb("doc80,603,25,L1", store="f32")
    print(f"  doc80,270,28 rebuild {a['total']:.2f} GB; doc80,603,25 stored f32 {s['total']:.0f} GB")
    assert abs(a["ring"] - b["ring"]) < 1e-9 and s["ring"] > 10 * a["ring"]


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            print(name); f(); print("  ok")
