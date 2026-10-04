"""v61 gal_pc speed flags (GAL_PC_PROCS / GAL_PC_CACHE / GAL_FAST_EVAL): equality tests + pod benchmark.
    python3 tests/test_pc_speed.py local [SIZE]          flags OFF vs ON on a synthetic wake state (default 8,8,24,3)
    python3 tests/test_pc_speed.py bench SIZE SEED OUT   ONE oseen PC build with the CURRENT env; times build, apply,
                                                        matvec; saves P.apply(v) for fixed v to OUT (.npz)
    python3 tests/test_pc_speed.py compare A.npz B.npz   max rel diff of the saved PC actions (and matvecs)
See /root/cyl/prod/final_proof/280_SPEEDUP_PC.md."""
import sys, os, time, json, shutil, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE); sys.path.append('/root/cyl/prod')
import warnings; warnings.simplefilter('ignore')
import numpy as np


def _mk(x, size, **kw):
    import gal_pc
    return gal_pc.make_pc(x, size, memcap_gb=float(os.environ.get("GAL_PC_MEMCAP_GB", "60")), mode='oseen', **kw)


def local(size="8,8,24,3"):
    import test_pc as T, gal_pc
    x = T.wake_state(size, a1=0.6)
    V = np.random.default_rng(7).standard_normal((3, len(x)))
    cd = tempfile.mkdtemp(prefix="pccache_")

    def run(label, env):
        for k in ("GAL_PC_PROCS", "GAL_PC_CACHE"):
            os.environ.pop(k, None)
        os.environ.update(env)
        t = time.time(); P = _mk(x, size, verbose=False); tb = time.time() - t
        Y = np.array([P.apply(v) for v in V]); P.close()
        print(f"  {label:22s} build {tb:6.2f}s", flush=True)
        return Y
    ref = run("OFF", {})
    worst = 0.0
    for lab, env in (("PROCS=2", {"GAL_PC_PROCS": "2"}), ("CACHE miss", {"GAL_PC_CACHE": cd}),
                     ("CACHE hit", {"GAL_PC_CACHE": cd}), ("PROCS=2+CACHE hit", {"GAL_PC_PROCS": "2", "GAL_PC_CACHE": cd})):
        Y = run(lab, env)
        e = np.max(np.abs(Y - ref)) / np.max(np.abs(ref)); worst = max(worst, e)
        print(f"     max rel diff vs OFF {e:.2e}  bitwise={np.array_equal(Y, ref)}")
        assert e <= 1e-12, lab
    for k in ("GAL_PC_PROCS", "GAL_PC_CACHE"):
        os.environ.pop(k, None)
    shutil.rmtree(cd, ignore_errors=True)
    # GAL_FAST_EVAL: matvec identical with the memo installed (installed for the rest of this process)
    J = gal_pc.J
    m0 = np.array([J.jac_action(x, v, size) for v in V])
    import gal_pc_par; gal_pc_par.install_fast_eval()
    m1 = np.array([J.jac_action(x, v, size) for v in V])
    e = np.max(np.abs(m1 - m0)) / np.max(np.abs(m0))
    print(f"  FAST_EVAL matvec max rel diff {e:.2e} bitwise={np.array_equal(m0, m1)}"); assert e <= 1e-12
    print(f"OK (worst PC diff {worst:.2e})")


def bench(size, seed, out):
    import gal_core as gc, gal_pc
    z = np.load(seed, allow_pickle=False)
    x = z["x"].copy()
    meta = json.loads(str(z["meta"])) if "meta" in z.files else {}
    Re = float(meta.get("Re", meta.get("Re_target", gc.RE)))
    if "GAL_RE" not in os.environ and hasattr(gc, "set_re") and abs(Re - gc.RE) > 0:
        gc.set_re(Re)
    try:
        import gal_bc
        anc = meta.get("dtn_anchor")
        gal_bc.set_dtn_anchor(float(anc) if anc is not None else None)
        if anc is None:
            gal_bc.set_dtn_anchor(float(gal_bc.dtn_anchor(float(x[-1]))))
        print(f"DtN anchor {gal_bc.get_dtn_anchor()}  Re {gc.RE}  R {gc.RDOM}", flush=True)
    except ImportError:
        pass
    gc.set_phase_ref(size, gc.unpack_x(x, size)[0])
    flags = {k: v for k, v in os.environ.items() if k.startswith(("GAL_PC", "GAL_FAST", "OPENBLAS", "OMP", "GAL_THREADS"))}
    print("env", flags, flush=True)
    t = time.time(); P = _mk(x, size, verbose=True); tb = time.time() - t
    v = np.random.default_rng(7).standard_normal(len(x))
    ta = []
    for _ in range(3):
        t = time.time(); y = P.apply(v); ta.append(time.time() - t)
    J = gal_pc.J
    tm = []
    for _ in range(2):
        t = time.time(); mv = J.jac_action(x, v, size); tm.append(time.time() - t)
    peak = None
    for p in ("/sys/fs/cgroup/memory.peak", "/sys/fs/cgroup/memory/memory.max_usage_in_bytes"):
        try:
            peak = int(open(p).read()) / 1e9; break
        except (OSError, ValueError):
            pass
    P.close()
    print(f"BENCH size={size} build {tb:.1f}s  apply {np.median(ta):.2f}s  matvec {np.median(tm):.2f}s  "
          f"lu_nnz {P.report['lu_nnz']:.3g}  cgroup peak {peak} GB", flush=True)
    np.savez(out, y=y, mv=mv, build=tb, apply=np.median(ta), matvec=np.median(tm), env=json.dumps(flags))


def compare(a, b):
    A, B = np.load(a), np.load(b)
    for key in ("y", "mv"):
        e = np.max(np.abs(A[key] - B[key])) / np.max(np.abs(A[key]))
        print(f"{key}: max rel diff {e:.3e}  bitwise={np.array_equal(A[key], B[key])}")
    for key in ("build", "apply", "matvec"):
        print(f"{key}: {float(A[key]):.2f}s -> {float(B[key]):.2f}s  (x{float(A[key]) / max(float(B[key]), 1e-9):.1f})")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "local"
    if cmd == "local":
        local(*sys.argv[2:3])
    elif cmd == "bench":
        bench(*sys.argv[2:5])
    elif cmd == "compare":
        compare(*sys.argv[2:4])
    else:
        print(__doc__); sys.exit(2)
