"""gal_pc tests on the REAL gal_jac operators (stand-in only if gal_jac is absent).
    python3 tests/test_pc.py            (~3-5 min on a 2-core box)
    python3 tests/test_pc.py --demo SIZE [--state seed|random|FILE.npz] [--bm 4,8,full] [--timemean]
                                        GMRES iteration table on one state (right PC, as gal_newton)
Right-preconditioned GMRES throughout (scipy's M= is LEFT preconditioning, whose stopping test is on the
preconditioned residual -> apparent 'divergence' of the true residual; see API.md gal_pc)."""
import sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.append('/root/cyl/prod')
import warnings; warnings.simplefilter('ignore')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import gal_pc
J = gal_pc.J


# ------------------------------------------------------------------ states
def random_state(size, amp=0.05, seed=3):
    import gal_core as gc, gal_fourier as gf
    C = gc._core_for(size); rng = np.random.default_rng(seed)
    sh = (2*C.K+1, 2*C.M+1, C.n)
    dec = np.exp(-0.8*np.abs(gf.kvec(C.K)))[:, None, None]*np.exp(-0.5*np.abs(gf.mvec(C.M)))[None, :, None]
    c = gf.P_S(gf.make_real(amp*dec*(rng.standard_normal(sh)+1j*rng.standard_normal(sh))))
    gc.set_phase_ref(size, c)
    return gc.pack_x(c, 0.8)


def seed_state(size, orbit='/root/cyl/prod/orbit65_N40_Np49_K3.npy', NNpK=(40, 49, 3)):
    """spec_core Re=65 orbit projected by gal_seed_spec (API drift tolerated)."""
    import gal_core as gc, gal_fourier as gf, gal_seed_spec as gs, spec_core as sc
    C = gc._core_for(size); S = sc.Spec(*NNpK)
    try:
        out = gs.project(S, np.load(orbit), C.basis, C.M)
    except TypeError:
        out = gs.project(S, np.load(orbit), M=C.M, elems=gc.make_elems(int(size.split(',')[0])),
                         p=int(size.split(',')[1]), Kg=C.K)
    c = gf.P_S(gf.make_real(gf.resize(out['c'], C.K, C.M)), -1)
    gc.set_phase_ref(size, c)
    return gc.pack_x(c, out['Omega'])


def wake_state(size, a1=0.4, d0=0.25, Omega=0.49, conv=0.85, Re=65.0, decay=60.0, amps=(1.0, 1.0, 0.3, 0.1)):
    """Synthetic Karman-street-like periodic state (packed x): time-mean Oseen wake deficit + shedding
    harmonics k=1..3 convected at conv*U with Oseen width delta(x)^2 = delta0^2 + 4 nu x, tapered to satisfy
    psi = psi_r = 0 at r = 1; Fix(S) enforced by gf.P_S(make_real)."""
    import gal_core as gc, gal_fourier as gf
    C = gc._core_for(size); K, M, n = C.K, C.M, C.n; b = C.basis
    nu = 2.0 / Re
    rq, wq = b.quad(); V = b.eval(rq, 0)
    Pm = np.linalg.solve(V.T @ (V * (wq * rq)[:, None]), V.T * (wq * rq)[None, :])
    NT = 8 * (2 * M + 1); th = 2 * np.pi * np.arange(NT) / NT
    R, TH = np.meshgrid(rq, th, indexing='ij'); X, Y = R * np.cos(TH), R * np.sin(TH)
    s = 1 / (1 + np.exp(-(X - 0.5) / 0.7))                     # downstream switch
    dl = np.sqrt(0.36 + 4 * nu * np.maximum(X, 0) + 0.3)
    taper = ((R - 1) / (R - 1 + 0.7)) ** 2
    fields = {}
    D = 0.6 / np.sqrt(1 + np.maximum(X, 0) / 3.0)             # mean deficit
    from math import erf
    erfv = np.vectorize(erf)
    fields[0] = -amps[0] * D * dl * (np.sqrt(np.pi) / 2) * erfv(Y / dl) * s
    alpha = Omega / conv
    env = a1 * np.exp(-np.maximum(X, 0) / decay) * s
    for k in range(1, K + 1):
        a = amps[min(k, len(amps) - 1)] * env ** k / a1 ** (k - 1)
        prof = np.exp(-(Y / dl) ** 2) * (1 if k % 2 else (Y / dl))
        fields[k] = a * dl * prof * np.exp(1j * k * alpha * X)
    c = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
    for k, F in fields.items():
        Fm = np.fft.fft(F * taper, axis=1) / NT                  # (nq, NT): index m mod NT
        for m in range(-M, M + 1):
            c[K + k, M + m] = Pm @ Fm[:, m % NT]
    c = gf.P_S(gf.make_real(c), -1)
    gc.set_phase_ref(size, c)
    return gc.pack_x(c, Omega)


def file_state(path, size):
    import gal_core as gc
    z = np.load(path); x = z['x']
    gc.set_phase_ref(size, gc.unpack_x(x, size)[0])
    return x


def gmres_hist(x, size, P, tol=1e-8, maxit=300, rhs_seed=3):
    """Right-preconditioned GMRES (restart = maxit) on the packed bordered J; returns (its, true rel, hist)."""
    N = len(x)
    A = spla.LinearOperator((N, N), matvec=lambda v: J.jac_action(x, v, size), dtype=float)
    rhs = np.random.default_rng(rhs_seed).standard_normal(N)
    h = []
    AP = A if P is None else spla.LinearOperator((N, N), matvec=lambda y: A @ P.apply(y), dtype=float)
    y, _ = spla.gmres(AP, rhs, rtol=tol, restart=maxit, maxiter=1, callback=h.append, callback_type='pr_norm')
    d = y if P is None else P.apply(y)
    return len(h), np.linalg.norm(A @ d - rhs)/np.linalg.norm(rhs), np.array(h)


# ------------------------------------------------------------------ tests
def test_blocks_exact():
    """gal_jac.block == the Jacobian: time-mean block about c_0 + base (incl. base vorticity), and the
    full packed assembly with bm = 'full' is J^{-1} to rounding."""
    assert J.BASE_VORTICITY is True, "gal_core uses the total vorticity; gal_jac.BASE_VORTICITY must be True"
    st = J.State(K=2, M=5, nj=10); cm = J.time_mean_c(st.c_full); rng = np.random.default_rng(0)
    for k in range(st.nk):
        A = J.time_mean_block(st, k); dc = np.zeros_like(st.c_full)
        v = rng.standard_normal(A.shape[0]) + 1j*rng.standard_normal(A.shape[0])
        dc[st.K + k] = v.reshape(st.nm, st.nj)
        y = J.jac_array(st.core, cm, st.Omega, dc, 0.0, real=False)[st.K + k].ravel()
        e = np.linalg.norm(A @ v - y)/np.linalg.norm(y); print(f"  time-mean block k={k}: rel.err {e:.1e}")
        assert e < 1e-12
    size = "4,7,6,2"; x = random_state(size); N = len(x)
    P = gal_pc.make_pc(x, size, memcap_gb=2, bm='full', verbose=False)
    for t in range(2):
        v = rng.standard_normal(N)
        e = np.linalg.norm(P.apply(J.jac_action(x, v, size)) - v)/np.linalg.norm(v)
        print(f"  coupled PC bm=full: |P J v - v|/|v| = {e:.1e}"); assert e < 1e-8
    its, rel, _ = gmres_hist(x, size, P); print(f"  GMRES bm=full: {its} its, true rel {rel:.1e}")
    assert its <= 3 and rel < 1e-7


def test_woodbury_trace_rows():
    """Closure rows (dense in m) kept exactly: Woodbury == direct LU of (band + off-band closure rows)."""
    size = "4,7,6,2"; x = random_state(size); N = len(x); rng = np.random.default_rng(1)
    Pb = gal_pc.make_pc(x, size, memcap_gb=2, bm=2, trace='band', verbose=False)
    Pf = gal_pc.make_pc(x, size, memcap_gb=2, bm=2, trace='full', verbose=False)
    assert Pf.report['woodbury_rank'] > 0
    import gal_core as gc
    C = gc._core_for(size); c, Om = gc.unpack_x(x, size)
    A, Aoff = Pf._assemble(C, c, Om)
    f = rng.standard_normal(N - 1)
    y_dir = spla.spsolve((A + Aoff).tocsc(), f); y_wb = Pf._field(f)
    e = np.linalg.norm(y_dir - y_wb)/np.linalg.norm(y_dir); print(f"  Woodbury vs direct: {e:.1e}"); assert e < 1e-8
    v = rng.standard_normal(N); Jv = J.jac_action(x, v, size)
    eb = np.linalg.norm(Pb.apply(Jv) - v)/np.linalg.norm(v); ef = np.linalg.norm(Pf.apply(Jv) - v)/np.linalg.norm(v)
    print(f"  bm=2 |PJv - v|/|v|: trace=band {eb:.2g}, trace=full {ef:.2g}"); assert ef < eb


def test_refuse_before_assembly():
    """make_pc raises GalPCMemoryError (a MemoryError) BEFORE touching x when the model exceeds the cap."""
    t = time.time()
    try:
        gal_pc.make_pc(np.zeros(3), "4,7,6,2", memcap_gb=1e-6, bm='full'); raise AssertionError("no refusal")
    except gal_pc.GalPCMemoryError as e:
        print("  refused:", str(e)[:160], "...")
    assert time.time() - t < 30
    try:
        gal_pc.make_pc(np.zeros(3), "4,7,6,2", memcap_gb=10, bm=0); raise AssertionError("bm=0 accepted")
    except ValueError:
        pass


def test_fill_model():
    """pc_memory_gb's LU model is an UPPER bound of the measured LU nnz (real gal_jac, random state)."""
    worst = 0.0
    for size, bms in (("4,7,6,2", (1, 2, 4, 'full')), ("6,8,12,2", (2, 6, 'full'))):
        x = random_state(size)
        for bm in bms:
            P = gal_pc.make_pc(x, size, memcap_gb=5, bm=bm, verbose=False)
            d = gal_pc.pc_memory_gb(size, bm=bm, detail=True)
            nnz_model = d['lu']*1e9/gal_pc.BYTES['f64']
            r = P.report['lu_nnz']/nnz_model; worst = max(worst, r)
            print(f"  {size} bm={P.bm}: LU nnz {P.report['lu_nnz']:.3g}, model {nnz_model:.3g} (ratio {r:.2f}), "
                  f"fill/(L w) = {P.report['fill_per_Lw']:.2f}")
    assert worst <= 1.0


def test_production_verdict():
    """Modelled memory at the run_gal.sh stage sizes; production (doc 80) is infeasible under 35 GB."""
    for size in ("16,10,48,8", "16,14,160,16", "28,64,603,25"):
        tab = gal_pc.memory_table(size, bms=(1, 4, 8, 'full'))
        print(f"  {size}: " + ", ".join(f"bm={b}: {g:.3g} GB" for b, g in tab)
              + f"   [timemean bm=1: {gal_pc.pc_memory_gb(size, bm=1, mode='timemean'):.3g} GB]")
    assert gal_pc.pc_memory_gb("28,64,603,25", bm=1) > 35
    assert gal_pc.pc_memory_gb("28,64,603,25", bm=1, mode='timemean') > 35


def test_state_layout_legacy():
    st = J.State(K=2, M=6, nj=10)
    pc = gal_pc.GalPC(st, bm=None, cap_bytes=1e9)
    N = st.nk*st.nm*st.nj + 1
    A = spla.LinearOperator((N, N), matvec=lambda v: J.jac_action(st, v), dtype=complex)
    M_ = pc.as_linear_operator(); rhs = np.random.default_rng(1).standard_normal(N) + 0j; h = []
    AP = spla.LinearOperator((N, N), matvec=lambda y: A @ (M_ @ y), dtype=complex)
    y, _ = spla.gmres(AP, rhs, rtol=1e-8, restart=200, maxiter=1, callback=h.append, callback_type='pr_norm')
    r = np.linalg.norm(A @ (M_ @ y) - rhs)/np.linalg.norm(rhs)
    print(f"  legacy State time-mean PC (full band): {len(h)} its, rel {r:.1e}"); assert r < 1e-6


def test_oseen():
    """mode 'oseen' (v24): per-k solve == time-mean operator (band bm) + the FULL closure rows (Woodbury);
    GMRES on the synthetic wake state: bm=1 converges (~31 its), bm=0 (candidate (a)) stalls."""
    import gal_core as gc
    size = "6,8,16,2"; x = wake_state(size, a1=0.6)
    C = gc._core_for(size); c, Om = gc.unpack_x(x, size); n = C.n; ti = np.asarray(C.basis.trace_idx)
    P = gal_pc.make_pc(x, size, memcap_gb=2, mode='oseen', verbose=False)
    assert P.bm == gal_pc.OSEEN_DEFAULT_BM == 1
    for k in (0, 1):
        B = J.block(C, c, Om, k, k, 1).tocsr()
        full = J._trace_rows_c(C, Om, k, k, 2*C.M); band = J._trace_rows_c(C, Om, k, k, 1)
        r_, c_, v_ = [], [], []
        for key, Tf in full.items():
            D = Tf - band.get(key, 0); tt, jj = np.nonzero(D)
            r_.append(key[0]*n + ti[tt]); c_.append(key[1]*n + jj); v_.append(D[tt, jj])
        B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))), shape=B.shape)
        b = np.random.default_rng(k).standard_normal(B.shape[0]) + 0j
        e = np.linalg.norm(B @ P._solve_k(k, b) - b)/np.linalg.norm(b)
        print(f"  oseen k={k}: |A_k y - b|/|b| = {e:.1e}  (Woodbury rank {P.report['woodbury_rank'][k]})"); assert e < 1e-7
    its, rel, _ = gmres_hist(x, size, P); print(f"  oseen bm=1 wake 6,8,16,2: {its} its, true rel {rel:.1e}")
    assert its <= 45 and rel < 1e-6
    P0 = gal_pc.make_pc(x, size, memcap_gb=2, mode='oseen', bm=0, verbose=False)
    its0, rel0, _ = gmres_hist(x, size, P0, maxit=150); print(f"  oseen bm=0 ((a)): {its0} its, true rel {rel0:.2f}")
    assert rel0 > 0.5          # documents the stall: m <-> m+-1 advection is indispensable


def test_oseen_memory():
    """oseen fits stage 2 (bm=1 ~22 GB) but not production (doc80,603,25: bm=0 332 GB, bm=1 5.3e3 GB)."""
    for size in ("16,10,48,8", "16,14,160,16", "doc80,603,25"):
        print(f"  {size}: " + ", ".join(f"bm={b}: {g:.3g} GB" for b, g in gal_pc.memory_table(size, mode='oseen')))
    assert gal_pc.pc_memory_gb("16,14,160,16", bm=1, mode='oseen') < 30
    assert gal_pc.pc_memory_gb("doc80,603,25", bm=0, mode='oseen') > 30
    try:
        gal_pc.make_pc(np.zeros(3), "doc80,603,25", memcap_gb=30, mode='oseen'); raise AssertionError
    except gal_pc.GalPCMemoryError:
        pass


# ------------------------------------------------------------------ demo (GMRES table on one state)
def demo(argv):
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--demo", required=True, help="size E,p,M,K")
    ap.add_argument("--state", default="seed")
    ap.add_argument("--bm", default="4,8,full")
    ap.add_argument("--trace", default="full")
    ap.add_argument("--dtype", default="f64")
    ap.add_argument("--maxit", type=int, default=300)
    ap.add_argument("--timemean", action="store_true", help="also the legacy time-mean PC (full m band)")
    ap.add_argument("--oseen", default="", help="also mode 'oseen' with these bands, e.g. 0,1,2")
    a = ap.parse_args(argv)
    import gal_core as gc
    size = a.demo
    x = {"seed": lambda: seed_state(size), "random": lambda: random_state(size),
         "wake": lambda: wake_state(size, a1=0.6)}.get(
        a.state, lambda: file_state(a.state, size))()
    r0 = np.linalg.norm(gc.residual(x, size))
    print(f"demo size {size} Re={gc.RE:g} state={a.state} N={len(x)} |R(x)|={r0:.3e}", flush=True)
    cfgs = [("coupled", b) for b in a.bm.split(",") if b] + ([("timemean", "full")] if a.timemean else []) + \
        [("oseen", b) for b in a.oseen.split(",") if b]
    for mode, b in cfgs:
        t = time.time()
        P = gal_pc.make_pc(x, size, memcap_gb=6, bm=b, trace=a.trace, dtype=a.dtype, mode=mode, verbose=False)
        tb = time.time() - t
        its, rel, h = gmres_hist(x, size, P, maxit=a.maxit)
        f = lambda tol: int(np.argmax(h <= tol)) + 1 if np.any(h <= tol) else -1
        rep = getattr(P, "report", {})
        print(f"  {mode:8s} bm={b:>4s}: its={its:4d} true rel={rel:.1e} | its to 1e-2/1e-4/1e-6: "
              f"{f(1e-2)}/{f(1e-4)}/{f(1e-6)} | LU nnz {rep.get('lu_nnz', 0):.3g} | build {tb:.0f}s "
              f"total {time.time()-t:.0f}s", flush=True)


if __name__ == '__main__':
    if "--demo" in sys.argv:
        demo(sys.argv[1:]); sys.exit(0)
    t = time.time()
    for f in (test_blocks_exact, test_woodbury_trace_rows, test_refuse_before_assembly, test_fill_model,
              test_production_verdict, test_state_layout_legacy, test_oseen, test_oseen_memory):
        t1 = time.time(); print(f"{f.__name__}:", flush=True); f(); print(f"  PASS ({time.time()-t1:.0f}s)", flush=True)
    print(f"all PASS  time {time.time()-t:.1f}s")
