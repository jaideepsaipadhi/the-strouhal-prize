"""ITEM 4 -- SIZE THE COUPLED FACTORISATION BEFORE COMMITTING A POD RUN.

The ledger budgeted ~30-60 GB for "one coupled factorisation", but that figure was computed for the k = 0
block (2n+1 ~ 3e4 unknowns). Stage C's operator is the COUPLED one: (K+1) harmonics, doubly bordered, in
its REAL form (the Jacobian is R-linear, not C-linear -- see coupled.py), so at K = 8, M = 60 it is a real
system of ~5e5. Its fill has never been measured. Everything else is ruled out by measurement: block-Jacobi
gives rho(I - Pinv J) = 5..47 and GMRES will not reach rtol 1e-3 in 960 iterations; ILU gives only 1.1-1.4x
fill reduction and still diverges. The direct factorisation is the only route, so its cost decides whether
the planned run is possible at all.

WHY THIS IS CHEAP -- no Stage A solve per rung
----------------------------------------------
LU fill is a property of the SPARSITY PATTERN, not of the values. The pattern of the coupled operator is
fixed by (E, J, M, K, W) alone: adv_fast emits every entry inside its band regardless of the base state's
values, and which (k, j) blocks exist depends only on whether harmonic |k-j| (A) or k+j (B) is within K.
So a SYNTHETIC state with all harmonics nonzero reproduces the production pattern exactly -- and is the
worst case, since a state with some harmonic identically zero can only drop blocks. That means the ladder
costs one assembly + one factorisation per rung and no flow solve at all.

It factorises the SAME operator Stage C does: coupled.bordered() is shared by run_orbit, this script and
the sweep, so the number measured here is the number the pod will pay.

LEVERS SCANNED
--------------
  W        the retained base-state bandwidth. I EXPECTED this to be the dominant fill lever and it is NOT:
           measured nnz(LU)/N ~ W^0.14 over W = 6..10, i.e. nearly free. That is a useful result -- it means
           the accuracy-costing truncation does NOT have to be traded against memory, and the factorisation
           can be run at the W = 24-32 the ledger wants.
  permc    SuperLU's column ordering. COLAMD vs MMD_AT_PLUS_A can differ by a large factor and costs nothing.

    python3 fillscan.py                          # default ladder, then extrapolate
    python3 fillscan.py --rungs 60:8:8,60:8:16   # explicit M:K:W triples
    python3 fillscan.py --target 60:8:24         # production point to extrapolate to
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import sys, os, time, argparse, resource, gc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def rss_gb():
    """CURRENT resident memory. ru_maxrss is a HIGH-WATER MARK that never decreases, so differencing it
    across rungs gives 0.00 GB for every rung after the first and a nonsense bytes/nnz. Read statm."""
    try:
        with open('/proc/self/statm') as f: pages = int(f.read().split()[1])
        return pages*os.sysconf('SC_PAGE_SIZE')/1e9
    except Exception:
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6


def sizeof(E, J, M, K):
    """N of the real system WITHOUT assembling it. The target point is a ~3e5 system whose assembly alone
    exhausts memory, so the extrapolation must never build it -- that is what OOM-killed the first run."""
    from grid import Grid
    from symmetry import embed
    g = Grid(Rn=20.0, E=E, J=J, Nphi=4*M+2, a=0.70); NR = g.NR
    tot = 0
    for k in range(K+1):
        S_, _ = embed(k, M, NR); tot += 2*S_.shape[1]
    return 2*(tot+2)-2, NR


def one(E, J, M, K, W, Rn=20.0, Re=54.0, a=0.70, permc='COLAMD', factor=True):
    from grid import Grid
    from symmetry import embed, project, sym_project
    import oseen_rows, coupled
    nu = 2.0/Re
    g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=a)
    nm = 2*M+1; NR = g.NR; n = NR*nm
    rng = np.random.default_rng(0)
    # synthetic state: pattern-correct and worst case (every harmonic present)
    PSI = [sym_project(rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm)), k) for k in range(K+1)]
    OM = [sym_project(rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm)), k) for k in range(K+1)]
    EMB = {}; PRJ = {}
    for k in range(K+1):
        S_, _ = embed(k, M, NR); P_, _ = project(k, M, NR)
        EMB[k] = sp.block_diag([S_, S_]).tocsr(); PRJ[k] = sp.block_diag([P_, P_]).tocsr()
    sizes = [EMB[k].shape[1] for k in range(K+1)]
    off = np.cumsum([0]+sizes); NTOT = off[-1]+2
    tref = rng.standard_normal(NTOT-2).astype(complex)       # dense row; values irrelevant to the pattern
    OS = oseen_rows.build(g, M, nu)

    t0 = time.time()
    Ac, Bc = coupled.bordered(g, M, PSI, OM, 0.5, K, nu, OS, EMB, PRJ, sizes, off, tref, W=W)
    Mr = coupled.real_matrix(Ac, Bc, NTOT)
    ta = time.time()-t0
    N = Mr.shape[0]; nnzA = Mr.nnz
    del Ac, Bc; gc.collect()
    row = dict(E=E, J=J, M=M, K=K, W=W, NR=NR, N=N, nnzA=nnzA, t_asm=ta,
               nnzLU=None, t_lu=None, gb=None, fill=None)
    if factor:
        r0 = rss_gb(); t0 = time.time()
        try:
            lu = spla.splu(Mr, permc_spec=permc)
        except Exception as e:
            row['err'] = str(e)[:60]; return row
        row['t_lu'] = time.time()-t0
        row['nnzLU'] = lu.L.nnz + lu.U.nnz
        row['fill'] = row['nnzLU']/nnzA
        row['gb'] = max(rss_gb()-r0, 0.0)
        del lu; gc.collect()
    return row


def fmt(r):
    if r.get('err'): return '  M=%-3d K=%-2d W=%-3d N=%-7d              FAILED: %s' % (r['M'], r['K'], r['W'], r['N'], r['err'])
    return ('  M=%-3d K=%-2d W=%-3d NR=%-4d N=%-7d nnzA=%.2e  LU=%.2e  fill=%5.1fx  %6.1fs  %5.2f GB'
            % (r['M'], r['K'], r['W'], r['NR'], r['N'], r['nnzA'], r['nnzLU'], r['fill'], (r['t_lu'] or 0), (r['gb'] or 0)))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--rungs', default='')
    ap.add_argument('--target', default='60:8:24')
    ap.add_argument('--permc', default='COLAMD')
    ap.add_argument('--timeout', type=int, default=7200)
    ap.add_argument('--E', type=int, default=8); ap.add_argument('--J', type=int, default=16)
    args = ap.parse_args()

    if args.rungs:
        rungs = []
        for t in args.rungs.split(','):
            M, K, W = (int(v) for v in t.split(':')); rungs.append((M, K, W))
    else:
        # a ladder that separates the three exponents: grow M at fixed (K,W), then K, then W
        rungs = [(16, 2, 8), (20, 2, 8), (24, 2, 8), (28, 2, 8),
                 (20, 3, 8), (20, 4, 8), (20, 5, 8),
                 (20, 2, 12), (20, 2, 16), (20, 2, 20)]
    print('coupled-factorisation ladder  (E=%d J=%d, permc=%s)' % (args.E, args.J, args.permc), flush=True)
    print('  synthetic state: pattern-correct worst case; fill depends on pattern, not values', flush=True)
    # Each rung is factorised in a CHILD PROCESS. A rung that exhausts memory then kills only the child --
    # the ladder records it as OOM and carries on to the rest. Running them in-process means one bad rung
    # OOM-kills the whole job and you learn nothing from the rungs that would have succeeded, which is
    # exactly how the first attempt at this was lost.
    from multiprocessing import Process, Pipe

    def child(conn, E, J, M, K, W, permc):
        try: conn.send(one(E, J, M, K, W, permc=permc))
        except Exception as e: conn.send({'M': M, 'K': K, 'W': W, 'N': 0, 'nnzA': 0, 'err': repr(e)[:60]})
        finally: conn.close()

    rows = []
    for (M, K, W) in rungs:
        par, ch = Pipe()
        p_ = Process(target=child, args=(ch, args.E, args.J, M, K, W, args.permc)); p_.start()
        r = par.recv() if par.poll(args.timeout) else None
        p_.join(10)
        if r is None:
            p_.terminate()
            N_, NR_ = sizeof(args.E, args.J, M, K)
            r = {'M': M, 'K': K, 'W': W, 'N': N_, 'nnzA': 0,
                 'err': 'OOM or exceeded %ds' % args.timeout}
        rows.append(r); print(fmt(r), flush=True)

    ok = [r for r in rows if r.get('nnzLU')]
    Mt, Kt, Wt = (int(v) for v in args.target.split(':'))
    Nt, NRt = sizeof(args.E, args.J, Mt, Kt)
    print('\n  TARGET M=%d K=%d W=%d : NR=%d, real system N = %d' % (Mt, Kt, Wt, NRt, Nt), flush=True)

    # ONE multivariate fit, not three chained ones. Fitting the K-family on nnz/N and then multiplying it
    # by an N-exponent obtained at fixed K double counts K, because N itself grows with K. Regress
    #        log nnz(LU) = c + a log N + b log(K+1) + d log W
    # over every rung at once, which attributes each effect exactly once.
    A_ = np.column_stack([np.ones(len(ok)),
                          np.log([r['N'] for r in ok]),
                          np.log([r['K']+1 for r in ok]),
                          np.log([r['W'] for r in ok])])
    y_ = np.log([r['nnzLU'] for r in ok])
    coef, *_ = np.linalg.lstsq(A_, y_, rcond=None)
    c, a_N, b_K, d_W = coef
    resid_ = y_ - A_ @ coef
    byte = np.median([r['gb']*1e9/r['nnzLU'] for r in ok if r['gb'] and r['gb'] > 0.02] or [12.0])
    print('  fit  log nnz(LU) = %.2f + %.2f log N + %.2f log(K+1) + %.2f log W'
          % (c, a_N, b_K, d_W), flush=True)
    print('       residual spread %.1f%% (max %.1f%%) over %d rungs'
          % (100*np.std(resid_), 100*np.abs(resid_).max(), len(ok)), flush=True)
    if len(ok) < 8:
        print('       WARNING: %d rungs is too few to separate three exponents -- a small residual here is'
              % len(ok), flush=True)
        print('       a fit with too little data, not a good fit. (4 rungs gave N^2.05 where 9 gave N^1.62.)', flush=True)
    pred = float(np.exp(c + a_N*np.log(Nt) + b_K*np.log(Kt+1) + d_W*np.log(Wt)))
    print('\n  PREDICTED LU nnz = %.2e  ->  ~%.0f GB  (at %.0f bytes/nnz, measured)'
          % (pred, pred*byte/1e9, byte), flush=True)
    print('  Largest rung ACTUALLY factorised: N=%d, %.2f GB -- that is the only hard number;'
          % (max(r['N'] for r in ok), max((r['gb'] or 0) for r in ok)), flush=True)
    print('  the prediction extrapolates %.1fx in N beyond it. Treat it as go/no-go and confirm by'
          % (Nt/max(r['N'] for r in ok)), flush=True)
    print('  factorising the largest rung that fits in the pod.', flush=True)
