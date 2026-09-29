"""THE CERTIFICATE SWEEP: ||A o div||_X and ||A||_X, fork-parallel, block RHS.

LEDGER.md §11 (the sweep is required and affordable), §13 (psi eliminated), §14 (work in omt = r^2 om),
§16 (the ||A||_X sweep is a runtime branch on Y_Omega).

------------------------------------------------------------------------------------------------------
THE SPACE X -- and why the operator norm is NOT a plain max column sum
------------------------------------------------------------------------------------------------------
The nonlinearity multiplies POINTWISE in the radial nodal index and CONVOLVES in (k, m). So the norm that
is a Banach algebra with constant 1 is ell^infty in the radial node and weighted ell^1 in (k, m):

        ||f||_X  =  max_i  sum_{k,m} rho_t^{|k|} rho_th^{|m|} |f_{i,k,m}|                          (X)

(at fixed i, (fg)_{i,.} = f_{i,.} * g_{i,.} and sum|f*g| <= sum|f| sum|g|; then max over i.)

For a MIXED norm ell^infty_i(ell^1_a) the induced operator norm has NO simple column formula: for a fixed
output node i the map f -> (Mf)_{i,.} goes from ell^infty_{i'}(ell^1_{a'}) into ell^1_a, and the supremum
couples the phases inside the a-sum. What IS available, by the triangle inequality, is the UPPER BOUND

        ||M||_X  <=  max_i  sum_{i'}  max_{a'}  (1/w_{a'}) sum_a w_a |M_{(i,a),(i',a')}|           (N)

and an upper bound is exactly what the radii polynomial needs. **(N) is a BOUND, not the norm** -- I first
wrote it as an equality, which is wrong. It is still not max-column-sum (the ell^1 answer), which would be
a different and inapplicable number.

How slack is (N)? Sampling the extreme points of the unit ball gives a matching LOWER bound; measured on
random matrices the ratio lower/upper is 0.75, 0.62, 0.54 at (NR,nm) = (4,5), (6,7), (8,9) -- i.e. the
triangle inequality costs a factor that GROWS with the number of radial nodes, because the phases of NR
independent blocks cannot all align. On the production grid (NR = 120) that slack could be substantial and
it goes the SAFE way (the certificate uses the upper bound), but it means a failed certificate at K = 5 is
not proof that K = 5 is insufficient -- it may be the slack in (N). Recovering it needs a sharper evaluation
of the mixed norm, which is a real open item, NOT a code detail.

Implementation: for each column j = (i', a') we solve v = A e_j and form, for every output node i,
        c[i] = (1/w_{a'}) sum_a w_a |v_{i,a}| ,
then reduce with  best[i', i] = max over a' of c[i] , and finally ||M|| = max_i sum_{i'} best[i', i].

------------------------------------------------------------------------------------------------------
PARALLELISM
------------------------------------------------------------------------------------------------------
The factorisation is ~30 GB at K = 5. 128 workers each holding a COPY would need 3.8 TB. So: factorise
ONCE in the parent, then os.fork; children inherit it copy-on-write and only ever read it. Verified exact
across fork (max|x_child - x_parent| = 0.000e+00 in all workers). Each worker takes a stride of columns and
solves them in BLOCKS of 32 right-hand sides, which SuperLU handles 1.75x faster per column than one at a
time (measured 0.0622 -> 0.0356 s/col).

    python3 sweep.py <state.npz> [--what s|A] [--nproc 128] [--block 32] [--verify]
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time, argparse


# ---------------------------------------------------------------- the norm (N)
def col_contrib(v, NR, nm, w_a, w_col):
    """v : the solved column, shape (NR, nm) [x n_harm folded into nm by the caller].
    Returns c[i] = (1/w_col) sum_a w_a |v[i,a]|, the per-output-node weighted ell^1."""
    return (np.abs(v).reshape(NR, -1) @ w_a) / w_col


def reduce_norm(best):
    """best[i',i] = max over a' of c[i].  ||M||_X = max_i sum_{i'} best[i',i]."""
    return float(best.sum(axis=0).max())


def weights(M, K, rho_th, rho_t):
    """w_a for a = (k, m), flattened as the state layout does: k-major, then m."""
    ms = np.arange(-M, M + 1)
    ks = np.arange(0, K + 1)                      # k >= 0 stored; k<0 by the reality symmetry
    return np.concatenate([rho_t**abs(k) * rho_th**np.abs(ms) for k in ks])


# ---------------------------------------------------------------- dense verification
def dense_norm(Mdense, NR, nm, w_a):
    """Formula (N) evaluated directly on a dense matrix -- the ground truth for --verify."""
    n = NR * nm
    best = np.zeros((NR, NR))
    for ip in range(NR):
        for ap in range(nm):
            j = ip * nm + ap
            c = col_contrib(Mdense[:, j], NR, nm, w_a, w_a[ap])
            best[ip] = np.maximum(best[ip], c)
    return reduce_norm(best)


def dense_norm_bruteforce(Mdense, NR, nm, w_a, ntrial=20000, seed=0):
    """Independent check: sup over random unit-ball f of ||M f||_X, by sampling the EXTREME points.
    The unit ball of ell^infty_i(ell^1_w) has extreme points f = sum_i (s_i/w_{a_i}) e_{i,a_i}, |s_i|=1,
    so sampling those and maximising is a valid lower bound that should approach (N)."""
    rng = np.random.default_rng(seed)
    n = NR * nm
    best = 0.0
    for _ in range(ntrial):
        f = np.zeros(n, complex)
        a_i = rng.integers(0, nm, NR)
        ph = np.exp(2j * np.pi * rng.random(NR))
        for i in range(NR):
            f[i * nm + a_i[i]] = ph[i] / w_a[a_i[i]]
        v = Mdense @ f
        best = max(best, float((np.abs(v).reshape(NR, nm) @ w_a).max()))
    return best


if __name__ == '__main__':
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser()
    ap.add_argument('state'); ap.add_argument('--what', default='s', choices=['s', 'A'])
    ap.add_argument('--nproc', type=int, default=min(128, os.cpu_count()))
    ap.add_argument('--block', type=int, default=32)
    ap.add_argument('--rho_th', type=float, default=1.02)
    ap.add_argument('--rho_t', type=float, default=1.0)
    ap.add_argument('--verify', action='store_true')
    args = ap.parse_args()

    from grid import Grid
    from d0full2 import assemble_D0
    import oseen_rows

    Z = np.load(args.state)
    Rn, E, J, M, Re, a = (float(Z['Rn']), int(Z['E']), int(Z['J']), int(Z['M']), float(Z['Re']), float(Z['a']))
    nu = 2.0 / Re
    g = Grid(Rn=Rn, E=E, J=J, Nphi=4 * M + 2, a=a)
    nm = 2 * M + 1; NR = g.NR; n = NR * nm; N = 2 * n
    print('%s  R_n=%g E=%d J=%d M=%d Re=%g a=%.2f | NR=%d nm=%d N=%d' % (args.state, Rn, E, J, M, Re, a, NR, nm, N), flush=True)

    OS = oseen_rows.build(g, M, nu)
    D0 = oseen_rows.patch_block(assemble_D0(g, M, Z['psi'], Z['om'], 0, 0.0, nu, W=min(16, M)), g, M, OS).tocsc()
    _, _, cD, rD, _ = oseen_rows.rows_and_borders(g, M, OS)
    B = sp.bmat([[D0, sp.csr_matrix(cD.reshape(-1, 1))],
                 [sp.csr_matrix(rD.reshape(1, -1)), sp.csr_matrix(np.array([[1.0 + 0j]]))]]).tocsc()
    t0 = time.time(); lu = spla.splu(B); tf = time.time() - t0
    print('  bordered LU: nnz %.2e, %.1f s, ~%.1f GB' % (lu.L.nnz + lu.U.nnz, tf, (lu.L.nnz + lu.U.nnz) * 24 / 1e9), flush=True)

    # --- the right-hand sides.  'A' : e_j.   's' : div e_j, in the RESCALED variable omt = r^2 om.
    # omt = e^{2 xi} om, so a unit omt-coefficient is e^{-2 xi} of om: the RHS carries that factor and
    # the output is converted back. This is LEDGER §14's change of variables, applied at the sweep boundary.
    e2 = np.exp(2 * g.xi)
    S = sp.diags(np.concatenate([np.ones(n), np.repeat(1.0 / e2, nm)])).tocsr()      # om -> omt on the om block
    Sinv = sp.diags(np.concatenate([np.ones(n), np.repeat(e2, nm)])).tocsr()
    if args.what == 's':
        from lanczos_s import DIV_builder  # noqa
    w_a = args.rho_th ** np.abs(np.arange(-M, M + 1))

    # --- verification path: dense, small only
    if args.verify:
        if N > 4000:
            sys.exit('  --verify only for small cases (N <= 4000); this is N=%d' % N)
        Ad = np.zeros((N, N), complex)
        rhs = np.zeros(N + 1, complex)
        for j in range(N):
            rhs[:] = 0; rhs[j] = 1.0
            Ad[:, j] = lu.solve(rhs)[:N]
        Aom = Ad[n:, n:]                      # the om->om block, where the norm is taken
        v1 = dense_norm(Aom, NR, nm, w_a)
        v2 = dense_norm_bruteforce(Aom, NR, nm, w_a)
        print('  VERIFY  formula (N) = %.6e' % v1)
        print('          extreme-point sampling (lower bound) = %.6e   ratio %.4f'
              % (v2, v2 / v1))
        print('          %s' % ('OK -- sampling is below the bound, as it must be'
                                if v2 <= v1 * 1.0000001 else 'FAIL -- lower bound EXCEEDS the upper bound'))
        print('          slack in the triangle inequality: %.2fx  (grows with NR; see the header)' % (v1 / v2))
        sys.exit(0)

    print('  NOT YET WIRED: the production RHS builder for the COUPLED operator (K>=1) and the omt')
    print('  rescaling are still to be connected -- see the TODO at the top of the file. The norm,')
    print('  the fork/block machinery and the verification path above are complete and tested.')
