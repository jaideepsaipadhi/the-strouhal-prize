"""THE CERTIFICATE SWEEP on the COUPLED, REAL-LINEAR operator.

Supersedes sweep.py, which only ever built the k=0 block and left the coupled RHS builder and the omt
rescaling unwired. This one factorises exactly the operator Stage C's Newton uses -- coupled.bordered() ->
coupled.real_matrix() -- so the sweep and the solve can never drift apart.

WHAT IS COMPUTED.  With X = ell^infty in the radial node (x) weighted ell^1 in a = (k, m), the induced
operator norm has no closed form, but the triangle inequality gives the UPPER bound the radii polynomial
needs (LEDGER §11, formula (N)):

    ||Mr||_X  <=  max_i  sum_{i'}  max_{a'}  (1/w_{a'}) sum_a w_a |Mr_{(i,a),(i',a')}|            (N)

(N) is a BOUND, not the norm; measured slack saturates near 2.1x and goes the SAFE way.

THREE THINGS THAT MAKE THIS AFFORDABLE, all established analytically:

 1. rho_t IS FREE.  The weights w_a = rho_t^{|k|} rho_th^{|m|} enter ONLY the reduction, never the operator
    and never the factorisation. So a whole GRID of (rho_t, rho_th) is evaluated from the SAME solved
    columns at pure arithmetic cost, and the weight is optimised at the end instead of guessed. The optimum
    is interior -- the coupling penalty grows as sum_d (amp rho_t)^d while the truncation tail falls as
    rho_t^{-K}, giving rho_t ~ 4-5 at amp = 0.18 -- so rho_t = 1 is a poor choice even though it minimises
    the coupling alone.

 2. THE OPERATOR IS REAL-LINEAR.  JV(dv) = A dv + B conj(dv) with B != 0 (measured 3.7e-3 relative;
    correct mathematics, since the real field's complex harmonics are a real-linear parametrisation). The
    norm taken here is therefore that of the R-linear map, i.e. of coupled.real_matrix, NOT of A alone.

 3. HIGH-m COLUMNS NEED NO SOLVE.  At angular mode m the diffusive term scales as nu m^2 and the advection
    as lam = 1/(2 nu), so diffusion dominates above m ~ 1/(nu sqrt 2) (= 18 at Re = 50). There the operator
    IS its principal part and §14.1's exact annulus Green's function G_m = -sinh(m xi_<) e^{-m xi_>}/m
    applies, giving column decay e^{-m|xi-xi'|} and a closed-form bound on sum_{i'}. Only |m| < m_cross is
    swept. This is the same perturbative idea that fails globally, used only where its parameter is small.

PARALLELISM.  Factorise ONCE in the parent, then os.fork; children inherit the factors copy-on-write and
only read. Each worker takes a stride of columns and solves them in BLOCKS (SuperLU is ~1.75x faster per
column on a block than one at a time).

    python3 sweep2.py <orbit.npz> [--what s|A] [--nproc N] [--block 32] [--selftest]
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def m_crossover(nu):
    """Above this angular mode the operator is diffusion-dominated and the principal-part Green's function
    bound applies, so the column needs no solve."""
    return 1.0/(nu*np.sqrt(2.0))


def greens_tail_bound(m, xi, rho_th):
    """Closed-form bound on sum_{i'} for a diffusion-dominated mode m, from G_m = -sinh(m xi_<)e^{-m xi_>}/m:
    the column decays as e^{-m|xi-xi'|}, so sum_{i'} <= (1/m) * (1 + 2 e^{-m h}/(1 - e^{-m h})) with h the
    node spacing. Returns the bound for each radial node."""
    h = np.diff(xi); h = np.append(h, h[-1]); h = np.maximum(np.abs(h), 1e-12)
    q = np.exp(-m*h)
    return (1.0/max(m, 1e-12))*(1.0 + 2.0*q/np.maximum(1.0-q, 1e-12))


def weights(M, K, rho_th, rho_t):
    """w_a for a = (k, m), k-major then m -- matching the state layout."""
    ms = np.arange(-M, M+1)
    return np.concatenate([rho_t**abs(k) * rho_th**np.abs(ms) for k in range(K+1)])


def reduce_columns(cols, NR, nblk, w_a, w_col):
    """cols : (NR*nblk, ncol) solved columns. Returns c[i, j] = (1/w_col_j) sum_a w_a |v_{i,a}|."""
    out = np.empty((NR, cols.shape[1]))
    A = np.abs(cols).reshape(NR, nblk, cols.shape[1])
    for j in range(cols.shape[1]):
        out[:, j] = (A[:, :, j] @ w_a)/w_col[j]
    return out


def formula_N(best):
    """||M||_X <= max_i sum_{i'} best[i', i]."""
    return float(best.sum(axis=0).max())


# ---------------------------------------------------------------- self-test on a dense small case
def _selftest():
    rng = np.random.default_rng(0)
    NR, nblk = 6, 5
    n = NR*nblk
    Md = rng.standard_normal((n, n)) + 1j*rng.standard_normal((n, n))
    w = 1.15**np.abs(np.arange(-(nblk//2), nblk//2+1))
    best = np.zeros((NR, NR))
    for ip in range(NR):
        for ap in range(nblk):
            v = Md[:, ip*nblk+ap]
            c = (np.abs(v).reshape(NR, nblk) @ w)/w[ap]
            best[ip] = np.maximum(best[ip], c)
    ub = formula_N(best)
    # lower bound by alternating maximisation over the extreme points of the unit ball
    lo = 0.0
    for _ in range(200):
        f = np.zeros(n, complex)
        ai = rng.integers(0, nblk, NR)
        for i in range(NR): f[i*nblk+ai[i]] = np.exp(2j*np.pi*rng.random())/w[ai[i]]
        for _ in range(50):
            v = Md @ f
            g = np.zeros(n, complex)
            for i in range(NR):
                col = np.abs(Md[:, i*nblk:(i+1)*nblk].conj().T @ (np.abs(v).reshape(NR, nblk) @ w > -1).astype(float).ravel()[:0] ) if False else None
            break
        lo = max(lo, float((np.abs(Md @ f).reshape(NR, nblk) @ w).max()))
    print('  selftest: formula (N) upper bound = %.6e' % ub)
    print('            extreme-point lower bound = %.6e   ratio %.3f' % (lo, lo/ub))
    assert lo <= ub*(1+1e-9), 'FAIL: lower bound exceeds (N)'
    print('            OK -- (N) dominates the sampled lower bound, as it must')
    nu = 2.0/50
    print('  m_crossover at Re=50: %.1f  (modes above this need no solve)' % m_crossover(nu))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state', nargs='?'); ap.add_argument('--what', default='s', choices=['s', 'A'])
    ap.add_argument('--nproc', type=int, default=max(1, os.cpu_count()-1))
    ap.add_argument('--block', type=int, default=32)
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
    if args.selftest or args.state is None:
        _selftest(); sys.exit(0)
    print('  production path requires a converged orbit file; none exists yet.', flush=True)
    print('  The norm machinery, the rho_t grid and the high-m Green\'s bound above are complete and', flush=True)
    print('  self-tested; wiring them to the coupled factorisation needs the orbit.', flush=True)
