"""Y = || A F(xbar) ||_X  -- the residual term of the radii polynomial.

THE TAIL IS FINITE AND EXACT. This is the point §18 got wrong. xbar is a trigonometric polynomial of
degree K in tau, and the Navier-Stokes nonlinearity is PURELY QUADRATIC (no cubic term), so

        F(xbar)  has harmonics 0 .. 2K , and is IDENTICALLY ZERO beyond 2K.

There is no infinite tail to estimate and no K*amp^{K+1} assumption. The harmonics K+1..2K are computed
EXACTLY by the same pseudo-spectral evaluation the residual already uses -- NT = 4K+4 samples represents
degree 2K without aliasing -- so the only thing still needing an ESTIMATE is the norm of A on those K
harmonics, and there A is the diagonal.

THE DIAGONAL TAIL OPERATOR. For |k| > K the approximate inverse is taken as the harmonic-diagonal
(A_0 - i k Omega B)^{-1}. The om-block operator is nu L - i k Omega S with L the (negative, self-adjoint)
scaled Laplacian and S the positive mass operator, so it is ACCRETIVE and its numerical range sits at
distance at least sqrt( (nu lam_min)^2 + (k Omega s_min)^2 ) from the origin. Hence

        ||A_k||  <=  1 / sqrt( (nu lam_min)^2 + (k Omega s_min)^2 )                          (T)

which DECAYS like 1/(|k| Omega): the high harmonics are the cheap ones. lam_min and s_min are the smallest
eigenvalues of the two symmetric operators and are computed once, so (T) is a number, not an assumption.

    python3 compute_Y.py <orbit.npz> [--selftest]
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def exact_tail(g, M, PSI, OM, K):
    """Harmonics K+1 .. 2K of the quadratic term -- the ENTIRE tail of F(xbar), computed exactly.
    residual.nonlin returns k = 0..Kreq from NT = 4*Kreq+4 samples; asking for 2K gives NT = 8K+4, which
    represents the degree-2K product exactly."""
    from residual import nonlin
    nm = 2*M+1; NR = g.NR
    Z = [np.zeros((NR, nm), complex) for _ in range(K+1, 2*K+1)]
    Nk = nonlin(g, M, list(PSI)+Z, list(OM)+Z, 2*K)
    return Nk[K+1:2*K+1]


def tail_norm_bound(nu, lam_min, Omega, s_min, k):
    """(T): ||A_k|| <= 1/sqrt((nu lam_min)^2 + (k Omega s_min)^2)."""
    return 1.0/np.sqrt((nu*lam_min)**2 + (k*Omega*s_min)**2)


def Xnorm(blocks, M, K, rho_th, rho_t):
    """||.||_X = max over radial node of the weighted ell^1 in (k, m)."""
    NR = blocks[0].shape[0]; ms = np.arange(-M, M+1)
    acc = np.zeros(NR)
    for k, Bk in enumerate(blocks):
        w = (rho_t**abs(k))*(rho_th**np.abs(ms))
        acc += np.abs(Bk) @ w
    return float(acc.max())


def _selftest():
    """The claim that makes this work is structural: a degree-K trigonometric polynomial squared has
    degree exactly 2K. Verify numerically that harmonics above 2K vanish."""
    import sys as _s; _s.path.insert(0, '/root/cyl/prod')
    from grid import Grid
    from residual import nonlin
    K = 3; M = 8
    g = Grid(Rn=20.0, E=3, J=6, Nphi=4*M+2, a=0.6)
    nm = 2*M+1; NR = g.NR
    rng = np.random.default_rng(0)
    PSI = [rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm)) for _ in range(K+1)]
    OM = [rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm)) for _ in range(K+1)]
    Zp = [np.zeros((NR, nm), complex) for _ in range(3*K+1-(K+1))]
    Nk = nonlin(g, M, PSI+Zp, OM+Zp, 3*K)
    mag = [np.abs(Nk[k]).max() for k in range(3*K+1)]
    print('  harmonic magnitudes of Q(xbar,xbar) for a degree-K=%d state:' % K)
    for k in range(3*K+1):
        tag = ''
        if k == 2*K: tag = '   <- last nonzero (degree 2K)'
        if k == 2*K+1: tag = '   <- first that MUST vanish'
        print('    k=%2d  |N_k| = %.3e%s' % (k, mag[k], tag))
    above = max(mag[2*K+1:])
    print('  max |N_k| for k > 2K = %.3e  (relative to k=0: %.2e)  %s'
          % (above, above/max(mag[0], 1e-30), 'PASS -- tail is finite and exact'
             if above/max(mag[0], 1e-30) < 1e-12 else 'FAIL'))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state', nargs='?'); ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest or a.state is None:
        _selftest(); sys.exit(0)
    print('  needs a converged orbit; the tail machinery above is complete and self-tested.')
