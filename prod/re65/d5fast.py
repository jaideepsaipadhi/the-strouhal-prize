"""D5 AT PRODUCTION SIZE, IN SECONDS: VERIFIED INVERSE BOUND FROM FLOAT BLAS + A PRIORI ROUNDING BOUNDS.

The dense-arb certificate costs O(N^3) BALL operations (N=961 in 5 s -> N~9000 in ~1 h, several GB).
The standard fix (Rump / Oishi / Higham Thm 3.5) keeps every product in plain float64 and bounds the
rounding a priori. For C = fl(Abar A) with A SPARSE (k = max nonzeros per column), entrywise
        |fl(Abar A) - Abar A| <= gamma_k |Abar||A|,     gamma_k = k u/(1 - k u),  u = 2^-53,
so   rho := ||I - Abar A||_inf <= ||I - fl(C)||_inf (1+g) + gamma_k || |Abar| |A| ||_inf (1+g)^2,
with g = gamma_{N+2} absorbing the rounding in the row sums and in |Abar||A| itself. Then
        ||A^{-1} P||_inf <= ||Abar P||_inf (1+g) / (1 - rho)          whenever rho < 1,
P = drop the exact psi-wall rows (D3). Abar = numpy inverse; it need not be accurate, only good enough
that rho < 1. Rigorous under IEEE-754 round-to-nearest (no FMA assumption needed: the bounds hold for
any evaluation order). VALIDATION FIRST: at N = 961 the bound must sit at or above the arb certificate
(593.626546) and within rounding of it.
"""
import time, numpy as np, scipy.sparse as sp
import steadyom

U = 2.0**-53
gam = lambda k: k*U/(1 - k*U)

def J_at(Nr, Nt, Rn, Re, lam):
    a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=float(__import__('os').environ.get('AMAP','0.75')))
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    a.lam_e = lam; a.symbol()
    return a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()

def certify(A, Nt):
    t = time.time()
    real = np.all(A.data.imag == 0)
    if real: A = A.real.tocsc()
    N = A.shape[0]; k = int(np.diff(A.indptr).max())
    Ab = np.linalg.inv(A.toarray())
    C = np.asarray((A.T @ Ab.T).T)                         # fl(Abar A), A sparse
    np.fill_diagonal(C, np.diag(C) - 1.0)                   # C <- fl(C) - I
    r1 = np.abs(C).sum(axis=1).max()
    del C
    absA = abs(A)
    M = np.asarray((absA.T @ np.abs(Ab).T).T)               # |Abar||A|
    r2 = M.sum(axis=1).max(); del M
    g = gam(N + 2)
    rho = r1*(1 + g) + gam(k)*r2*(1 + g)**2
    nb = np.abs(Ab[:, Nt:]).sum(axis=1).max()*(1 + g)
    return N, k, rho, nb/(1 - rho) if rho < 1 else float('inf'), time.time() - t

if __name__ == "__main__":
    print("VALIDATION vs arb (24x20 R_n=8 Re=40 lam=0, arb certificate 593.626546):")
    N, k, rho, b, dt = certify(J_at(24, 20, 8.0, 40.0, 0.0), 20)
    print("   N=%d k=%d  rho <= %.3e   ||A^{-1}P||_inf <= %.6f   (%.1f s)" % (N, k, rho, b, dt), flush=True)
