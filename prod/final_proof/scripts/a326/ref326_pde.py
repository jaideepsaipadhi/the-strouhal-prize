"""326 (a) REFERENCE for k != 0: exterior Oseen DtN for band-limited traces by a direct PDE solve (no Bessel functions).
Same as a313/ref313_pde.py with the time-harmonic term:  (nu Delta - d_x - s) om = 0,  s = i k Omega,  on R < r < R + L,
Fourier |m| <= Mref, Chebyshev in r, om_m(R) = delta_{m m'} (|m'| <= M), om(R + L) = 0.  Xref[m, m'] = om_m',r(R), complex.
k = 0 reproduces ref313 exactly.  usage (module): ref_dtn(M, R, Re, L, Nr, Mref, s) -> (X (2M+1)^2 complex, residual);
ref_dtn.Xall = om_r on all |m| <= Mref (out-of-band coupling)."""
import numpy as np


def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(1))
    return D, x


def ref_dtn(M, R, Re=65.0, L=8.0, Nr=96, Mref=1024, s=0.0):
    nu = 2.0 / Re
    D, x = cheb(Nr)
    r = R + L * (1 - x) / 2
    D1 = -(2.0 / L) * D
    D2 = D1 @ D1
    ir = 1.0 / r
    I_ = slice(1, Nr)
    ms = np.arange(-Mref, Mref + 1)
    nm = len(ms)
    ncol = 2 * M + 1
    E = np.eye(Nr + 1)

    def diag_blk(m):
        return (nu * (D2 + ir[:, None] * D1 - (m * m) * np.diag(ir ** 2)) - s * E)[I_, :]

    def lo_blk(m):
        return (-0.5 * D1 + np.diag(0.5 * (m - 1) * ir))[I_, :]

    def up_blk(m):
        return (-0.5 * D1 - np.diag(0.5 * (m + 1) * ir))[I_, :]

    def bdry(mm):
        b = np.zeros((1, ncol))
        if abs(mm) <= M:
            b[0, M + mm] = 1.0
        return b
    Cp, Fp = [None] * nm, [None] * nm
    prevC = prevF = None
    for i, m in enumerate(ms):
        A = diag_blk(m).astype(complex)
        f = -A[:, [0]] @ bdry(m)
        Lb, Ub = lo_blk(m), up_blk(m)
        if i > 0:
            f = f - Lb[:, [0]] @ bdry(m - 1)
        if i < nm - 1:
            f = f - Ub[:, [0]] @ bdry(m + 1)
        Ai = A[:, I_]
        if i > 0:
            Li = Lb[:, I_]
            Ai = Ai - Li @ prevC
            f = f - Li @ prevF
        lu = np.linalg.inv(Ai)
        Cp[i] = lu @ Ub[:, I_] if i < nm - 1 else None
        Fp[i] = lu @ f
        prevC, prevF = Cp[i], Fp[i]
    U = [None] * nm
    U[-1] = Fp[-1]
    for i in range(nm - 2, -1, -1):
        U[i] = Fp[i] - Cp[i] @ U[i + 1]
    X = np.zeros((ncol, ncol), complex)
    Xall = np.zeros((nm, ncol), complex)
    for i, mm in enumerate(ms):
        full = np.zeros((Nr + 1, ncol), complex)
        full[0] = bdry(mm)[0]
        full[I_] = U[i]
        Xall[i] = D1[0] @ full
        if abs(mm) <= M:
            X[M + mm] = Xall[i]
    ref_dtn.Xall = Xall
    return X, 0.0
