"""Ruiz equilibration: find diagonal R, C with R A C having rows and columns of unit inf-norm.
The production D0 carries e^{2 xi} on PDE rows (a range of R_n^2) while BC/matching rows are O(1), giving
kappa ~ 1e7. That is harmless for a preconditioner's *action* but fatal for (a) matrix-free spectra through D0^{-1}
and (b) interval-arithmetic enclosure width. Equilibrate once, use everywhere."""
import numpy as np, scipy.sparse as sp

def ruiz(A, iters=20, tol=1e-3):
    A = A.tocsr().copy(); n, m = A.shape
    r = np.ones(n); c = np.ones(m)
    for _ in range(iters):
        rn = np.sqrt(np.maximum(abs(A).max(axis=1).toarray().ravel(), 1e-300))
        cn = np.sqrt(np.maximum(abs(A).max(axis=0).toarray().ravel(), 1e-300))
        Dr = sp.diags(1.0/rn); Dc = sp.diags(1.0/cn)
        A = (Dr @ A @ Dc).tocsr(); r /= rn; c /= cn
        if max(abs(rn-1).max(), abs(cn-1).max()) < tol: break
    return A, r, c
