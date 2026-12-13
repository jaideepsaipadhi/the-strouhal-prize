"""869: transposes for the reduced-basis 𝒜 pieces (real packed inner product).
JredT(R, x, w) = red(J^T full(w)) via gal jt.jacT ; pcT(R, hv) = adjoint of R.pc_apply."""
import os, sys, numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gal'))
import gal_core as gc, gal_fourier as gf, gal_jac as GJ

def _bandH(bd, b):                                    # (A_PP)^{-H} b with the RCM-permuted band LU
    from scipy.linalg import lapack
    trs = lapack.cgbtrs if bd._dt == np.complex64 else lapack.zgbtrs
    rhs = np.zeros(len(b), complex); 
    # forward: x = P^T ( LU \ b[p] ) ; adjoint: x = ( LU^{-H} b[ip] )[p^-1] mapping
    x, info = trs(bd.lu, bd.kl, bd.ku, np.asarray(b)[bd.p].astype(bd._dt), bd.piv, trans=2)
    out = np.empty(len(b), complex); out[bd.p] = x
    return out

def _band_fwd_check(bd, b):
    return bd.solve(b)

def _borderH(l2, b):                                  # (A_border)^{-H}
    b = np.asarray(b, complex); bP, bS = b[l2.P], b[l2.S]
    y = _bandH(l2.band, bP)
    if l2.nS:
        Aps = np.asarray(l2.Aps, complex); Asp = l2.Asp
        xS = sla.lu_solve(l2.sc, bS - Aps.conj().T @ y, trans=2)
        xP = _bandH(l2.band, bP - (Asp.conj().T @ xS))
    else:
        xS, xP = bS[:0], y
    x = np.empty_like(b); x[l2.P] = xP; x[l2.S] = xS; return x

def _blockH(R, k, z):                                 # M_k^{-H} z for the split (exact Schur) block
    lu1, lu2, A21, A12, schur = R.split[k]
    b1, b2 = z[R.ii], z[R.oo]
    f1 = lambda r: lu1.solve(np.asarray(r).astype(lu1.L.dtype), trans='H').astype(complex)
    x1 = f1(b1); x2 = _borderH(lu2, b2 - A12.conj().T @ x1); x1 = f1(b1 - A21.conj().T @ x2)
    xs = np.empty_like(z); xs[R.ii] = x1; xs[R.oo] = x2; return xs

def pcT(R, hv):
    K, M, n = R.K, R.M, R.n; nm = 2*M + 1
    X = np.zeros((R.nS, R.n))                          # adjoint of _proj: X = Q hv
    for Qk, J, I in R.groups: X[:, J] = Qk @ hv[I]
    mu = GJ.pack_adjoint(gf.unpack(np.ones((R.nS, R.n)), K, M, -1), -1).reshape(R.nS, R.n)
    G = gf.unpack(X/mu, K, M, -1)                      # pack^T
    G = gf.P_S(gf.make_real(G), -1)
    for k in range(1, K+1): G[K+k] += np.conj(G[K-k][::-1]); G[K-k] = 0
    Cb = np.zeros_like(G)
    for k in range(K+1):
        if R.lu[k] is None and R.split[k] is None: continue
        xb = R.Wm.conj().T @ G[K+k].reshape(nm*n)
        zb = _blockH(R, k, xb) if R.lu[k] is None else R.lu[k].solve(xb, trans='H')
        Cb[K+k] = (R.Wm @ zb).reshape(nm, n)
    zl = R.C.zone
    xf = np.empty(len(R.full(np.zeros(R.N))))
    xf[:-1] = GJ.pack_adjoint(Cb, -1)[zl._rowmask] if zl is not None else GJ.pack_adjoint(Cb, -1).ravel()
    xf[-1] = hv[-1]
    return R.red(xf)

def JredT(R, x, w, S):
    import jt
    return R.red(jt.jacT(x, R.full(w), S))
