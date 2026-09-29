"""THE ARGUMENT PRINCIPLE: count Hopf eigenvalues WITHOUT an eigensolver, and WITHOUT converging sigma.

WHY THIS IS THE RIGHT OBJECT. Existence via the eps-parametrisation needs TRANSVERSALITY -- that a
conjugate pair CROSSES the imaginary axis -- not an accurate sigma. The number of eigenvalues of the
pencil A(lam) = J - lam B inside a contour Gamma is

    N(Gamma) = (1/2 pi i) oint_Gamma d/dlam log det A(lam) dlam  =  winding number of det A around Gamma,

AN INTEGER. An integer tolerates enormous relative error: a 30% error in the phase still returns the
exact count. That converts "compute sigma to three digits at R_n = 330" (which has cost five runs) into
"count phase wraps at R_n = 32", and the domain-truncation error only has to be small enough not to move
an integer -- which is exactly the kind of statement (C8-ff-K) and e^{-R_n/L} can bound rigorously.

det A(lam) is computed from a sparse LU (product of U's diagonal) in LOG form, so no overflow at any
size; only the PHASE is accumulated, unwrapped along the contour.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, steadyom, hopfom

def logdet(A):
    """(log|det A|, arg det A) from a sparse LU. Row/col permutations contribute a sign only."""
    lu = spla.splu(A.tocsc(), permc_spec='COLAMD', diag_pivot_thresh=0.1)
    d = lu.U.diagonal()
    ld = np.sum(np.log(np.abs(d)))
    ph = np.sum(np.angle(d))
    # permutation parity
    def parity(p):
        p = np.asarray(p).copy(); seen = np.zeros(len(p), bool); s = 0
        for i in range(len(p)):
            if seen[i]: continue
            j = i; c = 0
            while not seen[j]: seen[j] = True; j = p[j]; c += 1
            s += c - 1
        return s % 2
    s = (parity(lu.perm_r) + parity(lu.perm_c)) % 2
    if s: ph += np.pi
    return ld, ph

def count(a, psi, om, ctr, rad, npts=96, refine=True, maxpts=1024):
    """Winding number of det(J - lam B) on the circle ctr + rad e^{it}, WITH A RELIABILITY CRITERION.

    det(J - lam B) is a POLYNOMIAL in lam (B is singular; degree = rank B), so the winding number counts
    ZEROS ONLY and MUST BE A NON-NEGATIVE INTEGER. A negative or non-integer value is therefore PROOF OF
    UNDER-RESOLUTION, not a result -- some phase step exceeded pi and the unwrap took a wrong branch.
    (Measured: a radius-0.15 circle at npts = 64 returned -1.)
    THE CRITERION: if every step has |d arg| < pi/2 the unwrapping is unambiguous. Refine until that
    holds AND the value is a non-negative integer; return max|d arg| so the caller can check it. That is
    a VERIFIABLE SIDE CONDITION, which is what makes the count rigorous-isable.
    Returns (N, max|d arg|, npts used, certified?)."""
    r,T = a.r, a.T; R = r[:,None]
    U1=(steadyom.dth(psi,a)/R)*np.cos(T)-(-steadyom.dxi(psi,a.dxi)/R)*np.sin(T)
    U2=(steadyom.dth(psi,a)/R)*np.sin(T)+(-steadyom.dxi(psi,a.dxi)/R)*np.cos(T)
    Om0r=steadyom.dxi(om,a.dxi)/R; Om0t=steadyom.dth(om,a)
    a.lam_e=0.0; a.symbol()
    J = a.assemble(U1,U2,Om0r,Om0t).tocsc()
    B = hopfom.Bmat(a)
    while True:
        ts  = np.linspace(0, 2*np.pi, npts, endpoint=False)
        phs = np.array([logdet((J-(ctr+rad*np.exp(1j*t))*B).tocsc())[1] for t in ts])
        d   = np.diff(np.concatenate([phs, phs[:1]]))
        d   = (d + np.pi) % (2*np.pi) - np.pi          # principal step
        w   = d.sum()/(2*np.pi); mx = np.abs(d).max()
        ok  = (mx < np.pi/2) and (abs(w-round(w)) < 1e-6) and (round(w) >= 0)
        if ok or not refine or npts >= maxpts:
            return (int(round(w)) if ok else w), mx, npts, ok
        npts *= 2
