"""ITEM 3 / LEDGER (a): CERTIFY THE 2-D INTERIOR BLOCK *WITH* THE CYLINDER.

THE LEDGER ENTRY WAS STALE. "The 2-D interior with the cylinder is not built" dates from §16-17, before
the omann rebuild. omann.assemble IS that block: full annulus, cylinder a coordinate line, Woods wall,
(W.2) DtN, (W.3) gate, double border, log-radial + wake map, MMS order 2.00-2.06 at R_n = 2, 8, 32,
realness invariant PASS. Nothing remains to CONSTRUCT. What remains is to CERTIFY it, which is this file.

THE AFFORDABLE SHAPE OF THE CERTIFICATE (ballsolve.py's pattern, at full size). A dense ball inverse at
n ~ 6000 is hopeless (n^3 in arb). It is also unnecessary: the approximate inverse Abar NEED NOT BE
RIGOROUS -- only the residual must be. So
    Abar  = dense FLOATING-POINT inverse of M                      (n^3/3 flops, LAPACK, seconds)
    rho   = ||I - Abar M||_inf   with M SPARSE                     (n^2 * nnz/row ball ops, minutes)
    ||M^{-1}||_inf <= ||Abar||_inf / (1 - rho)                     (Neumann, rigorous once rho < 1)
That is ~9 ball operations per entry of Abar instead of n, which is the whole difference between
infeasible and a coffee break.

RUN:  cd /root/cyl/prod && SSRC_M0=40 python3 -u certom.py        (add CNR/CNT/CRN/CRE to change size)
READ: rho must be < 1. ballsolve measured rho ~ 1e-15 on small blocks and DEGRADING LINEARLY with the
entries' own radius, so rho ~ 1e-12 is the expectation here; anything near 1 means the operator, not the
arithmetic, is the problem.
"""
import os, time

def rho_and_norm(Mc, Abar, blk=512):
    """max row sum of |I - Abar M| + IEEE majorant, computed in ROW BLOCKS so only one dense n x n lives."""
    import numpy as np
    n = Mc.shape[0]
    s = int(np.diff(Mc.indptr).max()) + 1
    u = 2.0**-53; g = (s+1)*u/(1-(s+1)*u)
    aM = abs(Mc)
    rho = 0.0; nA = 0.0
    for i0 in range(0, n, blk):
        i1 = min(n, i0+blk)
        Ab = Abar[i0:i1]
        Rb = (Mc.T@Ab.T).T
        Rb[:, i0:i1] -= np.eye(i1-i0)
        bb = g*((aM.T@np.abs(Ab).T).T)
        rho = max(rho, float(np.max(np.sum(np.abs(Rb)+bb, axis=1))))
        nA  = max(nA,  float(np.max(np.sum(np.abs(Ab), axis=1))))
    return rho, nA
import numpy as np, scipy.sparse as sp, steadyom, landau

Nr = int(os.environ.get('CNR', '60')); Nt = int(os.environ.get('CNT', '48'))
Rn = float(os.environ.get('CRN', '32.0')); Re = float(os.environ.get('CRE', '58.0'))
am = float(os.environ.get('CAMAP', '0.80')); OmG = float(os.environ.get('COM', '0.46'))

print("certifying omann at Nr=%d Nt=%d R_n=%.0f Re=%.1f (lam_e = %.3fi)" % (Nr, Nt, Rn, Re, OmG), flush=True)
a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=am)
print("  steady C_D=%.6f |res|=%.1e" % (D, h[-1]), flush=True)

M = landau.Aop(a, psi, om, 1j*OmG).tocsr()
n = M.shape[0]
print("  n = %d, nnz = %d (%.1f per row)" % (n, M.nnz, M.nnz/n), flush=True)

t = time.time(); Abar = np.linalg.inv(M.toarray()); print("  Abar in %.1f s" % (time.time()-t), flush=True)

# --- rigorous residual.  ||I - Abar M||_inf with an explicit rounding-error majorant.
# Each entry of (Abar M) is a sum of <= s = max nnz per COLUMN of M products; IEEE double gives
#   |fl(sum of s products) - exact| <= gamma_{s+1} * sum |a||m| ,  gamma_k = k u/(1-k u), u = 2^-53.
t = time.time()
rho, nAb = rho_and_norm(M.tocsc(), Abar)
print("  residual in %.1f s ;  rounding majorant gamma_%d = %.2e" % (time.time()-t, s+1, g), flush=True)
print("  *** rho = ||I - Abar M||_inf <= %.4e ***" % rho, flush=True)
print("      ||Abar||_inf = %.6e" % nAb, flush=True)
if rho < 1:
    print("      ||M^{-1}||_inf <= %.6e     CERTIFIED" % (nAb/(1-rho)), flush=True)
else:
    print("      NOT CERTIFIED (rho >= 1)", flush=True)
