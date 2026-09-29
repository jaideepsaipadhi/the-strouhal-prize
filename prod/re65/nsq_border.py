"""nsq_border: Re-FIXED SQUARE border of nspec_ROUTEB.md sec.0/1 (item square-border, prefix nsq).

Unknowns  Y = (U, D, Om), U = (psi_k, om_k)_{k=0..K}  [storage: orbit.fields layout without the Re slot]
Rows      F_sq(Y) = (F_U(U,Om; Re fixed), g_D(U) - D, p(U)),   p(U) = Im <phi, om_1> = Im sum_j conj(phi_j) om_1(z_j)
The old complex amplitude row <phi,om_1> = eps (2 real rows vs unknowns Om, Re) is replaced by ONE real
phase row, and Re leaves the unknown list. F_U and the D-row are taken verbatim from orbit.resid (not edited).
Real count (nsq_NOTE.md): unknowns 2n + 4nK + 2 = rows 2n + 4nK + 2.

USAGE (quick residual check, a few seconds, no Newton):  python3 nsq_border.py [orbit.npy] [phi.npy] [K]
"""
import sys, numpy as np, omann, orbit

RE_FIXED = 50.0

def make_op(Nr=64, Nt=32, Rn=100.0, Re=RE_FIXED, amap=0.75):
    """same constructor steadyom.solve uses (omann.Ann with wake map amap, fix=True); no solve."""
    return omann.Ann(Nr, Nt, Rn, 2.0/Re, 0.0, a=amap, fix=True)

def from_old(Xold):
    """old corb/orbit vector [...blocks, D, Om, Re] -> square unknown Y = [...blocks, D, Om], plus old Re."""
    return Xold[:-1].copy(), Xold[-1].real

def resid_sq(a, Y, phi, K, Re=RE_FIXED):
    """F_sq(Y). Returns complex array: F_U blocks (k=0..K), then [g_D - D], then [p] (real)."""
    orbit.K = K
    X = np.concatenate([Y, [Re]])
    F = orbit.resid(a, X, 0.0, phi)            # last two entries = old amp row; eps is irrelevant to the rest
    p = np.imag(np.vdot(phi, Y[2*a.n*1 + a.n:2*a.n*2]))   # Im sum conj(phi_j) om_1(z_j)
    return np.concatenate([F[:-2], [p]])

def real_counts(n, K):
    """(#real unknowns, #real rows) under v_{-k}=conj(v_k), real k=0 block (corb.realstep convention)."""
    unk = 2*n + 4*n*K + 2            # psi0,om0 real; psi_k,om_k complex k>=1; D, Om
    rows = 2*n + 4*n*K + 1 + 1       # F_U k=0 real, k>=1 complex; D-row; phase row
    return unk, rows

if __name__ == "__main__":
    fo = sys.argv[1] if len(sys.argv) > 1 else "orbit_Re50_64x32_R100_K3.npy"
    fp = sys.argv[2] if len(sys.argv) > 2 else "orbit_Re50_phi_64x32_R100.npy"
    K = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    Xold = np.load(fo); phi = np.load(fp)
    a = make_op(); n = a.n
    assert len(Xold) == 2*n*(K+1) + 3, "layout mismatch"
    Y, Re_old = from_old(Xold)
    F = resid_sq(a, Y, phi, K, Re=Re_old)
    u, r = real_counts(n, K)
    print("n=%d K=%d  real unknowns=%d  real rows=%d  square=%s" % (n, K, u, r, u == r))
    print("Re_old=%.10f  D=%.6f  Om=%.8f  St=%.6f" % (Re_old, Y[-2].real, Y[-1].real, Y[-1].real/np.pi))
    print("Im of k=0 rows (must be ~0): %.2e" % np.abs(F[:2*n].imag).max())
    for k in range(K+1):
        print("  k=%d  |F_psi|=%.2e  |F_om|=%.2e" % (k, np.abs(F[2*n*k:2*n*k+n]).max(), np.abs(F[2*n*k+n:2*n*(k+1)]).max()))
    print("  D-row=%.2e  phase p=%.2e  (old eps=Re<phi,om1>=%.6f)" % (abs(F[-2]), abs(F[-1]),
          np.vdot(phi, Y[3*n:4*n]).real))
    F50 = resid_sq(a, Y, phi, K, Re=RE_FIXED)
    print("max|F_sq| at Re_old=%.2e ; at Re=50 exactly=%.2e" % (np.abs(F).max(), np.abs(F50).max()))
