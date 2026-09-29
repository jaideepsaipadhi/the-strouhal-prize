"""BALL-ARITHMETIC PRIMITIVES for the interior block (Piece 3).

The certificate needs, RIGOROUSLY:
    rho = ||I - Abar M||_inf < 1        =>        ||M^{-1}|| <= ||Abar||/(1 - rho).
Abar is an ORDINARY floating-point approximate inverse (it need not be rigorous, and is not enclosed);
everything after it is done in arb ball arithmetic via python-flint, so the result is a theorem about M.
"""
import numpy as np
from flint import arb_mat, arb

def to_ball(A, rad=0.0):
    m, n = A.shape
    M = arb_mat(m, n)
    for i in range(m):
        for j in range(n):
            M[i, j] = arb(float(A[i, j]), rad) if rad else arb(float(A[i, j]))
    return M

def inf_norm_ball(M):
    """rigorous upper bound on the max row-sum norm of a ball matrix"""
    m, n = M.nrows(), M.ncols()
    best = arb(0)
    for i in range(m):
        s = arb(0)
        for j in range(n):
            s = s + abs(M[i, j])
        if s.mid() > best.mid(): best = s
    return best

def certified_inverse_norm(Anp, rad=0.0):
    n = Anp.shape[0]
    Abar = np.linalg.inv(Anp)                 # floating point, not rigorous -- allowed
    A = to_ball(Anp, rad); B = to_ball(Abar)
    R = arb_mat(n, n)
    BA = B*A
    for i in range(n):
        for j in range(n):
            R[i, j] = (arb(1) if i == j else arb(0)) - BA[i, j]
    rho = inf_norm_ball(R); nB = inf_norm_ball(B)
    return rho, nB

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    print("demo: certified ||M^{-1}||_inf from a floating-point approximate inverse")
    for n in (10, 40, 80):
        A = rng.standard_normal((n, n)) + n*np.eye(n)      # well conditioned
        rho, nB = certified_inverse_norm(A)
        r = float(rho.upper()); b = float(nB.upper())
        print("  n=%3d  rho = ||I - Abar M|| <= %.3e   %s   ||M^{-1}|| <= %.4f"
              % (n, r, "OK (<1)" if r < 1 else "FAIL", b/(1-r) if r < 1 else float('inf')))
    # and with the matrix itself only known to within a radius (the realistic case: M has
    # entries that are themselves enclosures of integrals)
    A = rng.standard_normal((40, 40)) + 40*np.eye(40)
    for rad in (1e-12, 1e-8, 1e-5):
        rho, nB = certified_inverse_norm(A, rad)
        r = float(rho.upper()); b = float(nB.upper())
        print("  n= 40 entry radius %.0e : rho <= %.3e  ||M^{-1}|| <= %.4f" % (rad, r, b/(1-r)))
