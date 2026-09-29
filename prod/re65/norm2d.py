"""||A_I^{-1}||_{inf->inf} on the REAL 2-D interior: annulus, cylinder exact, mode-coupled.
||B||_inf = ||B^T||_1, estimated by Hager-Higham on the LU-factored operator (exact matvecs)."""
import numpy as np, scipy.sparse.linalg as spla, interior2d as I2

def norm_inv(A):
    luT = spla.splu(A.T.tocsc()); lu = spla.splu(A.tocsc())
    op = spla.LinearOperator(A.shape, matvec=luT.solve, rmatvec=lu.solve, dtype=complex)
    return spla.onenormest(op)

print("  ||A_I^{-1}||_inf  on the 2-D interior.  Rn=8, Re=50")
print("   k    Nr    Nt     ||A^{-1}||_inf")
for k in (1,2,3):
    le = 1j*k*0.4
    vals = []
    for (Nr,Nt) in ((41,32),(81,64),(161,128)):
        A,_,_,_ = I2.assemble(Nr, Nt, 8.0, 2.0/50.0, le)
        v = norm_inv(A); vals.append(v)
        print("   %d  %5d %5d     %12.4f" % (k,Nr,Nt,v))
    print("        -> ratio(161/41) = %.3f" % (vals[-1]/vals[0]))

print()
print("  SENSITIVITY TO THE SURROGATE OUTER omega CONDITION (k=1, Nr=161, Nt=128):")
A0 = None
for q in (0.5, 1.0, 2.0, 4.0, 8.0):
    A,_,_,_ = I2.assemble(161,128,8.0,2.0/50.0,1j*0.4, outer_q=q)
    print("     outer_q = %5.2f   ||A^{-1}||_inf = %10.4f" % (q, norm_inv(A)))
