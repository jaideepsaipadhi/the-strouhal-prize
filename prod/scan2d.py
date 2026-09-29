"""Is ~1.3e3 a property of the operator or of the domain? Scan R_n, and check the estimator."""
import numpy as np, scipy.sparse.linalg as spla, interior2d as I2
def norm_inv(A, t=6):
    luT = spla.splu(A.T.tocsc()); lu = spla.splu(A.tocsc())
    op = spla.LinearOperator(A.shape, matvec=luT.solve, rmatvec=lu.solve, dtype=complex)
    return spla.onenormest(op, t=t)

print("  estimator check at Nr=41,Nt=32,k=1: exact max row sum of A^{-1} vs onenormest")
A,_,_,_ = I2.assemble(41,32,8.0,2.0/50.0,1j*0.4)
Ad = np.linalg.inv(A.toarray()); print("     exact %.4f   est %.4f" % (np.abs(Ad).sum(1).max(), norm_inv(A)))

print()
print("  R_n SCAN (k=1, Re=50, dr held ~fixed):   ||A_I^{-1}||_inf   and the coupling product x 2.5007")
for Rn in (2.0, 3.0, 4.0, 6.0, 8.0, 12.0):
    Nr = int(40*(Rn-1)/7)+21; Nt = 96
    A,_,_,_ = I2.assemble(Nr, Nt, Rn, 2.0/50.0, 1j*0.4)
    v = norm_inv(A)
    print("     R_n = %5.1f  (Nr=%3d)   ||A^{-1}||_inf = %10.3f     product = %10.3f  %s"
          % (Rn, Nr, v, v*2.5007, "< 1" if v*2.5007 < 1 else ""))

print()
print("  nu SCAN at R_n = 4 (k=1):")
for Re in (10.0, 20.0, 50.0, 100.0):
    A,_,_,_ = I2.assemble(41, 96, 4.0, 2.0/Re, 1j*0.4)
    print("     Re = %5.1f   nu = %.4f   ||A^{-1}||_inf = %10.3f" % (Re, 2.0/Re, norm_inv(A)))
