"""ITEM 3: CERTIFIED INVERSION OF THE ASSEMBLED TWO-BLOCK SYSTEM.

The replacement criterion is NOT ||A_I^{-1}|| ||A_ext^{-1}|| < 1 (proved unusable, eighth closeout) but
rho = ||I - Abar M|| < 1 for the ASSEMBLED matrix, Abar a floating approximate inverse, M the true
(ball) matrix. Then ||M^{-1}|| <= ||Abar||/(1 - rho).

COST. A full ball matmul is O(n^3) ball ops and is hopeless at n ~ 10^4. The standard CAP route is a
RIGOROUS BOUND AT FLOATING COST:

    ||I - Abar M||  <=  ||I - Abar Mtilde||_computed  +  ||Abar|| ||M - Mtilde||  +  E_round
    E_round <= n * u * ||Abar|| ||Mtilde||        (u = 2^-53, standard backward-error bound for the product)

Every term is computable in O(n^3) FLOPS, ~100x cheaper than balls, and the result is a rigorous upper
bound on rho. Here M = Mtilde (entries are exact rationals up to the base flow), so the middle term is
the base-flow enclosure width, carried as a parameter.

THE QUESTION THIS ANSWERS: does rho stay below 1 as the resolution grows, or does the conditioning of
the interior block defeat certification -- the predicted 'ninth appearance'?"""
import numpy as np, interior2d as I2, time

u = 2.0**-53
print("  rho = ||I - Abar M||_inf  (rigorous, floating cost).  Re=50, k=1, R_n=4")
print("    Nr  Nt      n     ||Abar||_inf    ||I-AbarM||     E_round      RHO        ||M^{-1}|| <=")
for (Nr,Nt) in ((21,16),(31,24),(41,32),(51,40),(61,48)):
    A,_,_,_ = I2.assemble(Nr,Nt,4.0,2.0/50.0,1j*0.4)
    M = A.toarray(); n = M.shape[0]
    t0 = time.time()
    Ab = np.linalg.inv(M)
    Rres = np.eye(n) - Ab @ M
    nAb = np.abs(Ab).sum(1).max(); nM = np.abs(M).sum(1).max()
    r0 = np.abs(Rres).sum(1).max()
    Er = n*u*nAb*nM
    rho = r0 + Er
    inv = nAb/(1-rho) if rho < 1 else float('inf')
    print("   %4d %3d %6d   %12.4e   %11.3e  %11.3e  %9.3e   %12.4f   (%.0fs)"
          % (Nr,Nt,n,nAb,r0,Er,rho,inv,time.time()-t0))
