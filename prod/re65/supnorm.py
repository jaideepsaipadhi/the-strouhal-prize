"""THE NORM QUESTION, in the space the certificate actually uses.

The certificate closes in X = weighted sup, ||w||_X = sup W|w|, W = (1+lam r)^{1/2}(1+lam s)^{1/2}.
On the BOUNDED region I, W is bounded above and below, so L^inf_W(Omega_I) = L^inf(Omega_I) with an
explicit equivalence constant. So the whole interior question is  ||A_I^{-1}||_{inf -> inf}  =
max absolute ROW SUM of A^{-1}. That is the discrete L^inf -> L^inf solution-operator norm, and unlike
the l^2 number it should be N-STABLE, because the continuum Green's function is bounded in L^1.

PREDICTION for WHY the l^2 number drifted: in raw l^2 the N-2 interior rows (scaled 1/h^2) and the 2
interface rows (scaled 1/h) are weighted alike, whereas the discrete L^2 norms carry sqrt(h) on the
interior rows and 1 on the boundary rows. The mismatch is exactly h^{-1/2} ~ sqrt(N). Test: sup-norm
should be flat; l^2 should be sqrt(N). Both measured below on the SAME matrices."""
import numpy as np, interior as I

lam, Om = 12.5, 0.4
print("  ||A^{-1}||_{inf->inf} (max row sum of A^{-1})   vs   1/sigma_min (l^2)")
print("   k   xi_1      N=201     N=401     N=801    ratio(801/201)  |  l^2 ratio")
for k in (1,2,3):
    le = 1j*k*Om
    for xi1 in (0.0, 1.5, 5.0):
        ii, l2 = [], []
        for N in (201,401,801):
            xx = 1e-300 if xi1 == 0.0 else xi1
            A,_,_,_,_ = I.assemble(N, xx, lam, le)
            if xi1 == 0.0:      # border out the constant-streamfunction kernel (sixth closeout)
                n = 2*N
                e = np.zeros(n,complex); e[:N]=1.0
                B = np.zeros((n+1,n+1),complex); B[:n,:n]=A; B[:n,n]=e; B[n,:n]=e.conj()/N
                Ai = np.linalg.inv(B)
            else:
                Ai = np.linalg.inv(A)
            ii.append(np.abs(Ai).sum(1).max())
            l2.append(1.0/np.linalg.svd(A, compute_uv=False)[-1 if xi1 else -2])
        print("   %d  %4.1f   %8.3f  %8.3f  %8.3f     %6.3f      |  %6.3f"
              % (k, xi1, ii[0], ii[1], ii[2], ii[2]/ii[0], l2[2]/l2[0]))
