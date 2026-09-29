"""THE DOUBLE BORDER. ker A = span{e}, e = (psi,om) = (1,0) [the constant streamfunction].
coker A = span{m}, m = the psi-row sum, i.e. the functional  w -> [d_2 psi] + int om dx_2 = int om dx_2
[the cross-sectional vorticity flux]. They are a CONJUGATE PAIR.

Bordered system, one extra unknown alpha (the drag/flux scalar) and one extra equation:

     [ A   b ] [ w ]   [ g ]          b = the momentum loading   (must have m* b != 0)
     [ l*  0 ] [ a ] = [ c ]          l = psi on the body        (must have l* e != 0)

Nonsingular <=> l*e != 0 AND m*b != 0. Test: sigma_min of the bordered matrix, and its N-STABILITY.
The UNBORDERED sigma_2^{-1} grows like sqrt(N) (the discrete cokernel); if the border is the right one,
sigma_min(bordered)^{-1} must be N-STABLE."""
import numpy as np, interior as I
lam = 12.5
print("  k     N    unbordered sig_2^-1   BORDERED sig_min^-1    l*e      m*b")
for k in (1,2,3):
    lam_e = 1j*k*0.4
    for N in (201,401,801):
        A,x,d,g,q = I.assemble(N,1e-300,lam,lam_e)
        n = 2*N
        # kernel e and cokernel m, taken EXACTLY as the mathematics gives them (not from the SVD)
        e = np.zeros(n, complex); e[:N] = 1.0/np.sqrt(N)
        m = np.zeros(n, complex); m[:N] = 1.0/np.sqrt(N)          # psi-row sum
        b = np.zeros(n, complex); b[:N] = 1.0/np.sqrt(N)          # drag loads the momentum balance
        l = np.zeros(n, complex); l[:N] = 1.0/np.sqrt(N)          # mean of psi (= psi on the body)
        B = np.zeros((n+1,n+1), complex)
        B[:n,:n] = A; B[:n,n] = b; B[n,:n] = l.conj()
        s2 = np.linalg.svd(A, compute_uv=False)[-2]
        sb = np.linalg.svd(B, compute_uv=False)[-1]
        print("  k=%d %5d   %12.4f        %12.4f      %.4f   %.3e"
              % (k,N,1/s2,1/sb, abs(l.conj()@e), abs(m.conj()@(A.conj().T@A@b)*0 + m.conj()@b)))
    print()
