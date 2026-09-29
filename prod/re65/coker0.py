"""The COKERNEL at xi_1 = 0. Prediction: the left null vector is supported on the PSI rows and is the
discrete functional  w -> integral of om dx_2  (plus the two Neumann boundary rows), i.e. the
CROSS-SECTIONAL VORTICITY FLUX. Kernel = constant streamfunction; cokernel = vorticity flux. Conjugate
pair, one object."""
import numpy as np, interior as I
lam = 12.5
for k in (0,1,2):
    lam_e = 1j*k*0.4
    for N in (201,401):
        A,x,d,g,q = I.assemble(N,1e-300,lam,lam_e)
        U,s,Vh = np.linalg.svd(A)
        for j,(nm,idx) in enumerate((("sig_min",-1),("sig_2",-2))):
            u = U[:,2*N+idx].conj()
            up, uo = u[:N], u[N:]
            # is it supported on the psi rows?
            frac = np.linalg.norm(up)/np.linalg.norm(u)
            # on the psi rows, is it the constant vector (= discrete integration against om)?
            flat = np.linalg.norm(up[1:N-1]-up[1:N-1].mean())/max(np.linalg.norm(up[1:N-1]),1e-300)
            print("  k=%d N=%4d %-7s  s=%.3e   ||u_psi||/||u|| = %.3e   interior-psi non-flatness = %.3e"
                  % (k,N,nm,s[2*N+idx],frac,flat))
    print()
