"""THE OBJECT, closed. Three claims, tested.

(K1) At xi_1 = 0 the UNGAUGED interior block has a kernel of dimension EXACTLY 1, and the kernel
     vector is (psi, om) = (const, 0) -- to discretisation accuracy, INDEPENDENT of lam_e.
(K2) The right conditioning number is sigma_2(A)^{-1} (the inverse restricted to the complement of
     the kernel), NOT the point-pinned ||A^{-1}||. The pinned 33.6 is an artefact of the pin.
(K3) With sigma_2^{-1} the interface coupling criterion sigma_2^{-1} * |gam|^{-1} at xi_1 = 0 is
     compared against 1.
"""
import numpy as np, interior as I

lam = 12.5
print("  k   lam_e        s_{2N-1}     s_{2N}(=0?)   dim ker   ||om_ker||/||v||  ||psi_ker - mean||/||psi_ker||")
for k in (0,1,2,3):
    lam_e = 1j*k*0.4
    N = 401
    A,x,d,g,q = I.assemble(N,0.0,lam,lam_e)
    A[I_P0:=0,:] = 0.0  # placeholder removed below
    # rebuild WITHOUT the gauge fix
    A,x,d,g,q = I.assemble(N,1e-300,lam,lam_e)   # q=|xi1|~0 but != 0 so the gauge branch is skipped
    U,s,Vh = np.linalg.svd(A)
    v = Vh[-1].conj()
    ps, om = v[:N], v[N:]
    print("  %d  %-11s  %.4e   %.4e    %d        %.2e            %.2e"
          % (k, np.round(lam_e,3), s[-2], s[-1], int((s< s[-2]*1e-6).sum()),
             np.linalg.norm(om)/np.linalg.norm(v),
             np.linalg.norm(ps-ps.mean())/np.linalg.norm(ps)))

print()
print("  sigma_2^{-1} (the CORRECT interior norm at xi_1=0) vs the pinned ||A^{-1}||:")
for k in (1,2,3):
    lam_e = 1j*k*0.4
    for N in (201,401,801):
        A,_,_,g,_ = I.assemble(N,1e-300,lam,lam_e)
        s = np.linalg.svd(A, compute_uv=False)
        Ag,_,_,gg,_ = I.assemble(N,0.0,lam,lam_e)   # pinned
        pin = 1.0/np.linalg.svd(Ag, compute_uv=False)[-1]
        print("   k=%d N=%4d  sigma_2^{-1} = %8.4f   pinned ||A^{-1}|| = %8.4f   |gam|^{-1} = %.4f"
              "   product(sigma_2) = %7.4f   product(pinned) = %7.4f"
              % (k,N,1/s[-2],pin,1/abs(gg),(1/s[-2])/abs(gg),pin/abs(gg)))
