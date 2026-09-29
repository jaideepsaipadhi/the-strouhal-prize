"""IS ||A_I^{-1}|| LARGE BECAUSE OF A NEAR-SINGULAR DIRECTION? At onset the interior block CONTAINS the
Hopf mode, so dist(i Om, spec A_I) ~ 0 and ||A_I^{-1}|| ~ 1/dist BY CONSTRUCTION. Test: border out the
smallest singular direction (exactly as the sixth closeout did at xi_1 = 0) and see whether the norm
collapses to O(1). If it does, the Neumann form of the Schur criterion is asking the problem not to be
at onset, and the repair is the bordered/complement form -- which the eps-architecture already supplies."""
import numpy as np, scipy.sparse.linalg as spla, interior2d as I2

for (Nr,Nt,Rn) in ((30,24,4.0),(38,24,6.0)):
    A,_,_,_ = I2.assemble(Nr,Nt,Rn,2.0/50.0,1j*0.4)
    Ad = A.toarray(); n = Ad.shape[0]
    U,s,Vh = np.linalg.svd(Ad)
    full = np.abs(np.linalg.inv(Ad)).sum(1).max()
    # border out the smallest RIGHT singular direction, and its left partner
    e = Vh[-1].conj(); b = U[:,-1]
    B = np.zeros((n+1,n+1), complex); B[:n,:n]=Ad; B[:n,n]=b; B[n,:n]=e.conj()
    bor = np.abs(np.linalg.inv(B)).sum(1).max()
    print("  R_n=%4.1f  Nr=%3d   s_min = %.3e  s_2 = %.3e  ratio %.1f" % (Rn,Nr,s[-1],s[-2],s[-2]/s[-1]))
    print("            ||A^{-1}||_inf        = %10.3f" % full)
    print("            ||Abordered^{-1}||_inf = %10.3f     product x 2.5007 = %8.3f  %s"
          % (bor, bor*2.5007, "< 1" if bor*2.5007 < 1 else "NOT < 1"))
