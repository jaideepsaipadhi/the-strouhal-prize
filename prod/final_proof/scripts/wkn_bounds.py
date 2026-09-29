# 111 analytic constants (float, IND): parabolic energy lemma for L_ref, and perturbation budget
import numpy as np
nu=2/65; F=1.36; A=F/np.sqrt(4*np.pi*nu); Om=0.436271
for R1 in [30,100,300,1000]:
    umin=1-A/np.sqrt(R1); G=A/(2*umin*np.sqrt(R1)); CL=np.exp(G)/umin
    ph=lambda k: k*Om*A/np.sqrt(R1)/umin/(nu*(k*Om)**2)   # deficit phase over Oseen decay length (106 proxy)
    b21=A*np.exp(-0.5)/np.sqrt(2)/np.sqrt(nu)             # sup_eta eta e^{-eta^2}=e^{-1/2}/sqrt2 ; d2u1 <= b21/x
    u2L2=np.sqrt(F**2/(16*np.pi**2*R1))                  # (int sup|ubar2_pot|^2 dx)^{1/2}
    print(f"R1={R1:5d} umin={umin:.3f} Gronwall G={G:.3f} C_ref={CL:.3f} | phase proxy k=1:{ph(1):.1f} | "
          f"d2u1<= {b21:.2f}/x (int R1..X = {b21:.2f} ln(X/R1)) | ||ubar2||_L2x Linf_y ~ {u2L2:.3f}, x sqrt(C_ref/nu) = {u2L2*np.sqrt(CL/nu):.3f}")
