"""375: radial smoothness of the hybrid coefficient functions of exact Oseen far fields (k=0,1) on [60,300]: Chebyshev decay."""
import numpy as np, scipy.special as sp, hbasis as hb
nu=2/65; Om=0.4392314457; NT=4096; th=2*np.pi*np.arange(NT)/NT-np.pi; a,b=60.,300.
def exact(r,k):
    kap=np.sqrt(1+4j*nu*k*Om)/(2*nu); x=r*np.cos(th); y=r*np.sin(th); E=np.exp(x/(2*nu)-kap*r)
    return -kap*(y/r)*E*sp.kve(1,kap*r)+0.3*E*sp.kve(0,kap*r)
Nc=48; xc=np.cos(np.pi*(np.arange(Nc)+0.5)/Nc); rc=a+(b-a)*(xc+1)/2
for k,UC in ((0,1.0),(1,0.88),(1,1.0)):
    C=[]
    for r in rc:
        B=hb.basis_rderivs(r,th,8,30,0.8,nu)[0].T; c,*_=np.linalg.lstsq(B,exact(r,k),rcond=None)
        C.append(c*np.exp(1j*k*Om/UC*(r-a)))          # street phase removed
    C=np.array(C); ch=np.polynomial.chebyshev.chebfit(xc,C,Nc-1)    # (Nc, Nb)
    amp=np.abs(ch).max(1)/np.abs(ch).max()
    print(f"k={k} U_c={UC}: Chebyshev coeff decay (max over columns) at degree 4,8,12,16,24,32:", " ".join(f"{amp[d]:.0e}" for d in (4,8,12,16,24,32)))
