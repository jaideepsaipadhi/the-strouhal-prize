"""Frozen-scale check: on an element [r0,r1], hybrid columns use z with FIXED r_e (midpoint) -> pure theta functions -> a fixed
linear map onto Fourier modes (c = H a). Accuracy test: exact Oseen far fields (k=0,1) on the element, fit with tensor
(Chebyshev degree p in r) x (frozen hybrid columns), report max relative error over the element."""
import numpy as np, scipy.special as sp
from numpy.polynomial import chebyshev as C
import hbasis as hb
nu=2/65; Om=0.4392314457; NT=2048; th=2*np.pi*np.arange(NT)/NT-np.pi
def exact(r,k):
    kap=np.sqrt(1+4j*nu*k*Om)/(2*nu); x=r*np.cos(th); y=r*np.sin(th); E=np.exp(x/(2*nu)-kap*r)
    return -kap*(y/r)*E*sp.kve(1,kap*r)+0.3*E*sp.kve(0,kap*r)
for (r0,r1) in ((62,90),(90,130),(130,190),(190,300),(62,300)):
    re=np.sqrt(r0*r1); B=hb.basis_rderivs(re,th,8,70,0.7,nu)[0].T          # frozen columns (NT, Nb)
    Q,_=np.linalg.qr(B)
    for k,UC in ((0,1.0),(1,1.0)):
        p=14; xc=np.cos(np.pi*(np.arange(p+1)+0.5)/(p+1)); rr=r0+(r1-r0)*(xc+1)/2
        coef=[]; 
        for r in rr:
            f=exact(r,k)*np.exp(1j*k*Om/UC*(r-r0)); coef.append(Q.conj().T@f)     # angular projection (frozen), phase removed
        coef=np.array(coef); ch=C.chebfit(xc,coef,p)
        err=0; 
        for r in np.linspace(r0,r1,9):
            xx=2*(r-r0)/(r1-r0)-1; f=exact(r,k)*np.exp(1j*k*Om/UC*(r-r0)); g=Q@C.chebval(xx,ch)
            err=max(err,np.abs(f-g).max()/np.abs(f).max())
        print(f"element [{r0},{r1}] k={k}: frozen-scale rel err {err:.1e}")
