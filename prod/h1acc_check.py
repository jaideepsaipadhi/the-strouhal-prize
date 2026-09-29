import numpy as np
from scipy.integrate import quad
nu,R,lam=0.04,3.0,1j*0.8  # lam=ik*Om
def fields(r,t,n):
    # phi=r^-n e^{int}; w=grad phi; p=-(lam phi + d_x phi)
    e=np.exp(1j*n*t); phi=r**-n*e
    wr=-n*r**(-n-1)*e; wt=1j*n*r**(-n-1)*e
    wx=wr*np.cos(t)-wt*np.sin(t); wy=wr*np.sin(t)+wt*np.cos(t)
    p=-(lam*phi+wx)
    dwr=(-n-1)/r*wr; dwt=(-n-1)/r*wt   # d_r of polar comps
    return wr,wt,p,dwr,dwt
for n in [1,2,3]:
    f=lambda t: np.real(-nu*(fields(R,t,n)[3]*np.conj(fields(R,t,n)[0])+fields(R,t,n)[4]*np.conj(fields(R,t,n)[1]))
        + fields(R,t,n)[2]*np.conj(fields(R,t,n)[0]) + 0.5*np.cos(t)*abs(fields(R,t,n)[0])**2+0.5*np.cos(t)*abs(fields(R,t,n)[1])**2)*R
    B=quad(f,0,2*np.pi,limit=200)[0]
    # nu||grad w||^2 exterior: |grad grad phi|^2 = 2 n^2 (n+1)^2 r^{-2n-4}
    G=nu*2*np.pi*quad(lambda r:4*n**2*(n+1)**2*r**(-2*n-4)*r,R,np.inf)[0]
    print(n,B,G)
