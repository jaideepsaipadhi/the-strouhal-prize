# 261 (C'): z-uniform bound on sup_U |K*(F 1_U)|, F=(1+s)^-q, near ball + Hoelder (scipy quad, IND)
import numpy as np
from scipy.integrate import quad
R0=200.0
def normp(q,p):  # ||F||_{L^p(U)}^p = 2 int_{R0}^inf r dr int_{phi0}^{pi} (1+r(1-cos phi))^{-qp} dphi
    a=q*p
    def inner(r):
        p0=np.arccos(R0/r); g=lambda ph:(1+r*(1-np.cos(ph)))**(-a)
        pts=[p0,min(p0+1/r,np.pi),min(p0+10/r,np.pi),max(np.pi/2,p0),np.pi]
        return sum(quad(g,pts[i],pts[i+1],limit=200)[0] for i in range(4) if pts[i+1]>pts[i])
    br=[R0,R0+1e-6,R0+1,R0+10,1e3,1e4,1e5,1e6,1e8]
    v=sum(quad(lambda r:r*inner(r),br[i],br[i+1],limit=200)[0] for i in range(len(br)-1))
    # tail r>1e8: inner <= int_0^pi (r(1-cos))^{-a} ... bound by 2 pi*(r)^{-a}*C; use crude: phi>=phi0 ~ pi/2 : (1+r(1-cos))>= r*(1-cos phi0)~r ; plus region near phi0 small: (1+s)>= 1+ r - R0 ... s>=r-R0 on U
    tail=2*np.pi*(1e8-R0)**(2-a)/(a-2)*1.01
    return 2*v+2*tail
import sys
for q in [float(v) for v in sys.argv[1:]] or [1.25,1.5,1.7]:
    best=None
    for p in [1.5,1.7,1.9,1.95,1.99]:
        if q*p<=2.05: continue
        n=normp(q,p)**(1/p); pp=p/(p-1)
        for rho in [0.25,0.5,1,2,4,8,16,32]:
            b=rho+n*(np.pi*pp/(pp-2))**(1/pp)*rho**(2/pp-1)/(2*np.pi)
            if best is None or b<best[0]: best=(b,p,rho,n)
    print('q=%.2f: sup_U|K*(F 1_U)| <= %.4f  (p=%.2f, rho=%g, ||F||_p=%.4f)'%(q,*best),flush=True)
