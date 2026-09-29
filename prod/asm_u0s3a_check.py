# Sanity check (ESTIMATE only, crude quadrature) of the paired dE kernel bound:
# (1+|x|)^{1/2} * (1/pi) * int_{y2>0} x2/(|x-y||xbar-y|) W(y)^{-2} dy  vs proved 24.32*sqrt(1+1/R)
import numpy as np
def F(x1,x2,n=1500):
    L=np.hypot(x1,x2); out=0.0
    # log-polar grid centred at origin, rho in [1e-2, 1e3 L], theta in (0,pi)
    u=np.linspace(np.log(1e-2),np.log(1e3*L),n); th=(np.arange(n)+0.5)*np.pi/n
    U,T=np.meshgrid(u,th); r=np.exp(U); y1=r*np.cos(T); y2=r*np.sin(T)
    d1=np.hypot(x1-y1,x2-y2); d2=np.hypot(x1-y1,x2+y2)
    w=1/((1+r)*(1+r-y1)); f=x2/(d1*d2)*w*r*r
    return np.sqrt(1+L)*f.sum()*(u[1]-u[0])*(np.pi/n)/np.pi
for L in [50,200,1000]:
    for ang in [0.02,0.1,0.5,1.57,2.6,3.1]:
        print(L,ang,round(F(L*np.cos(ang),L*np.sin(ang)),3))
