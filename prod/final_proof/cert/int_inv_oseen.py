# Weighted L1 masses of the Oseen resolvent kernel (lam+d1-nu*Lap)^-1, lam=ik*Om, float INDICATIVE.
import numpy as np, sys
from scipy.special import kve
nu=2/65; Om=float(sys.argv[1]) if len(sys.argv)>1 else 0.45
W2=lambda x,y: (1+np.hypot(x,y))*(1+np.hypot(x,y)-x)
def masses(k):
    kap=np.sqrt(1/(4*nu**2)+1j*k*Om/nu); ell=np.sqrt(nu/(k*Om))
    L=60/ (kap.real-1/(2*nu)) + 40*ell
    rho=np.concatenate([np.geomspace(1e-7,ell,300),np.geomspace(ell,L,3000)[1:]]); th=np.linspace(-np.pi,np.pi,4001)
    P,T=np.meshgrid(rho,th,indexing='ij'); X=P*np.cos(T); Y=P*np.sin(T)
    ex=np.exp(X/(2*nu)-kap.real*P)/(2*np.pi*nu)
    g=np.abs(kve(0,kap*P))*ex
    gx=np.abs(np.stack([kve(0,kap*P)/(2*nu)-kap*kve(1,kap*P)*np.cos(T), -kap*kve(1,kap*P)*np.sin(T)]))
    gg=np.sqrt((gx**2).sum(0))*ex
    dA=np.gradient(rho)[:,None]*(th[1]-th[0])*P
    w2=W2(X,Y); out={}
    for nm,wt in [("1",1),("W",np.sqrt(w2)),("W2",w2)]:
        out[nm]=(np.sum(g*wt*dA)*k*Om, np.sum(gg*wt*dA)*np.sqrt(nu*k*Om))
    return out
for k in [26,60,100,300,600]:
    o=masses(k); print(k, {a:(round(b[0],3),round(b[1],3)) for a,b in o.items()})
