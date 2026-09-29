# same test for the gradient row: sup_{r>=R} W^2|grad G| / sup_{r=R} W^2|grad G| (float grid, evidence only)
import numpy as np
from scipy.special import k0e,k1e
a=12.5;R=25.0
def gradG(x1,x2,y1,y2):
    s=np.hypot(x1-y1,x2-y2); E=np.exp(a*(x1-y1)-a*s)
    g1=a*E*(k0e(a*s)-k1e(a*s)*(x1-y1)/s); g2=-a*E*k1e(a*s)*(x2-y2)/s
    return np.hypot(g1,g2)
def W2(x1,x2):
    r=np.hypot(x1,x2); return (1+r)*(1+r-x1)
th=np.linspace(-np.pi,np.pi,8001)
rs=R*np.exp(np.linspace(0,np.log(4000),600))
T,Rr=np.meshgrid(np.linspace(-np.pi/2,np.pi/2,2401),rs); X1,X2=Rr*np.cos(T),Rr*np.sin(T)
best=0
for rho in [0.5,5,15,24]:
  for phi in np.linspace(0,np.pi,7):
    y1,y2=rho*np.cos(phi),rho*np.sin(phi)
    c,s=R*np.cos(th),R*np.sin(th)
    tr=np.max(W2(c,s)*gradG(c,s,y1,y2)); ex=max(np.max(W2(X1,X2)*gradG(X1,X2,y1,y2)),tr)
    best=max(best,ex/tr)
print("max grad ratio",best)
