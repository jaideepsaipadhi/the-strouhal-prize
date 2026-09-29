# lower-bound evidence for the true trace->exterior constant (k=0, sup-W norms)
# fields: G_y(x)=e^{a(x1-y1)}K0(a|x-y|), sources |y|<R. ratio = sup_{r>=R} W|G| / sup_{r=R} W|G| (grid; float)
import numpy as np
from scipy.special import k0e
a=12.5;R=25.0
def G(x1,x2,y1,y2):
    s=np.hypot(x1-y1,x2-y2); return np.exp(a*(x1-y1)-a*s)*k0e(a*s)
def W(x1,x2):
    r=np.hypot(x1,x2); return np.sqrt((1+r)*(1+r-x1))
th=np.linspace(-np.pi,np.pi,4001)
rs=R*np.exp(np.linspace(0,np.log(4000),600))
best=0
for rho in [0.5,5,15,24]:
  for phi in np.linspace(0,np.pi,7):
    y1,y2=rho*np.cos(phi),rho*np.sin(phi)
    tr=np.max(W(R*np.cos(th),R*np.sin(th))*G(R*np.cos(th),R*np.sin(th),y1,y2))
    T,Rr=np.meshgrid(np.linspace(-np.pi/2,np.pi/2,1201),rs)
    X1,X2=Rr*np.cos(T),Rr*np.sin(T)
    ex=max(np.max(W(X1,X2)*G(X1,X2,y1,y2)),tr)
    best=max(best,ex/tr); print(rho,round(phi,2),round(ex/tr,4))
print("max ratio",best)
