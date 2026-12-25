"""907: |grad v|_2 <= c2 |f|_{6/5} for the whole-plane Oseen system (d1 - nu lap)v + grad p = f, sharper than 901.
 nu|grad v|_2^2 = <f,v> = <f, M*f>, M = (E(x)+E(-x))/2.  Riesz rearrangement + Lieb's sharp HLS (n=2, lambda=2/3, p=6/5: constant 1.5 pi^{1/3}) give  <f,M*f> <= 1.5 kap |f|^2_{6/5},  kap = sup_t t^{1/3} |M|_op^*(t).
 E11 = G - nu d1G - x/(2pi r^2), E12 = -nu d2G - y/(2pi r^2), E22 = nu d1G + x/(2pi r^2),  G = e^{x/2nu}K0(r/2nu)/(2pi nu)."""
import numpy as np
from scipy.special import kve
nu=.04
def E(x,y):
    r=np.hypot(x,y);k=1/(2*nu);ex=np.exp(k*(x-r));G=ex*kve(0,k*r)/(2*np.pi*nu);K1=ex*kve(1,k*r)/(2*np.pi*nu);G1=k*(G-K1*x/r);G2=-k*K1*y/r
    return G-nu*G1-x/(2*np.pi*r*r),-nu*G2-y/(2*np.pi*r*r),nu*G1+x/(2*np.pi*r*r)
r=np.exp(np.linspace(np.log(1e-5),np.log(1e7),3601));th=np.concatenate([[0],np.exp(np.linspace(np.log(1e-6),np.log(np.pi/2),900))]);R,T=np.meshgrid(r,th,indexing='ij');x,y=R*np.cos(T),R*np.sin(T)
a=E(x,y);b=E(-x,-y);m11,m12,m22=[.5*(p+q) for p,q in zip(a,b)];op=np.abs(m11+m22)/2+np.hypot((m11-m22)/2,m12);dA=4*(R**2*np.gradient(np.log(r))[:,None]*np.gradient(th)[None])
i=np.argsort(-op.ravel());v=op.ravel()[i];t=np.cumsum(dA.ravel()[i]);q=t**(1/3)*v;j=(v>1e-3)&(v<1e2);kap=q[j].max();print('kappa = %.4f (at |M|=%.2e); c2 = sqrt(1.5 kappa/nu) = %.2f ; 901 value 13.76'%(kap,v[j][q[j].argmax()],np.sqrt(1.5*kap/nu)))
op1=np.abs(a[0]+a[2])/2+np.hypot((a[0]-a[2])/2,a[1]);op2=np.abs(b[0]+b[2])/2+np.hypot((b[0]-b[2])/2,b[1]);o=np.r_[op1.ravel(),op2.ravel()];dd=np.r_[dA.ravel(),dA.ravel()]/2;i=np.argsort(-o);v=o[i];q=np.cumsum(dd[i])**(1/3)*v;j=(v>1e-3)&(v<1e2);print('kappa(E) = %.4f ; c6 = 1.5 kappa = %.2f ; 901 value 2.47'%(q[j].max(),1.5*q[j].max()))
