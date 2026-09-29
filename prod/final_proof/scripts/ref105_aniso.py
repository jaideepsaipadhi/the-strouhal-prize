import numpy as np
from scipy.special import k0e,k1e
nu=2/65;a=1/(2*nu);F=1.362
def gG(z1,z2):
    r=np.maximum(np.hypot(z1,z2),1e-9);ex=np.exp(a*(z1-r))
    K0,K1=k0e(a*r),k1e(a*r);c=ex/(2*np.pi*nu)
    return np.abs(a*K0-a*K1*z1/r)*c,np.abs(a*K1*z2/r)*c
W=lambda x1,x2:np.sqrt((1+np.hypot(x1,x2))*(1+np.hypot(x1,x2)-x1))
vb=lambda y1,y2:F/np.sqrt(4*np.pi*nu*y1)*np.exp(-y2**2/(4*nu*y1))
R1=100.
for X in (400.,1600.,6400.):
    y1=np.concatenate([np.linspace(R1,X-3,1500),np.linspace(X-3,X+3,3000)[1:]])
    t1=t2=t2a=0
    for i in range(len(y1)-1):
        ym=.5*(y1[i]+y1[i+1]);h=y1[i+1]-y1[i];w=8*np.sqrt(nu*ym);y2=np.linspace(-w,w,301)
        g1,g2=gG(X-ym,-y2);base=vb(ym,y2)/W(ym+0*y2,y2)
        t1+=h*np.trapezoid(g1*base,y2);t2+=h*np.trapezoid(g2*base,y2)
        t2a+=h*np.trapezoid(g2*base*np.sqrt(nu/ym),y2)
    Wx=W(X,0.)
    print(f"X={X:.0f}: d1-part {Wx*t1:.3f}  d2-part {Wx*t2:.3f}  d2 with u2~sqrt(nu/x)u1: {Wx*t2a:.3f}")
