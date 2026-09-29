# kca: float check of H(R)=2 int m*(s(R e1 - y)) w(y) dy (seconds). Not interval-certified.
import numpy as np
import numpy as np
k=12.5;A1=.7052;A2=25.56;R=100.
u=(-2*k*A1+np.sqrt(4*k*k*A1*A1+8*k*A2*A2))/(4*k*A2); ss=u*u
m=lambda s: np.exp(-k*s)*(A1+A2*np.sqrt(s)); ms=lambda s: np.where(s<ss,m(ss),m(s))
print('s*',ss,'m*',m(ss))
def H(n,mm):
    r=np.concatenate([np.linspace(0,1,n//8,endpoint=False),np.logspace(0,2,n)]); ps=np.linspace(-np.pi,np.pi,mm+1)[:-1]
    Rr,P=np.meshgrid(r,ps,indexing='ij'); y1=Rr*np.cos(P); y2=Rr*np.sin(P); z1=R-y1; s=np.hypot(z1,y2)-z1
    dA=Rr*np.gradient(r)[:,None]*(ps[1]-ps[0])
    return 2*(ms(s)*(1+Rr)**-1.5*(1+Rr-y1)**-.5*dA).sum()
for n,mm in [(750,3000),(1500,6000),(3000,12000)]: print(n,mm,H(n,mm))
