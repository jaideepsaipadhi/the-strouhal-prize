# exact-kernel (not |H|_op bound) value of W(x) sup_{|g|<=W^-2} |(H*g)(x)| on 1<=|y|<=R ; grid as a213/cuw.py
import numpy as np, sys
import numpy as np, sys
from scipy.special import k0e,k1e
nu=2/65; a=1/(2*nu); R=200.0
def Hmat(z1,z2):
    r=np.hypot(z1,z2); d=r-z1; ex=np.exp(-a*d)
    K0=k0e(a*r)*ex; K1=k1e(a*r)*ex          # e^{a z1} K_i(a r)
    c=1/(2*np.pi*nu)
    Phi=c*K0; P1=c*a*(K0-K1*z1/r); P2=-c*a*K1*z2/r
    E1=z1/(2*np.pi*r*r); E2=z2/(2*np.pi*r*r)
    p11=E1+nu*P1; p12=E2+nu*P2; p22=Phi-p11
    return -p12,-p22,p11,p12          # H11,H12,H21,H22
def W2(y1,y2):
    r=np.hypot(y1,y2); return (1+r)*(1+r-y1)
R=200.0
t=np.concatenate([[0],np.geomspace(1e-5,np.pi,700)])
ph=np.unique(np.concatenate([np.pi-t,np.pi+t,np.linspace(0,2*np.pi,1500)])); ph=ph[(ph>=0)&(ph<=2*np.pi)]; dph=np.gradient(ph)
def val(x1,x2,es):
    rho=np.concatenate([np.geomspace(1e-4,1,60),np.linspace(1,3*R,1500)[1:]]); drho=np.gradient(rho)
    P,RH=np.meshgrid(ph,rho); DP,DR=np.meshgrid(dph,drho)
    y1=x1+RH*np.cos(P); y2=x2+RH*np.sin(P); ry=np.hypot(y1,y2); m=(ry>=1)&(ry<=R)
    w=m/W2(y1,y2)*RH*DP*DR
    H11,H12,H21,H22=Hmat(x1-y1,x2-y2)
    Wx=np.sqrt(W2(x1,x2)); out=[]
    for e in es:
        c,s=np.cos(e),np.sin(e); out.append(Wx*np.sum(w*np.hypot(c*H11+s*H21,c*H12+s*H22)))
    return out
if __name__=='__main__':
    es=np.linspace(0,np.pi,13)
    for x in [(199.0,0.0),(170.0,0.0),(120.0,0.0)]:
        v=val(*x,es); print(x,'max over e %.3f at e=%.2f ; e1 %.3f e2 %.3f'%(max(v),es[int(np.argmax(v))],v[0],v[6]),flush=True)
