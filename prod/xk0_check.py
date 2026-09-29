# xk0 check: M^s identity (h=theta, upstream cut) and drag invariant I2=-f1, on exact Oseenlet omega=-f1 d2 G0, f1=1
import numpy as np
from scipy.special import kve,k1,k1e
from scipy.integrate import quad,dblquad
nu=0.1; lam=1/(2*nu); R=1.0; rho=4.0
A=lam/(2*np.pi*nu)
def om(r,t): return A*np.sin(t)*np.exp(lam*r*(np.cos(t)-1))*k1e(lam*r)
def dom(r,t): # d_r omega
    z=lam*r; K1p=-(kve(0,z)+kve(2,z))/2
    return A*np.sin(t)*np.exp(lam*r*(np.cos(t)-1))*(lam*np.cos(t)*k1e(z)+lam*K1p)
def q(r,t): return nu*dom(r,t)-np.cos(t)*om(r,t)
Ms=dblquad(lambda t,r: om(r,t)*np.sin(t),R,rho,-np.pi,np.pi,epsabs=1e-12)[0]   # int om s/r dA
J=lambda r: r*quad(lambda t: t*q(r,t),-np.pi,np.pi,limit=400,epsabs=1e-13)[0]
C=-2*np.pi*nu*quad(lambda r: A/r*np.exp(-2*lam*r)*k1e(lam*r),R,rho)[0]
print("M^s(rho) direct",Ms," identity",J(rho)-J(R)+C, " C=",C)
for r in [1,3,10]:
    I2=r*quad(lambda t: r*np.sin(t)*q(r,t)-nu*np.sin(t)*om(r,t),-np.pi,np.pi,limit=400,epsabs=1e-13)[0]
    print("r",r,"I2",I2,"  J_theta(r)*r",J(r)*r)
# lift Oseenlet omega = f2 d1 G0 (f2=1): J_x1(rho) limit, M0, and Q; also check Q, I2 of lift
from scipy.special import k0e
def omL(r,t):
    z=lam*r; return A*np.exp(z*(np.cos(t)-1))*(k0e(z)-np.cos(t)*k1e(z))
def qL(r,t,h=1e-5): return nu*(omL(r+h,t)-omL(r-h,t))/(2*h)-np.cos(t)*omL(r,t)
Jx=lambda r: r*quad(lambda t: r*np.cos(t)*qL(r,t)-nu*np.cos(t)*omL(r,t),-np.pi,np.pi,limit=400,epsabs=1e-13)[0]
Q=lambda r: r*quad(lambda t: qL(r,t),-np.pi,np.pi,limit=400)[0]
for r in [1,3,10,30]: print("lift r",r,"Jx1",Jx(r),"Q",Q(r))
M0=dblquad(lambda t,r: omL(r,t)*r,R,rho,-np.pi,np.pi,epsabs=1e-11)[0]
print("M0(rho) direct",M0," Jx1(R)-Jx1(rho)",Jx(R)-Jx(rho))
# smooth-cut version: hat weight w on sector [a1, 2pi-a1], a1=2pi/3 ; U_w = 2pi int om (w s/r - nu w'/r^2) dA
a1=2*np.pi/3; Dl=2*np.pi-2*a1
def wf(t):
    t=np.mod(t,2*np.pi); u=(t-a1)/Dl
    return np.where((u>0)&(u<1), (2/Dl)*(1-np.abs(2*u-1)),0.0)
def wp(t):
    t=np.mod(t,2*np.pi); u=(t-a1)/Dl
    return np.where((u>0)&(u<1), -(4/Dl**2)*np.sign(2*u-1),0.0)
def Wc(t): # cumulative int_{a1}^t w
    t=np.mod(t,2*np.pi); u=np.clip((t-a1)/Dl,0,1)
    return np.where(u<0.5,2*u**2,1-2*(1-u)**2)
def hw(t): # theta in (-pi,pi] ; branch: h=theta - 2pi*W on sector (theta mapped to [0,2pi))
    tt=np.mod(t,2*np.pi); return np.where(tt<np.pi, tt, tt-2*np.pi)*0+ (tt - 2*np.pi*Wc(t))*(tt>=a1)*(tt<=2*np.pi-a1) + np.where(tt<a1,tt,0)+np.where(tt>2*np.pi-a1,tt-2*np.pi,0)
Jw=lambda r: r*quad(lambda t: hw(t)*q(r,t),0,2*np.pi,points=[a1,np.pi,2*np.pi-a1],limit=400,epsabs=1e-13)[0]
Uw=2*np.pi*dblquad(lambda t,r: om(r,t)*(wf(t)*np.sin(t)/r-nu*wp(t)/r**2)*r,R,rho,a1,2*np.pi-a1,epsabs=1e-13)[0]
print("smooth-cut: M^s direct",Ms," identity",Jw(rho)-Jw(R)+Uw," U_w",Uw)
# crude kappa bound for U_w at production values
nu2=0.04;l2=12.5;R2=100.
minf=2*np.pi*((2/Dl)/R2+nu2*(4/Dl**2)/R2**2); C0=1/(2*np.pi*nu2)*np.sqrt(np.pi/(2*l2))
f1=lambda d: np.sqrt(d)*(1+1/(4*l2*d))*min(np.pi,np.pi**1.5/np.sqrt(2*l2*d))
f2=lambda d: np.pi*np.sqrt(d)*(1+1/(4*l2*d))*np.exp(-l2*d)
kap=minf*C0*(quad(f1,0,3*R2,limit=200)[0]+quad(f2,0,np.inf)[0])
print("m_inf",minf,"C0",C0,"kappa_U bound",kap)
