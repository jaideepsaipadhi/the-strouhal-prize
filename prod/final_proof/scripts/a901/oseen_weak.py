"""901: 2D steady Oseenlet, nu=0.04, U=1:  G=(1/2 pi nu) e^{lx}K0(l r), l=1/(2nu); E11=G-nu d1G-d1N, E12=E21=-nu d2G-d2N, E22=nu d1G+d1N, N=ln r/2pi.
Weak-L^p quantities  sup_t t |{|f|>t}|^{1/p}  as functions of the level t (plateau = in weak L^p, growth as t->0 = not)."""
import numpy as np
from scipy.special import k0e,k1e
nu=.04;l=1/(2*nu)
# polar grid: log r, theta clustered at the wake axis
lr=np.linspace(np.log(1e-3),np.log(1e7),2600);r=np.exp(lr);s=np.linspace(0,1,2400);tmin=1e-6;th=np.concatenate([[0],np.exp(np.linspace(np.log(tmin),np.log(np.pi),2399))]);R,T=np.meshgrid(r,th,indexing='ij')
wr=np.gradient(lr)*r*r;wt=np.gradient(th);A=2*wr[:,None]*wt[None,:]                 # both signs of theta
x,y=R*np.cos(T),R*np.sin(T);m=np.exp(-2*l*R*np.sin(T/2)**2);c,sn=np.cos(T),np.sin(T);z=l*R
K0,K1=k0e(z)*m,k1e(z)*m;P=1/(2*np.pi*nu)
G=P*K0;G1=P*l*(K0-c*K1);G2=-P*l*sn*K1                                              # e^{lx}K0(lr): d1=l(K0-cos K1), d2=-l sin K1
N1,N2=c/(2*np.pi*R),sn/(2*np.pi*R)
# second derivatives via K0''=K0+K1/z
Kpp=K0+K1/z                                                                        # K0''(z)
G12=P*l*l*(-sn*K1+c*sn*(Kpp+K1/z));G22=P*l*l*(sn**2*Kpp-c**2*K1/z);G11=P*l*l*(K0-2*c*K1+c**2*Kpp-sn**2*K1/z)
N12=-2*c*sn/(2*np.pi*R**2);N11=(sn**2-c**2)/(2*np.pi*R**2)
F={'E11':(G-nu*G1-N1,3),'E12':(-nu*G2-N2,2),'E22':(nu*G1+N1,2),
 'd2E11':(G2-nu*G12-N12,1.5),'d1E11':(G1-nu*G11-N11,1.5),'d2E12':(-nu*G22+N11,1.5),'d1E12':(-nu*G12-N12,1.5),'d2E11 ^1':(G2-nu*G12-N12,1.),'E11 ^2':(G-nu*G1-N1,2)}
print('PDE check (d1-nu Lap)G=0:',np.nanmax(abs(G1-nu*(G11+G22))[300:]/abs(G1)[300:].max()))
lev=10.**np.arange(0,-6.1,-1)
print('%-9s %4s |'%('kernel','p'),' '.join('t=%.0e'%t for t in lev))
for k,(f,p) in F.items():
    f=abs(f).ravel();a=A.ravel();print('%-9s %4.1f |'%(k,p),' '.join('%7.3f'%(t*a[f>t].sum()**(1/p)) for t in lev))
