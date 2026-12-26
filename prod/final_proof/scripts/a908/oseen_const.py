"""908 (steady part): constants of the whole-plane Oseen operator  -nu Lap v + d1 v + grad p = div T + P beta e1,  nu = 0.04.
 E11 = G - d1 N - nu d1 G,  E21 = -d2 N - nu d2 G,  G = e^{x/2nu}K0(r/2nu)/(2 pi nu),  N = log r/(2 pi)
 (1) p6 = |E11 * mean over the unit circle|_6 , p3 = |E21 * mean|_3 ;  (2) random check of |v1|_6 <= pi^(-1/3) nu^(-2/3)|T|_2 and |v2|_3 <= .745 nu^(-1/3)|T|_2"""
import numpy as np
from scipy.special import k0e,k1e
nu=.04;lam=1/(2*nu)
def G(x,y): r=np.hypot(x,y);return np.exp(lam*(x-r))*k0e(lam*r)/(2*np.pi*nu)
def E(x,y):
    r=np.hypot(x,y);g=np.exp(lam*(x-r))/(2*np.pi*nu);K0,K1=k0e(lam*r),k1e(lam*r);G_=g*K0;Gx=lam*(G_-g*K1*x/r);Gy=-lam*g*K1*y/r
    return G_-x/(2*np.pi*r*r)-nu*Gx, -y/(2*np.pi*r*r)-nu*Gy
# log-polar quadrature outside the unit circle, force spread uniformly over r=1 (mean over 64 points)
al=(np.arange(64)+.5)*2*np.pi/64
def field(x,y):
    a=np.zeros_like(x);b=a.copy()
    for t in al: e1,e2=E(x-np.cos(t),y-np.sin(t));a+=e1/64;b+=e2/64
    return a,b
s,ds=np.linspace(np.log(1.02),np.log(1e6),700,retstep=True);r=np.exp(s)
def quad(p6,p3):
    I6=I3=0.
    for ri in r:
        w=min(np.pi,12*np.sqrt(4*nu/ri));q,qw=np.polynomial.legendre.leggauss(60);t1=(q+1)/2*w;w1=qw/2*w;th,tw=(np.r_[t1,w+(q+1)/2*(np.pi-w)],np.r_[w1,qw/2*(np.pi-w)]) if w<np.pi else (t1,w1)
        a,b=field(ri*np.cos(th),ri*np.sin(th));I6+=2*(tw*abs(a)**6).sum()*ri**2*ds;I3+=2*(tw*abs(b)**3).sum()*ri**2*ds
    return I6**(1/6),I3**(1/3)
import sys
if len(sys.argv)<2: print('p6 = %.3f , p3 = %.3f (outside r=1.02)'%quad(0,0))
# (2) periodic box test with anisotropic random T
rng=np.random.default_rng(1);best6=best3=0
for trial in range(30):
    Lx=10**rng.uniform(.5,3);Ly=np.sqrt(4*nu*Lx)*10**rng.uniform(-.3,.4);nx,ny=2048,256;BX,BY=max(16*Lx,12*Ly**2/nu),40*Ly;          # box long enough for the wake to spread out
    x=np.arange(nx)*BX/nx-BX/2;y=np.arange(ny)*BY/ny-BY/2;X,Y=np.meshgrid(x,y,indexing='ij');kx=2*np.pi*np.fft.fftfreq(nx,BX/nx)[:,None];ky=2*np.pi*np.fft.fftfreq(ny,BY/ny)[None];k2=kx**2+ky**2;k2[0,0]=1;den=nu*k2+1j*kx;den[0,0]=1
    c=rng.normal(size=(2,2,3));T=np.zeros((2,2,nx,ny))
    for a in range(2):
        for b in range(2): T[a,b]=np.exp(-X**2/Lx**2-Y**2/Ly**2)*(c[a,b,0]+c[a,b,1]*X/Lx+c[a,b,2]*Y/Ly)*(1 if (a,b)==(1,0) or trial%2 else .1)
    Th=np.fft.fft2(T);f=[1j*kx*Th[0,j]+1j*ky*Th[1,j] for j in range(2)];d=(kx*f[0]+ky*f[1])/k2;v=[np.fft.ifft2(np.where(k2*0+abs(kx)+abs(ky)>0,(f[j]-[kx,ky][j]*d)/den,0)).real for j in range(2)];dA=BX*BY/nx/ny;n2=np.sqrt((T**2).sum()*dA);best6=max(best6,((v[0]**6).sum()*dA)**(1/6)/n2);best3=max(best3,((abs(v[1])**3).sum()*dA)**(1/3)/n2)
print('largest ratios found |v1|_6/|T|_2 = %.2f (bound %.2f) , |v2|_3/|T|_2 = %.2f (bound %.2f)'%(best6,np.pi**(-1/3)*nu**(-2/3),best3,.745*nu**(-1/3)))
