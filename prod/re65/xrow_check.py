# xrow_check: few-second check of the Calderon row S q = (K - I/2) omega (signs/branch), scipy quad
import numpy as np
from scipy.special import kv, iv, ivp, kvp
from scipy.integrate import quad
nu=0.1; lam=1/(2*nu); R=2.0; k=1; Om=0.38249
mu=np.sqrt(lam**2+2j*lam*k*Om); assert mu.real>0
def G(x1,x2):
    r=np.hypot(x1,x2); return np.exp(lam*x1)*kv(0,mu*r)/(2*np.pi*nu)
def gradG(x1,x2):
    r=np.hypot(x1,x2); e=np.exp(lam*x1)/(2*np.pi*nu); d=-mu*kv(1,mu*r)/r
    return e*(lam*kv(0,mu*r)+d*x1), e*d*x2
def cquad(f,a,b): 
    o=dict(limit=400,epsabs=1e-13,epsrel=1e-12)
    return quad(lambda t:f(t).real,a,b,**o)[0]+1j*quad(lambda t:f(t).imag,a,b,**o)[0]
for x0 in [(0,0),(0.4,-0.3)]:
    om=lambda t:G(R*np.cos(t)-x0[0],R*np.sin(t)-x0[1])
    def q(t):
        g=gradG(R*np.cos(t)-x0[0],R*np.sin(t)-x0[1]); return nu*(g[0]*np.cos(t)+g[1]*np.sin(t))-np.cos(t)*om(t)
    th=0.7; X=(R*np.cos(th),R*np.sin(th))
    fS=lambda t:G(X[0]-R*np.cos(t),X[1]-R*np.sin(t))*q(t)*R
    def fK(t):
        g=gradG(X[0]-R*np.cos(t),X[1]-R*np.sin(t)); return -nu*(g[0]*np.cos(t)+g[1]*np.sin(t))*om(t)*R
    S=cquad(fS,th-np.pi,th)+cquad(fS,th,th+np.pi); K=cquad(fK,th-np.pi,th)+cquad(fK,th,th+np.pi)
    print('x0',x0,'Sq',S,'(K-1/2)om',K-om(th)/2,'rel diff %.2e'%(abs(S-K+om(th)/2)/abs(S)),'wrong sign rel %.2e'%(abs(S-K-om(th)/2)/abs(S)))
z=mu*R
for n in [0,3,12]:
    print('Wronskian n',n,abs(z*ivp(n,z)*kv(n,z)-1-z*iv(n,z)*kvp(n,z)))
# elementary bound |K_n(z)| <= (|z|/beta)^n K_n(beta), |I_n(z)|<=I_n(|z|)
b=lam*R
for n in [0,1,5,20]:
    print('Kbound n',n,abs(kv(n,z)), (abs(z)/b)**n*kv(n,b), ' Ibound',abs(iv(n,z)),iv(n,abs(z)))
