# kcv: tiny float checks for kcv_LEMMA.md (seconds). Not interval-certified.
import numpy as np
from scipy.special import k0e,k1e,i0e,dawsn
from scipy.integrate import quad
k=12.5; R=100.; th=0.2588
# constants
t=np.logspace(np.log10(4.575),6,200000)
f1=k1e(t)-k0e(t); f2=np.sqrt(k0e(t)*k1e(t))
c1=(t**1.5*f1).max(); c2=(t**.5*f2).max()
kp=k-1; t0=kp*th*np.sqrt(2); tt=np.logspace(np.log10(t0),6,100000)
cI=(i0e(tt)*np.sqrt(2*np.pi*tt)).max(); x=np.sqrt(2*tt); dstar=(2*x*dawsn(x)).max()
print('c1 c2',c1,c2,'cI dstar',cI,dstar)
# M_{3/2,1/2} = int_D a^{-3/2} b^{-1/2}
ang=lambda r: quad(lambda p:(1+r*(1-np.cos(p)))**-.5,0,2*np.pi,limit=200)[0]
#M=quad(lambda r: r*(1+r)**-1.5*ang(r),1,R,limit=200)[0]
#M3=quad(lambda r: r*(1+r)**-1.5*quad(lambda p:(1+r*(1-np.cos(p)))**-1.5,0,2*np.pi,limit=200)[0],1,R,limit=200)[0]
#print('M(3/2,1/2)',M,'M3',M3)
# grid estimate of J(x)=W^2 int_{D,|z|>th W} |gradPhi(z)| W(y)^-3 dy, exact kernel (K)
def J(x):
    W=lambda p:np.sqrt((1+np.hypot(*p))*(1+np.hypot(*p)-p[0]))
    Wx=W(x); r0=th*Wx
    rho=np.logspace(np.log10(r0),np.log10(2*R+2),400); ph=np.linspace(-np.pi,np.pi,1201)[:-1]
    P,F=np.meshgrid(rho,ph,indexing='ij')
    z1=P*np.cos(F); z2=P*np.sin(F); s=P-z1; T=k*P
    g=(k*k/np.pi)*np.exp(-k*s)*((k1e(T)-k0e(T))+np.sqrt(k0e(T)*k1e(T))*np.sqrt(2*s/P))
    y1=x[0]-z1; y2=x[1]-z2; ry=np.hypot(y1,y2)
    w=np.where((ry>1)&(ry<R),((1+ry)*(1+ry-y1))**-1.5,0)
    dA=P*np.gradient(rho)[:,None]*(ph[1]-ph[0])
    return Wx**2*(g*w*dA).sum()
best=(0,None)
for r in [2,8,32,64,99]:
  for a in [0,0.1,0.3,0.7,1.5,3.14]:
    v=J((r*np.cos(a),r*np.sin(a)))
    if v>best[0]: best=(v,(r,a))
  print(r, 'wake(a=0):',round(J((r,0.)),2),'running max',round(best[0],2),best[1])
