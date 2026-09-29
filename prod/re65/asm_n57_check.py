# asm_n57: tiny INDICATIVE checks (seconds). (a) kernel bound |grad Phi|<=C_Phi e^{-a d/2}/r ; (b) C_I(x) samples.
import numpy as np
from scipy.special import k0e,k1e
nu=1/25; a=1/(2*nu); beta=a/2
# exact grad Phi, Phi=(1/2pi nu) e^{a x1} K0(a r)
def gradPhi_ratio(r,th):
    z=a*r; d=r*(1-np.cos(th))
    # e^{a x1}K_n(ar)=e^{-a d}*K_n e(z)
    g1=(a*a/np.pi)*np.exp(-a*d)*(k0e(z)-k1e(z)*np.cos(th))
    g2=(a*a/np.pi)*np.exp(-a*d)*(-k1e(z)*np.sin(th))
    bound=4.573*a/np.pi*np.exp(-a*d/2)/r
    return np.hypot(g1,g2)/bound
R,T=np.meshgrid(np.logspace(-4,6,600),np.linspace(-np.pi,np.pi,2001))
print("max |gradPhi|/bound =",gradPhi_ratio(R,T).max())
def W2(y1,y2):
    r=np.hypot(y1,y2); return (1+r)*(1+r-y1)
rho=np.logspace(-6,8,1400); 
t=np.concatenate([-np.logspace(0.4972,-7,700),[0],np.logspace(-7,0.4972,700)]); t=np.clip(t,-np.pi,np.pi)
Rh,Th=np.meshgrid(rho,t,indexing='ij')
wr=np.gradient(rho); wt=np.gradient(t); Wq=np.outer(wr,wt)
E=np.exp(-beta*Rh*(1-np.cos(Th)))*Wq
def CI(x1,x2):
    y1=x1-Rh*np.cos(Th); y2=x2-Rh*np.sin(Th)
    return np.sqrt(W2(x1,x2))*np.sum(E/W2(y1,y2))
best=0
for L in [0,1,3,10,30,100,1e3,1e4,1e5]:
    row=[]
    for (x1,x2) in [(L,0),(L,np.sqrt(L)),(L,3*np.sqrt(L)),(L,L),(0,L),(-L,0),(-L,L)]:
        v=CI(x1,x2); row.append(v); best=max(best,v)
    print(L,np.round(row,3))
print("max sampled C_I =",best)
