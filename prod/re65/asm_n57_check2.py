# asm_n57: refined quadrature of C_I on the wake axis (INDICATIVE, seconds). rho grid refined around the origin.
import numpy as np
nu=1/25; a=1/(2*nu); beta=a/2
def W2(y1,y2):
    r=np.hypot(y1,y2); return (1+r)*(1+r-y1)
t=np.concatenate([-np.logspace(0.4972,-8,900),[0],np.logspace(-8,0.4972,900)]); t=np.clip(t,-np.pi,np.pi)
def CI(x1,x2):
    L=np.hypot(x1,x2)
    base=np.logspace(-6,9,1500)
    if L>1:
        off=np.logspace(-4,np.log10(L),400)
        rho=np.unique(np.concatenate([base,L-off[off<L],L+off]))
    else: rho=base
    rho=rho[rho>0]
    Rh,Th=np.meshgrid(rho,t,indexing='ij')
    Wq=np.outer(np.gradient(rho),np.gradient(t))
    y1=x1-Rh*np.cos(Th); y2=x2-Rh*np.sin(Th)
    return np.sqrt(W2(x1,x2))*np.sum(np.exp(-beta*Rh*(1-np.cos(Th)))*Wq/W2(y1,y2))
for L in [1,10,100,1e3,1e4,1e5,1e6]:
    print(L,[round(CI(L,c*np.sqrt(L)),3) for c in (0,0.3,1)])
