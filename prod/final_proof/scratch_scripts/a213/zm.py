# N57V failure (a) with zero slice mean (V-a moment m2=0): sup_{|g2|<=W^-2, ∫g2(y1,.)dy2=0} W(x)|Φ*g2|(x), x=(L,0)
import numpy as np
from scipy.special import k0e
nu=2/65; a=1/(2*nu)
def Phi(z1,z2):
    r=np.hypot(z1,z2); return np.exp(a*(z1-r))*k0e(a*r)/(2*np.pi*nu)
def W2(y1,y2):
    r=np.hypot(y1,y2); return (1+r)*(1+r-y1)
for L in [10,30,100,300,1000,3000]:
    tot=0; tot0=0
    y1s=np.concatenate([np.linspace(-L,L-1e-3,4000)])
    dy1=y1s[1]-y1s[0]
    for y1 in y1s:
        s=L-y1; w=np.sqrt(nu*s); Y=max(10*w,1.0)
        y2=np.concatenate([np.linspace(-Y,Y,801), np.geomspace(Y,1e5,300)[1:], -np.geomspace(Y,1e5,300)[1:]]); y2.sort()
        dw=np.gradient(y2); wt=dw/W2(y1,y2); m=np.hypot(y1,y2)>=1; wt=wt*m
        k=Phi(s,-y2)
        # min_c ∫|k-c| wt : weighted median
        o=np.argsort(k); cw=np.cumsum(wt[o]); c=k[o][np.searchsorted(cw,cw[-1]/2)] if cw[-1]>0 else 0
        tot+=np.sum(np.abs(k-c)*wt)*dy1; tot0+=np.sum(np.abs(k)*wt)*dy1
    W=np.sqrt(1+L)
    print(L,'no-mean-constraint W*int=%.3f  zero-mean W*int=%.3f  ratio/sqrtL %.3f'%(W*tot0,W*tot,W*tot/np.sqrt(L)),flush=True)
