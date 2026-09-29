# 08 EXT-BDRY (overlap route): float exploration of weighted annulus-source constants. INDICATIVE only.
import numpy as np
from scipy.special import k0e, k1e
nu=2/65; a=1/(2*nu); R1=100.; rho1, rho2 = 98., 99.
def W(x1,x2):
    r=np.hypot(x1,x2); return np.sqrt((1+r)*(1+r-x1))
def kern(z1,z2):
    r=np.hypot(z1,z2); s=r-z1; x=a*r; c=z1/r; sn=z2/r
    e=np.exp(-a*s); E0=k0e(x); E1=k1e(x)
    g=e*E0; g1=a*e*(E0-c*E1); g2=-a*e*sn*E1
    h1=(c/r+g1)/(2*np.pi); h2=(sn/r+g2)/(2*np.pi)
    E11=a*g/np.pi-h1; E12=-h2; E22=h1
    true0=np.sqrt(E11**2+2*E12**2+E22**2)
    E0b=np.sqrt(np.pi/(2*x)); gradg=a*e*E0b*(1/(2*x)+np.sqrt(np.maximum(2*s/r,0))*np.sqrt(1+3/(8*x)))
    maj0=(a/np.pi)*e*E0b+np.sqrt(2)/(2*np.pi)*(1/r+gradg)
    maj1=8.40/((1+r)*(1+s))
    N=1/(2*np.pi*r)
    return true0,maj0,maj1,N
def phigrid(x1,x2,rho):
    base=np.linspace(-np.pi,np.pi,20001)
    extra=[]
    th=np.arctan2(x2,x1); extra.append(th+np.linspace(-0.05,0.05,4001))
    if abs(x2)<rho:
        for p in (np.arcsin(x2/rho), np.pi-np.arcsin(x2/rho)):
            extra.append(p+np.linspace(-0.08,0.08,8001))
    else:
        p=np.pi/2*np.sign(x2); extra.append(p+np.linspace(-0.3,0.3,8001))
    g=np.concatenate([base]+[np.mod(e+np.pi,2*np.pi)-np.pi for e in extra]); return np.unique(g)
def consts(x1,x2,rhos=np.linspace(rho1,rho2,5)):
    out=np.zeros((2,4)); Wx=W(x1,x2)
    for rho in rhos:
        ph=phigrid(x1,x2,rho); y1=rho*np.cos(ph); y2=rho*np.sin(ph)
        ks=kern(x1-y1,x2-y2); Wy=W(y1,y2)
        for j,k in enumerate(ks):
            out[0,j]+=np.trapezoid(k,ph)*rho; out[1,j]+=np.trapezoid(k/Wy,ph)*rho
    return Wx*out/len(rhos)
if __name__=="__main__":
    import sys
    Rs=[100,100.3,101,103,110,130,200,500,1e3,3e3,1e4,3e4,1e5,1e6]
    best=np.zeros((2,4)); arg=[[None]*4 for _ in range(2)]
    for R in Rs:
        ths=np.unique(np.concatenate([np.linspace(0,np.pi,181), np.linspace(0,min(np.pi,3*np.sqrt(2*200/R)),121), np.arcsin(np.clip(np.linspace(90,101,45)/R,-1,1))]))
        rowmax=np.zeros((2,4))
        for t in ths:
            c=consts(R*np.cos(t),R*np.sin(t))
            for i in range(2):
                for j in range(4):
                    if c[i,j]>rowmax[i,j]: rowmax[i,j]=c[i,j]
                    if c[i,j]>best[i,j]: best[i,j]=c[i,j]; arg[i][j]=(R,t)
        print(R, np.array2string(rowmax,precision=4), flush=True)
    print("best",best); print(arg)
