# 131: k!=0 energy-uniqueness threshold  k*Om > U*sqrt(g/nu) + w  on r>=rho0, model wake (IND, float).
import numpy as np
nu=2/65; Om=0.436271; F=1.39; A=F/np.sqrt(4*np.pi*nu)
def ubar(x,y):
    r2=x*x+y*y; xp=np.maximum(x,1e-9); d=np.where(x>0,A/np.sqrt(xp)*np.exp(-y*y/(4*nu*xp)),0.)
    return 1-d+F*x/(2*np.pi*r2), -(y/(2*xp))*d+F*y/(2*np.pi*r2)
def grad(x,y,e=1e-4):
    a=ubar(x+e,y);b=ubar(x-e,y);c=ubar(x,y+e);d=ubar(x,y-e)
    return np.array([[(a[i]-b[i])/(2*e),(c[i]-d[i])/(2*e)] for i in range(2)])
for rho0 in [20,30,50,100,300,1000,3000]:
    r=np.geomspace(rho0,200*rho0,400); th=np.concatenate([np.linspace(-np.pi,np.pi,1201),np.linspace(-.3,.3,2001)])
    R,T=np.meshgrid(r,th); x=R*np.cos(T); y=R*np.sin(T)
    u1,u2=ubar(x,y); G=grad(x,y)
    s11=G[0,0]; s22=G[1,1]; s12=.5*(G[0,1]+G[1,0])
    lmin=.5*(s11+s22)-np.sqrt(.25*(s11-s22)**2+s12**2)
    g=max(0,-lmin.min()); U=np.sqrt(u1**2+u2**2).max(); w=.5*np.abs(G[1,0]-G[0,1]).max()
    thr=U*np.sqrt(g/nu)+w
    print(f"rho0={rho0:5d} g={g:.4e} U={U:.4f} w={w:.4e} threshold={thr:.4f}  k_min={int(np.floor(thr/Om))+1}")
