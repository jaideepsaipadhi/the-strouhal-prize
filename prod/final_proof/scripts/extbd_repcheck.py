# 08 §2 sanity: the overlap representation reproduces an exact exterior Oseen solution (the Oseenlet, force e1 or e2 at 0).
import numpy as np
from scipy.special import k0e, k1e
nu=2/65; a=1/(2*nu); r1,r2=98.,99.; dl=2.
def E(z1,z2):
    r=np.hypot(z1,z2); x=a*r; e=np.exp(a*(z1-r)); c=z1/r; sn=z2/r
    g=e*k0e(x); g1=a*e*(k0e(x)-c*k1e(x)); g2=-a*e*sn*k1e(x)
    h1=(c/r+g1)/(2*np.pi); h2=(sn/r+g2)/(2*np.pi)
    return np.array([[a*g/np.pi-h1,-h2],[-h2,h1]])
def dE(z1,z2,j,h=1e-5):
    return (E(z1+h,z2)-E(z1-h,z2))/(2*h) if j==0 else (E(z1,z2+h)-E(z1,z2-h))/(2*h)
def sol(y1,y2,k):   # Oseenlet with force e_k: v = E[:,k], p = y_k/(2 pi r^2)
    v=E(y1,y2)[:,k]; r2=y1**2+y2**2; p=(y1 if k==0 else y2)/(2*np.pi*r2); return v,p
def rep(x,k,nr=400,nf=200000):
    ph=(np.arange(nf)+0.5)*2*np.pi/nf; dph=2*np.pi/nf
    U=np.zeros(2)
    rs=r1+(np.arange(nr)+0.5)*(r2-r1)/nr; dr=(r2-r1)/nr
    for rr in rs:  # annulus: chi' = 2/dl, grad chi = chi' e_r, lap chi (bulk part) = chi'/r
        y1=rr*np.cos(ph); y2=rr*np.sin(ph); er=np.array([np.cos(ph),np.sin(ph)]); cp=2/dl
        v,p=sol(y1,y2,k); w=rr*dr*dph
        f=v*cp*er[0] + nu*v*cp/rr + p*cp*er        # v d1chi + nu v (chi'/r) + p grad chi
        Ez=E(x[0]-y1,x[1]-y2); U+=np.einsum('ikn,kn->i',Ez,f*w)
        G=-2*nu*v[:,None,:]*(cp*er)[None,:,:]       # G_kj = -2nu v_k d_j chi
        for j in range(2): U+=np.einsum('ikn,kn->i',dE(x[0]-y1,x[1]-y2,j),G[:,j,:]*w)
        h=cp*(er*v).sum(0); z1=x[0]-y1; z2=x[1]-y2; q=z1**2+z2**2
        U+=np.array([(z1/(2*np.pi*q)*h*w).sum(),(z2/(2*np.pi*q)*h*w).sum()])
    for rr,sg in ((r1,1),(r2,-1)):   # chi'' = (2/dl)(delta_{r1}-delta_{r2})
        y1=rr*np.cos(ph); y2=rr*np.sin(ph); v,p=sol(y1,y2,k)
        U+=np.einsum('ikn,kn->i',E(x[0]-y1,x[1]-y2),nu*v*(2/dl)*sg*rr*dph)
    return U
for x in [(150.,3.),(-120.,40.),(100.5,0.),(30.,99.9),(400.,-7.)]:
    for k in (0,1):
        print(x,k,rep(np.array(x),k,nr=100,nf=100000),E(*x)[:,k])
