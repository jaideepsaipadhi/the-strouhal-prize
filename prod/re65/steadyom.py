"""STEADY NAVIER-STOKES ON THE om ANNULUS, LOG-RADIAL (xi = ln r). psi-om, Newton, with the double
border (D unknown). Residual rows MATCH omann.assemble exactly -- they must not drift apart."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, omann

def dth(f,a): return (np.roll(f,-1,axis=1)-np.roll(f,1,axis=1))/(2*a.dphi)/a.gp[None,:]
def d2thw(f,a):
    gp,gph,dp=a.gp,a.gph,a.dphi
    wp=1.0/(gp*dp*dp*gph); wm=1.0/(gp*dp*dp*np.roll(gph,1))
    return wp[None,:]*np.roll(f,-1,axis=1) - (wp+wm)[None,:]*f + wm[None,:]*np.roll(f,1,axis=1)
def dxi(f,h):
    g=np.empty_like(f); g[1:-1]=(f[2:]-f[:-2])/(2*h)
    g[0]=(-3*f[0]+4*f[1]-f[2])/(2*h); g[-1]=(3*f[-1]-4*f[-2]+f[-3])/(2*h); return g
def d2xi(f,h):
    g=np.empty_like(f); g[1:-1]=(f[2:]-2*f[1:-1]+f[:-2])/h**2; g[0]=g[1]; g[-1]=g[-2]; return g


def drag_of(a,om):
    """C_D = nu * closed_int [d_r om - om]_{r=1} sin th dth ;  d_r = d_xi at r = 1."""
    d=(-3*om[0]+4*om[1]-om[2])/(2*a.dxi)
    return a.nu*np.sum((d-om[0])*np.sin(a.th)*a.gp)*a.dphi

def residual(a,psi,om,D=0.0):
    r,h,nu=a.r,a.dxi,a.nu; Nr,Nt,T=a.Nr,a.Nt,a.T
    R=r[:,None]
    ur=dth(psi,a)/R; ut=-dxi(psi,h)/R                      # u = grad^perp psi, d_r = (1/r)d_xi
    F=nu*(d2xi(om,h)+d2thw(om,a))/R**2 - ur*dxi(om,h)/R - ut*dth(om,a)/R
    G=d2xi(psi,h)+d2thw(psi,a)+R**2*om
    G[0]=psi[0]
    F[0]=om[0]+0.5*np.exp(2*h)*om[1]+3*psi[1]/h**2
    dp=(3*psi[-1]-4*psi[-2]+psi[-3])/(2*h)
    G[-1]=np.real(dp + a.Lam@psi[-1] - a.Rn*(np.sin(a.th)+a.Lam@np.sin(a.th)) - a.Rn*a.s_src*D)
    do=(3*om[-1]-4*om[-2]+om[-3])/(2*h)
    if not getattr(a,'fix',True):
        F[-1]=np.real(a.chi*(do - a.q2*om[-1] - (np.sin(a.th)*(a.Dth@om[-1])
                      + (a.j2/(2*a.z))*(a.D2th@om[-1]))) + (1.0-a.chi)*om[-1])
    else:
        F[-1]=np.real(a.rs*(do - a.q2*om[-1] - (a.tsin*(a.Dth@om[-1])
                      + (a.j2/(2*a.z))*(a.D2th@om[-1]))))
    return G,F,float(np.real(D-drag_of(a,om)))

def solve(Nr,Nt,Rn,Re,tol=1e-11,itmax=25,verbose=True,amap=None,fix=True,init=None):
    nu=2.0/Re; a=omann.Ann(Nr,Nt,Rn,nu,0.0,a=amap,fix=fix); r,T=a.r,a.T
    psi=((r[:,None]-1.0/r[:,None])*np.sin(T)).astype(float); om=np.zeros_like(psi); D=0.0
    if init is not None: psi,om,D=init[0].copy(),init[1].copy(),float(init[2])   # warm start (same grid)
    hist=[]
    for it in range(itmax):
        G,F,RD=residual(a,psi,om,D)
        nrm=max(np.abs(G).max(),np.abs(F).max(),abs(RD)); hist.append(nrm)
        if verbose: print("    it %2d |res| = %.3e"%(it,nrm),flush=True)
        if nrm<tol: break
        R=r[:,None]
        U1=(dth(psi,a)/R)*np.cos(T)-(-dxi(psi,a.dxi)/R)*np.sin(T)
        U2=(dth(psi,a)/R)*np.sin(T)+(-dxi(psi,a.dxi)/R)*np.cos(T)
        J=a.assemble(U1,U2,dxi(om,a.dxi)/R,dth(om,a)).tocsc()
        d=spla.spsolve(J,-np.concatenate([G.ravel(),F.ravel(),[RD]]))
        psi=psi+np.real(d[:a.n]).reshape(Nr,Nt); om=om+np.real(d[a.n:2*a.n]).reshape(Nr,Nt)
        D=D+float(np.real(d[2*a.n]))
    return a,psi,om,D,hist
