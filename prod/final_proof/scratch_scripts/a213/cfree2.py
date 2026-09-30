# Exact free-part (OU-propagated trace) Biot-Savart functional: h (odd, in H) -> u(z), z on |z|=R0.
# phi_tau = phi'' + (eta/2)phi' + phi ; e_n = e^{-eta^2/4}He_n(eta/sqrt2)/norm, eigen (1-n)/2. u=(1/2pi)∫K omega, omega=phi/(x sqrt nu)
import numpy as np, sys
nu=2/65; R0=200.0; NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 81
ns=np.arange(1,NMAX+1,2)
def gfun(xi,N):  # orthonormal g_n(xi)=He_n e^{-xi^2/4}/sqrt(n! sqrt(2pi)), n=0..N
    G=np.empty((N+1,)+xi.shape); G[0]=np.exp(-xi**2/4)/(2*np.pi)**0.25
    if N>=1: G[1]=xi*G[0]
    for n in range(1,N): G[n+1]=(xi*G[n]-np.sqrt(n)*G[n-1])/np.sqrt(n+1)
    return G
def trapw(x):
    w=np.zeros_like(x); d=np.diff(x); w[:-1]+=d/2; w[1:]+=d/2; return w
S=np.concatenate([np.geomspace(1e-9,1e5,700)]); xs=R0+S; wS=trapw(S); wS[0]+=S[0]  # crude first cell
def op(z1,z2,smax=None):
    B=np.zeros((2,len(ns)))
    for x,ws,s in zip(xs,wS,S):
        if smax is not None and s>smax: continue
        sc=np.sqrt(nu*x)
        a=np.geomspace(1e-12,40*sc,1500); y=np.unique(np.concatenate([-a[::-1],[0],a,np.linspace(-14*sc,14*sc,int(sys.argv[2]))]))
        if abs(z2)>1e-12:
            b=z2+np.concatenate([-np.geomspace(1e-12,5*sc,600)[::-1],[0],np.geomspace(1e-12,5*sc,600)])
            y=np.unique(np.concatenate([y,b]))
        wy=trapw(y); eta=y/sc; xi=eta/np.sqrt(2)
        G=gfun(xi,NMAX)[ns]            # g_n(xi)
        # e_n(eta) = g_n(xi) e^{-xi^2/4} / (2)^{1/4}   (norm in H with dη)
        E=G*np.exp(-xi**2/4)/2**0.25
        dx=z1-x; dy=z2-y; r2=dx*dx+dy*dy
        K1=-dy/r2; K2=dx/r2
        fac=ws/(2*np.pi)/np.sqrt(x)/sc*(x/R0)**((1-ns)/2)
        B[0]+=fac*(E@(K1*wy)); B[1]+=fac*(E@(K2*wy))
    return B
for th in [0,1e-3,3e-3,1e-2,3e-2,0.1,0.3]:
    z1,z2=R0*np.cos(th),R0*np.sin(th)
    B=op(z1,z2); sv=np.linalg.svd(B,compute_uv=False)[0]
    Bc=op(z1,z2,smax=0.13); svc=np.linalg.svd(Bc,compute_uv=False)[0]
    print('theta %g  C_free %.4e  (s<0.13 part %.3e)  |b_1|=%.3e  partial n<=21 %.4e'%(th,sv,svc,np.hypot(*B[:,0]),np.linalg.svd(B[:,:11],compute_uv=False)[0]),flush=True)
