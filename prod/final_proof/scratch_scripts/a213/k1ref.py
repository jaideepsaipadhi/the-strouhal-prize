# k=1 (odd k, even-in-y class) exterior vorticity -> Biot-Savart at |z|<=R0.  IND (numpy quadrature).
# model: phi_k(x,eta) = e^{lam s} e^{tau L} h (h even class; L eigen (1-n)/2, n even), s=x-R0, tau=ln(x/R0)
# lam = exact Oseen flux root (1-sqrt(1+4i nu k Om))/(2nu).  omega = phi/(x sqrt nu).
import numpy as np, sys
nu=2/65; R0=200.0; Om=0.4365431628; k=int(sys.argv[1]) if len(sys.argv)>1 else 1
eps0=0.155052; NMAX=40
lam=(1-np.sqrt(1+4j*nu*k*Om))/(2*nu); print('lam',lam,' decay length',-1/lam.real)
ns=np.arange(0,NMAX+1,2)
def gfun(xi,N):
    G=np.empty((N+1,)+xi.shape); G[0]=np.exp(-xi**2/4)/(2*np.pi)**0.25
    G[1]=xi*G[0]
    for n in range(1,N): G[n+1]=(xi*G[n]-np.sqrt(n)*G[n-1])/np.sqrt(n+1)
    return G
def trapw(x):
    w=np.zeros_like(x); d=np.diff(x); w[:-1]+=d/2; w[1:]+=d/2; return w
S=np.unique(np.concatenate([np.geomspace(1e-9,1,300),np.arange(1,3000,0.2),np.geomspace(3000,2e4,200)]))
wS=trapw(S); wS[0]+=S[0]; xs=R0+S
kap=np.minimum(2.0,k*Om*2*eps0*np.sqrt(R0)*(np.sqrt(xs)-np.sqrt(R0)))
def run(z1,z2):
    B=np.zeros((2,len(ns)),complex); inc=0; err=0
    for x,ws,s,kp in zip(xs,wS,S,kap):
        sc=np.sqrt(nu*x)
        a=np.geomspace(1e-12,40*sc,2400); y=np.concatenate([-a[::-1],[0],a])
        if abs(z2)>1e-12:
            b=z2+np.concatenate([-np.geomspace(1e-12,5*sc,400)[::-1],[0],np.geomspace(1e-12,5*sc,400)]); y=np.unique(np.concatenate([y,b]))
        wy=trapw(y); eta=y/sc; xi=eta/np.sqrt(2)
        E=gfun(xi,NMAX)[ns]*np.exp(-xi**2/4)/2**0.25
        dx=z1-x; dy=z2-y; r2=dx*dx+dy*dy
        K1=-dy/r2; K2=dx/r2
        ph=np.exp(lam*s)
        fac=ws/(2*np.pi)/np.sqrt(x)/sc*(x/R0)**((1-ns)/2)*ph
        B[0]+=fac*(E@(K1*wy)); B[1]+=fac*(E@(K2*wy))
        # per-slice dual norm (H* of eta), incoherent: |∫K phi deta| <= (∫|K|^2 e^{-eta^2/4} deta)^{1/2} ||phi||_H, ||phi(tau)||<=e^{tau/2}||h||
        dn=np.sqrt(np.sum((1/r2)*np.exp(-eta**2/4)*wy/sc))
        sl=ws/(2*np.pi)/np.sqrt(x)*(x/R0)**0.5*np.exp(lam.real*s)*dn
        inc+=sl; err+=sl*kp
    sv=np.linalg.svd(B,compute_uv=False)[0]
    return sv,inc,err,abs(B[1,0])
for th in [float(t) for t in (sys.argv[2].split(',') if len(sys.argv)>2 else ['0'])]:
    sv,inc,err,b0=run(R0*np.cos(th),R0*np.sin(th))
    print('k %d theta %g  C_coh(model) %.4e  |b_0| %.4e  C_inc %.4e  C_err(deficit) %.4e'%(k,th,sv,b0,inc,err),flush=True)
