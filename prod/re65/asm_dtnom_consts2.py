# asm_dtnom_: Lambda'_k/k bound, pointwise min of exponential family (asm_dtnom_consts.py) and power family (ASM_DTNOM.md sec 3b). Seconds.
import numpy as np
nu=0.04; eta=2/(1-3*nu)
def powfam(R,u):
    sig=u/R; best=np.full_like(u,np.inf)
    for tau in np.linspace(0,400,801):
        # mu=(1+d)/nu, need mu*((tau+eta)*(d-nu/R)-4nu)>=2 ; smallest d by bisection
        lo,hi=nu/R,5.0
        for _ in range(80):
            d=(lo+hi)/2; mu=(1+d)/nu
            if mu*((tau+eta)*(d-nu/R)-4*nu)>=2: hi=d
            else: lo=d
        mu=(1+hi)/nu
        best=np.minimum(best,mu/2*(R*(2-sig)+tau+eta*(1+u)))
    return best
def expfam(R,u):
    sig=u/R; w=((1+R)*(1+u))**1.5; best=np.full_like(u,np.inf)
    for beta in np.geomspace(1e-3,0.49/(2*nu),400):
        lc=np.max(beta*u-np.log(w)); g=1-2*nu*beta; tau=2/(beta*g); a=1-2*nu/tau
        for d in np.geomspace(1e-6,1,200):
            mu=(1+d)/nu; X=tau*(d-nu/R)
            if X>0 and mu*(X-4*nu)>=2 and mu*(X-8*nu)>=4*a: break
        L=np.log(w)+lc-beta*u
        best=np.minimum(best,np.exp(np.minimum(L,700))/2*mu*(R*(2-sig)+tau))
    return best
for R in (100,200):
    u=np.linspace(0,2*R,20001)
    P=powfam(R,u); X=expfam(R,u); B=np.minimum(P,X)
    i=np.argmax(B)
    print(f"R={R}: power-only max {P.max():.4g}; exp-only max {X.max():.4g}; combined Lambda'_k/k <= {B.max():.4g} at sigma={u[i]/R:.3f}; downstream {B[0]:.4g}, upstream {B[-1]:.4g}")
