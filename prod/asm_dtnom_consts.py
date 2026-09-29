# asm_dtnom_: evaluate the Kato-barrier bounds for Lambda'_k/k and Lambda''_k/k^2 (ASM_DTNOM.md). Seconds.
import numpy as np
nu=0.04
def run(R,wfun,label):
    u=np.linspace(0,2*R,40001); sig=u/R
    w=wfun(R,u)                       # W(R,theta)^3 trace weight, |g|<=||g||/w
    best1=np.full_like(u,np.inf); best2=np.full_like(u,np.inf)
    for beta in np.geomspace(1e-3,0.49/(2*nu),400):
        lc=np.max(beta*u-np.log(w))    # log c, S=c e^{beta s} >= |g| on r=R
        g=1-2*nu*beta
        tau=2/(beta*g); a=1-2*nu/tau
        # smallest mu=(1+d)/nu meeting both barrier conditions
        for d in np.geomspace(1e-6,1,200):
            mu=(1+d)/nu; X=tau*(d-nu/R)
            if X>0 and mu*(X-4*nu)>=2 and mu*(X-8*nu)>=4*a: break
        q=R*(2-sig)+tau; L=np.log(w)+lc-beta*u
        best1=np.minimum(best1,np.exp(L)/2*mu*q)
        best2=np.minimum(best2,np.exp(L)/(4*a)*mu*q*q)
    i1=np.argmax(best1); i2=np.argmax(best2)
    print(f"{label} R={R}: Lambda'_k<= {best1.max():.4g} k (at sigma={sig[i1]:.3f}); Lambda''_k<= {best2.max():.4g} k^2 (sigma={sig[i2]:.3f}); downstream {best1[0]:.4g}, upstream {best1[-1]:.4g}")
iso=lambda R,u:((1+R)*(1+u))**1.5
cap=lambda R,u:((1+R)*(1+np.minimum(u,1.0)))**1.5
for R in (100,200):
    run(R,iso,"isotropic W^3"); run(R,cap,"capped What^3 (h=1)")
