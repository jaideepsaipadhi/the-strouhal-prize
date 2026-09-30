# C_res for k=1 with the DERIVED residual rate (221 §1). IND.
import numpy as np, sys, mrate
nu=2/65; R0=200.0; eps0=0.155052; lam=mrate.lam
xg=np.geomspace(R0,R0+2e4,30); tab=np.array([mrate.ops(x) for x in xg])  # eps,||M||,Herm
lM=lambda x: np.exp(np.interp(np.log(x),np.log(xg),np.log(tab[:,1])))
lH=lambda x: np.exp(np.interp(np.log(x),np.log(xg),np.log(tab[:,2])))
eps=lambda x: eps0*np.sqrt(R0/x)
nn=np.arange(0,4001,2)
def g(t): return np.max(np.sqrt((1+nn)/2)*np.exp(-nn*np.maximum(t,1e-12)/2))
S=np.unique(np.concatenate([np.geomspace(1e-9,1,300),np.arange(1,3000,0.4),np.geomspace(3000,2e4,200)]))
xs=R0+S; tau=np.log(xs/R0)
import os
MIN=os.environ.get("MIN","0")=="1"
rM=lM(xs)*(0 if MIN else 1); rE=lH(xs)*(0 if MIN else 1)+eps(xs)/(4*xs); rv=0.4289*eps(xs)*np.array([g(t) for t in tau])/xs
# ODE: W' = (rM+rv) + rE*W ; E' = rE*E
W=np.zeros_like(xs); Eg=np.zeros_like(xs)
for i in range(1,len(xs)):
    d=xs[i]-xs[i-1]; W[i]=W[i-1]*np.exp(rE[i]*d)+0.5*((rM+rv)[i]+(rM+rv)[i-1])*d; Eg[i]=Eg[i-1]+0.5*(rE[i]+rE[i-1])*d
wt=np.minimum(W,1+np.exp(Eg)); wtM=np.minimum(np.cumsum(np.r_[0,np.diff(xs)*0.5*(rM[1:]+rM[:-1])]),2)
for s0 in [10,30,100,170,300,1000]:
    i=np.searchsorted(S,s0); print('s %5g  W %.3f  intrE %.3f  M-only int %.3f  rv-int %.3f'%(s0,W[i],Eg[i],np.trapezoid(rM[:i+1],xs[:i+1]),np.trapezoid(rv[:i+1],xs[:i+1])))
print('c_r(x)=||M||x/eps at R0..: ',[round(float(lM(x)*x/eps(x)),1) for x in [200,370,1000]])
np.savez('wt.npz',S=S,wt=wt,W=W,Eg=Eg)
# slice sums as in k1.py (C_inc per-slice dual norm), times weight
def run(z1,z2,weights):
    out=np.zeros(len(weights))
    for j,(x,s) in enumerate(zip(xs,S)):
        pass
    return out
wS=np.zeros_like(S); d=np.diff(S); wS[:-1]+=d/2; wS[1:]+=d/2; wS[0]+=S[0]
for th in [0.0]:
    z1,z2=R0*np.cos(th),R0*np.sin(th); tot={'inc':0,'res':0,'resc1':0,'err':0}
    kap_c1=np.minimum(2.0,2*eps0*(1-np.sqrt(R0/xs)))
    for x,ws,s,w1,wc1 in zip(xs,wS,S,wt,kap_c1):
        sc=np.sqrt(nu*x); a_=np.geomspace(1e-12,40*sc,1200); y=np.concatenate([-a_[::-1],[0],a_])
        if abs(z2)>1e-12:
            b=z2+np.concatenate([-np.geomspace(1e-12,5*sc,400)[::-1],[0],np.geomspace(1e-12,5*sc,400)]); y=np.unique(np.concatenate([y,b]))
        wy=np.zeros_like(y); dd=np.diff(y); wy[:-1]+=dd/2; wy[1:]+=dd/2; eta=y/sc
        r2=(z1-x)**2+(z2-y)**2
        dn=np.sqrt(np.sum((1/r2)*np.exp(-eta**2/4)*wy/sc))
        sl=ws/(2*np.pi)/np.sqrt(x)*(x/R0)**0.5*np.exp(lam.real*s)*dn
        tot['inc']+=sl; tot['res']+=sl*w1; tot['resc1']+=sl*wc1
    print('theta %g  C_inc %.4e  C_res(c_r=1, 213) %.4e  C_res(derived) %.4e'%(th,tot['inc'],tot['resc1'],tot['res']),flush=True)
