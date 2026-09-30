import numpy as np
nu=2/65; R0=200.0
eta=np.concatenate([np.linspace(0,1e-3,200),np.geomspace(1e-3,40,40000)[1:]]);
w=np.exp(-eta**2/4)
def trap(f,x): return np.sum((f[1:]+f[:-1])*np.diff(x))/2
def dens(s):
    x=R0+s; y=np.sqrt(nu*x)*eta; d=np.sqrt(x*x+y*y)-R0
    raw=np.sqrt(2*trap(w/d**2,eta))/np.sqrt(x)/(2*np.pi)
    g=1/d**2; mv=np.concatenate([[0],np.cumsum((g[1:]+g[:-1])*np.diff(y)/2)])
    dK=np.minimum(mv,1/d+1/s)
    sub=np.sqrt(2*trap(w*dK**2,eta))/np.sqrt(x)/(2*np.pi)
    return raw,sub
S=np.geomspace(1e-7,1e6,3000)
R=np.array([dens(s) for s in S])
raw,sub=R[:,0],R[:,1]; best=np.minimum(raw,sub)
# s<1e-7: raw ~ c s^{-1/2}; add analytic piece 2*c*sqrt(1e-7)
c=raw[0]*np.sqrt(S[0]); lo=2*c*np.sqrt(S[0])
# tail s>1e6: sub ~ C s^{-2}... add sub[-1]*S[-1]
print('C_raw',trap(raw,S)+lo+raw[-1]*S[-1]*2, ' C_new',trap(best,S)+lo+best[-1]*S[-1])
tau=np.log1p(S/R0)
for ts in [4.0086/1.43302, 4.0086/1.32263]:
    wt=np.minimum(1,tau/ts); print('tau*',ts,'C_w raw',trap(raw*wt,S)+raw[-1]*S[-1]*2,' C_w new',trap(best*wt,S)+best[-1]*S[-1])
# where does C_new mass sit
cm=np.cumsum(np.concatenate([[0],(best[1:]+best[:-1])*np.diff(S)/2]))
for q in [0.25,0.5,0.75,0.95]: print('quantile',q,'s=',S[np.searchsorted(cm,q*cm[-1])])
