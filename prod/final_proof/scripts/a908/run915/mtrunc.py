import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
from flow9 import ModeFun9
from numpy.polynomial.legendre import leggauss
nu=.04;M=ModeFun9(['/tmp/w915/mA.npz','/tmp/w915/mF.npz'],'/tmp/w908/gmodes_f5.npz',.45,.029);print('beta',M.beta[:8],M.H)
g,w=leggauss(6);K1=lambda r:next(v for x,v in ((123,5),(250,2),(1040,1),(1e12,0)) if r<=x)
def integ(r0,r1,n,hs,cut=None):
    kn=np.linspace(np.log(r0),np.log(r1),n+1);rho=(kn[:-1,None]+(kn[1:]-kn[:-1])[:,None]*(g+1)/2).ravel();wr=np.repeat(np.diff(kn),6)*np.tile(w,n)/2;tot=np.zeros((35,len(hs)))
    te=np.r_[0,np.geomspace(1e-3,np.pi,70)] if r1>200 else np.linspace(0,np.pi,60);th=(te[:-1,None]+np.diff(te)[:,None]*(g+1)/2).ravel();wt=np.repeat(np.diff(te),6)*np.tile(w,len(te)-1)/2
    for q in range(0,len(rho),48):
        s=slice(q,q+48);L=np.zeros((35,11,len(rho[s]),len(th)))
        for ix,S in M.S: L[:,ix]+=S.polar(rho[s],np.tile(th,(len(rho[s]),1)),lap=True)[0]
        L*=(nu*M.chi(rho[s])/np.exp(2*rho[s]))[:,None];tot+=2*np.einsum('ihqt,q,t->ih',L[:,hs]**2,wr[s]*np.exp(2*rho[s]),wt)          # both half planes
    return tot
for r0,r1,n,hs in ((123,250,20,range(5,11)),(250,720,30,range(3,11)),(720,1050,10,range(3,5)),(1050,3000,20,range(1,5)),(3000,10147,20,range(1,5))):
    t=integ(r0,r1,n,list(hs));print('%g-%g'%(r0,r1),'sum beta_i int (nu om_ih)^2 dA by component:',np.array2string((M.beta[:,None]*t).sum(0),precision=2),' largest i',int((M.beta*t.sum(1)).argmax()),' (must be << 1.2e-8 in total)')
