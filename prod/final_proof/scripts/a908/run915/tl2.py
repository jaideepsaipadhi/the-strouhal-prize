# how large is |trace-free part of w x w|_L2 / sqrt(eta nu) for the leading direction w = X c (old solutions xA1..), compared with b_XX = 1.49e5
import sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
from flow9 import Spl,fwd
from numpy.polynomial.legendre import leggauss
W='/tmp/w915/';BET=np.load('/tmp/w909/cl_h.npz')['beta'][:35];SB=np.sqrt(BET);t0=time.time();ETA,nu=.3,.04
F=[]
for f in ('xA1','xF1'):
    z=np.load(W+f+'.npz');ks=[int(k) for k in z['ks']];kof=[k for k in ks for _ in ((0,) if k==0 else (0,1))];ix=[0 if k==0 else 2*k-1+a for k in ks for a in ((0,) if k==0 else (0,1))];F.append((ix,z['c'][:35].astype(float),z['rk'],int(z['nxi']),int(z['PD']),kof))
g,w=leggauss(4)
def field(cs,rho,x):
    """velocity (u_r, u_t) of sum_i cs[m,i] SB_i x_i : (2, m, comps, n, k)"""
    o=0.;th,tx=fwd(rho,np.tile(x,(len(rho),1)))[:2];r=np.exp(rho)[:,None];U=np.zeros((2,cs.shape[0],11)+th.shape)
    for ix,c,rk,nx,p,kof in F: q=Spl(np.tensordot(cs*SB,c,1),rk,nx,p,kof).polar(rho,th);U[0][:,ix]+=q[1]/r;U[1][:,ix]-=q[0]/r
    return U,th,tx
def grid(r0,r1,n): kn=np.linspace(np.log(r0),np.log(r1),n+1);return (kn[:-1,None]+np.diff(kn)[:,None]*(g+1)/2).ravel(),np.repeat(np.diff(kn),4)*np.tile(w,n)/2
xe=np.linspace(0,1,27);x=(xe[:-1,None]+np.diff(xe)[:,None]*(g+1)/2).ravel();wx=np.repeat(np.diff(xe),4)*np.tile(w,26)/2
G=np.zeros((35,35));R=((1,20,30),(20,120,60),(120,600,80))
for r0,r1,n in R:
    rho,wr=grid(r0,r1,n)
    for q in range(0,len(rho),24): U,th,tx=field(np.eye(35),rho[q:q+24],x);d=2*wr[q:q+24][:,None]*np.exp(2*rho[q:q+24])[:,None]*tx*wx;G+=np.einsum('aichk,ajchk,hk->ij',U,U,d,optimize=True)
    print('r<%g'%r1,'largest eigenvalues of the Gram matrix',np.linalg.eigvalsh(G)[::-1][:4],'%.0fs'%(time.time()-t0),flush=True)
ev,Q=np.linalg.eigh(G);C=Q[:,::-1][:,:4].T;NT=64;t=2*np.pi*np.arange(NT)/NT;T=np.ones((11,NT))
for k in range(1,6): T[2*k-1],T[2*k]=2**.5*np.cos(k*t),2**.5*np.sin(k*t)
S=np.zeros((4,4))
for r0,r1,n in R:
    rho,wr=grid(r0,r1,n);S0=np.zeros((4,3))
    for q in range(0,len(rho),24):
        U,th,tx=field(C,rho[q:q+24],x);d=2*wr[q:q+24][:,None]*np.exp(2*rho[q:q+24])[:,None]*tx*wx;V=np.einsum('amchk,ct->amthk',U,T);e2=(V**2).sum(0)
        S0[:,0]+=np.einsum('mthk,hk->m',e2**2/2,d)/NT;m=e2.mean(1);S0[:,1]+=np.einsum('mhk,hk->m',m**2/2,d);S0[:,2]+=np.einsum('mhk,hk->m',e2.mean(1),d)
    print('%g-%g: |trace-free w x w|_L2 / sqrt(eta nu) for the 4 leading directions: %s ; |w|_L2 %s'%(r0,r1,np.sqrt(S0[:,0]/(ETA*nu)),np.sqrt(S0[:,2])),'%.0fs'%(time.time()-t0),flush=True);S[:,:3]+=S0
print('total: ',np.sqrt(S[:,0]/(ETA*nu)),' to compare with 1.49e5, 1.3e4')
