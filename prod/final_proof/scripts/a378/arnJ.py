import os,sys,glob,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;c0=np.zeros_like(c);c0[K]=c[K];yv=R.red(gc.pack_x(c0,Om,S));R.build_pc(yv);yv=R.red(x)
U=np.concatenate([np.load(f) for f in sorted(glob.glob('/tmp/gam/Ubad_*.npy'))],axis=1);U,_=np.linalg.qr(U)
JU=np.column_stack([R.Jv(yv,U[:,i]) for i in range(U.shape[1])]);Ei=np.linalg.inv(U.T@JU);Q=lambda v:U@(Ei@(U.T@v))
def AJ(v):
    jv=R.Jv(yv,v);pv=R.pc_apply(jv);return Q(jv)+pv-Q(R.Jv(yv,pv))
m=int(os.environ.get('MA',60));V=np.zeros((m+1,R.N),np.float64);H=np.zeros((m+1,m));v=np.random.default_rng(3).standard_normal(R.N);V[0]=v/np.linalg.norm(v);t=time.time()
for j in range(m):
    w=AJ(V[j])
    for _ in range(2): h=V[:j+1]@w;w-=V[:j+1].T@h;H[:j+1,j]+=h
    H[j+1,j]=np.linalg.norm(w);V[j+1]=w/H[j+1,j]
    if (j+1)%15==0:
        ev=np.linalg.eigvals(H[:j+1,:j+1]);print('m=%d %.0fs  #|1-ev|>1: %d  #|ev|<0.3: %d  #Re<0: %d  min|ev| %.3f max|1-ev| %.2f'%(j+1,time.time()-t,(abs(1-ev)>1).sum(),(abs(ev)<0.3).sum(),(ev.real<0).sum(),abs(ev).min(),abs(1-ev).max()),flush=True)
        np.savez('/tmp/gam/arnJ.npz',H=H[:j+2,:j+1])
np.save('/tmp/gam/arnJ_V.npy',V.astype(np.float32))
