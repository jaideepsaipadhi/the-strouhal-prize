"""861: per-k Arnoldi of P J0 (reduced, exact-mean PC) -> outlier subspaces U_k; two-level deflated PC; test."""
import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,scipy.sparse.linalg as spl
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;c0=np.zeros_like(c);c0[K]=c[K];yv=R.red(gc.pack_x(c0,Om,S))
R.build_pc(yv)
def restrict(v,k):
    a,w=gc.unpack_x(R.full(v),S);m=np.zeros(a.shape[0],bool);m[K+k]=m[K-k]=True;a[~m]=0;return R.red(gc.pack_x(a,0.0,S))
PJ=lambda v:R.pc_apply(R.Jv(yv,v))
m=int(os.environ.get('MA',50));TH=float(os.environ.get('TH',0.5));out={}
for k in [int(t) for t in os.environ.get('KS','0,1,2,3,4,5,6,7,8,9,10').split(',')]:
    t=time.time();V=np.zeros((m+1,R.N));H=np.zeros((m+1,m));v=restrict(np.random.default_rng(k).standard_normal(R.N),k);V[0]=v/np.linalg.norm(v)
    for j in range(m):
        w=PJ(V[j])
        for _ in range(2): h=V[:j+1]@w;w-=V[:j+1].T@h;H[:j+1,j]+=h
        H[j+1,j]=np.linalg.norm(w);V[j+1]=w/H[j+1,j]
    ev,Y=np.linalg.eig(H[:m,:m]);sel=np.abs(1-ev)>TH
    U=np.real(V[:m].T@Y[:,sel]);U=np.c_[U,np.imag(V[:m].T@Y[:,sel])];U,_s,_=np.linalg.svd(U,full_matrices=False);U=U[:,_s>1e-8*_s[0]]
    np.save('/tmp/gam/ritz_%02d.npy'%k,ev)
    bad=(ev.real<0.05)|(np.abs(ev)<0.25)
    if not bad.any(): continue
    Ub=V[:m].T@Y[:,bad];Ub=np.c_[Ub.real,Ub.imag];Ub,sb,_=np.linalg.svd(Ub,full_matrices=False);Ub=Ub[:,sb>1e-6*sb[0]]
    np.save('/tmp/gam/Ubad_%02d.npy'%k,Ub)
    print('k=%d  %.0fs  |1-ev|>%.1f: %d of %d   max|1-ev| %.2f   min|ev| %.3f  dim U %d'%(k,time.time()-t,TH,sel.sum(),m,np.abs(1-ev).max(),np.abs(ev).min(),U.shape[1]),flush=True)
