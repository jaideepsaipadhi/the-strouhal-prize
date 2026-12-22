import os,sys,glob,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,scipy.sparse.linalg as spl
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;c0=np.zeros_like(c);c0[K]=c[K];yv=R.red(gc.pack_x(c0,Om,S));R.build_pc(yv);yv=R.red(x)
U=np.concatenate([np.load(f) for f in sorted(glob.glob('/tmp/gam/Ubad_*.npy'))],axis=1)
H=np.load('/tmp/gam/arnJ.npz')['H'];m=H.shape[1];ev,Y=np.linalg.eig(H[:m,:m]);sel=(abs(ev)<0.55)|(ev.real<0.05);Vj=np.load('/tmp/gam/arnJ_V.npy')[:m].astype(float)
W=Vj.T@Y[:,sel];U=np.c_[U,W.real,W.imag];print('extra Ritz from J:',sel.sum(),flush=True)
U,_=np.linalg.qr(U);print('dim U',U.shape[1],flush=True)
JU=np.column_stack([R.Jv(yv,U[:,i]) for i in range(U.shape[1])]);E=U.T@JU;Ei=np.linalg.inv(E)
Q=lambda v:U@(Ei@(U.T@v))
def Acal(v):
    pv=R.pc_apply(v);return Q(v)+pv-Q(R.Jv(yv,pv))
b=np.random.default_rng(7).standard_normal(R.N);b/=np.linalg.norm(b)
for name,M in [('deflated',Acal)]:
  it=[0];A=spl.LinearOperator((R.N,R.N),matvec=lambda u:R.Jv(yv,M(u)),dtype=float);t=time.time()
  u,info=spl.gmres(A,b,rtol=1e-8,restart=80,maxiter=1,callback=lambda r:it.__setitem__(0,it[0]+1),callback_type='pr_norm')
  print(name,'full J (k-coupled) its',it[0],'true rel %.2e'%np.linalg.norm(A@u-b),'%.0fs'%(time.time()-t),flush=True)
