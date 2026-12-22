"""866: two-level A = coarse k<=2 coupled Galerkin correction (R2 basis) + fine deflated per-k PC; GMRES on true J (phase row on)."""
import os,sys,glob,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,scipy.sparse.linalg as spl,scipy.linalg as sla,gal_core as gc_
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
os.environ['RED_ORTH_BLOCKS']='1';R2=Reduced(S,r_d=8.0,M_in=24,n=16,s=1.2,m0=8,log=lambda m:None);os.environ['RED_ORTH_BLOCKS']='0'
y2=R2.red(x);cidx=np.load('/tmp/gam/Jc3/cidx.npy');nc=len(cidx)
if os.path.exists('/tmp/gam/Jc3/Jc.npz'):
    import scipy.sparse as sp_,scipy.sparse.linalg as spla_;LUs=spla_.splu(sp_.load_npz('/tmp/gam/Jc3/Jc.npz'));print('splu nnz',LUs.L.nnz+LUs.U.nnz,flush=True)
else:
    dt=[('r','<i4'),('c','<i4'),('v','<f8')];a=np.concatenate([np.fromfile(f,dtype=dt) for f in glob.glob('/tmp/gam/Jc3/p*.bin')])
    import scipy.sparse as sp_;Jc=sp_.lil_matrix((nc+1,nc+1));Jc0=sp_.coo_matrix((a['v'],(a['r'],a['c'])),shape=(nc+1,nc+1)).tolil();Jc=Jc0
    el=np.zeros(R2.N);el[-1]=1;col=R2.Jv(y2,el);Jc[:nc,nc]=col[cidx];Jc[nc,nc]=col[-1]
    t=time.time();import gal_jac as gj,gal_fourier as gf
    K2,M2=R2.K,R2.M;rowk=np.full(R2.nS,-1)
    for k in range(K2+1):
        cc=np.zeros((2*K2+1,2*M2+1,1),complex);cc[K2+k]=1+1j;cc[K2-k]=1-1j
        p=gf.pack(gf.P_S(gf.make_real(cc),-1),-1)[:,0];rowk[(np.abs(p)>0)&(rowk<0)]=k
    off=np.concatenate([[0],np.cumsum(R2.dims)]);colk=np.full(R2.N-1,-1)
    for jd,Qd in enumerate(R2.Q):
        for tt in range(Qd.shape[1]): colk[off[jd]+tt]=rowk[np.abs(Qd[:,tt])>1e-14].max()
    Cctx=gj._ctx(x,S)[0]
    for i,ci in enumerate(cidx):
        if colk[ci]!=1: continue
        e=np.zeros(R2.N);e[ci]=1;cv,_=gc.unpack_x(R2.full(e),S);Jc[nc,i]=gj._phase_lin(Cctx,cv,S)
    print('Jc assembled', Jc.shape, 'phase-row nnz',Jc[nc,:nc].nnz,'%.0fs'%(time.time()-t),flush=True)
    import scipy.sparse.linalg as spla_,pickle;sp_.save_npz('/tmp/gam/Jc3/Jc.npz',Jc.tocsc());LUs=spla_.splu(Jc.tocsc());print('splu nnz',LUs.L.nnz+LUs.U.nnz,flush=True)
ext=np.r_[cidx,R2.N-1]
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
c0=np.zeros_like(c_);K=R.K;c0[K]=c_[K];y0=R.red(gc.pack_x(c0,Om_,S));R.build_pc(y0);yv=R.red(x)
U=np.concatenate([np.load(f) for f in sorted(glob.glob('/tmp/gam/Ubad_*.npy'))],axis=1)
H_=np.load('/tmp/gam/arnJ.npz')['H'];m_=H_.shape[1];ev_,Y_=np.linalg.eig(H_[:m_,:m_]);sel=np.abs(ev_-(0.096+0.295j))<0.05;sel|=np.abs(ev_-(0.096-0.295j))<0.05;sel&=os.environ.get('NOPAIR')!='1'
W_=np.load('/tmp/gam/arnJ_V.npy')[:m_].astype(float).T@Y_[:,sel];U=np.c_[U,W_.real,W_.imag];print('pair deflated:',sel.sum(),flush=True);U,_=np.linalg.qr(U)
JU=np.column_stack([R.Jv(yv,U[:,i]) for i in range(U.shape[1])]);Ei=np.linalg.inv(U.T@JU);Q=lambda v:U@(Ei@(U.T@v))
def Af(v):
    pv=R.pc_apply(v);return Q(v)+pv-Q(R.Jv(yv,pv))
def Cc(r):
    z2=R2.red(R.full(r))[ext];w=LUs.solve(z2);e=np.zeros(R2.N);e[ext]=w;return R.red(R2.full(e))
def A2(r):
    cr=Cc(r);return cr+Af(r-R.Jv(yv,cr))
H3=np.load('/tmp/gam/arnA2.npz')['H'];m3=H3.shape[1];ev3,Y3=np.linalg.eig(H3[:m3,:m3]);s3=(abs(1-ev3)>1.3)|(ev3.real<0.05)|(abs(ev3)<0.35)
W3=np.load('/tmp/gam/arnA2_V.npy')[:m3].astype(float).T@Y3[:,s3];U3,_=np.linalg.qr(np.c_[W3.real,W3.imag]);U3=U3[:,:np.linalg.matrix_rank(np.c_[W3.real,W3.imag])]
JU3=np.column_stack([R.Jv(yv,U3[:,i]) for i in range(U3.shape[1])]);E3=np.linalg.inv(U3.T@JU3);print('outer deflation dim',U3.shape[1],'cond',np.linalg.cond(U3.T@JU3),flush=True)
Q3=lambda v:U3@(E3@(U3.T@v))
def A3(r):
    q=Q3(r);return q+A2(r-R.Jv(yv,q))
b=np.random.default_rng(7).standard_normal(R.N);b/=np.linalg.norm(b)
for name,M_ in [('two-level+outer-deflation',A3)]:
  it=[0];A=spl.LinearOperator((R.N,R.N),matvec=lambda u:R.Jv(yv,M_(u)),dtype=float);t=time.time()
  u,info=spl.gmres(A,b,rtol=1e-8,restart=60,maxiter=1,callback=lambda r_:it.__setitem__(0,it[0]+1),callback_type='pr_norm')
  print(name,'true J its',it[0],'true rel %.2e'%np.linalg.norm(A@u-b),'%.0fs'%(time.time()-t),flush=True)
