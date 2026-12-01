import os,sys,time,numpy as np; os.environ['GAL_R']='20'; os.environ['GAL_RE']='50'; os.environ['GAL_BC_M0']='DTN'
sys.path.insert(0,'.'); import gal_jac as gj, scipy.sparse.linalg as spl, scipy.sparse as sp
z=np.load('/tmp/psi20.npz'); r=z['r']; K=int(z['K']); Om=float(z['Om'])
import gal_core as gcm
E_,p_=[int(a) for a in sys.argv[1].split(",")]; C=gcm.Core(gcm.make_basis(E_,p_),K,80); b=C.basis; print("nodes",np.round(b.nodes,2),"n",b.n)
A=np.vstack([b.eval(r,0),b.eval(r,1),b.eval(r,2)])        # (3nr, n)
rhs=np.concatenate([z['p0'],z['p1'],z['p2']],axis=2)       # (2K+1, 97, 3nr)
cn=np.linalg.lstsq(A,rhs.reshape(-1,rhs.shape[2]).T,rcond=None)[0].T.reshape(2*K+1,161,-1)
res=np.linalg.norm(A@cn.reshape(-1,A.shape[1]).T-rhs.reshape(-1,rhs.shape[2]).T)/np.linalg.norm(rhs)
print('fit rel residual %.1e'%res,flush=True)
st=gj.State(core=C,c=cn,Omega=Om)
for k in [int(a) for a in sys.argv[2:]]:
  t=time.time(); B=gj.time_mean_block(st,k,bm=int(os.environ.get('BM','24'))).tocsc()
  F=spl.splu(B); Fh=spl.splu(B.conj().T.tocsc()); rng=np.random.default_rng(0); v=rng.standard_normal(B.shape[0])+0j; v/=np.linalg.norm(v)
  for it in range(40): u=Fh.solve(F.solve(v)); s=np.linalg.norm(u); v=u/s
  print('k=%d N=%d ||D_k^-1|| (coef l2) ~ %.3e  sigma_min %.3e  %.0fs'%(k,B.shape[0],np.sqrt(s),1/np.sqrt(s),time.time()-t),flush=True)
# subspace iteration: smallest few singular values of last B
nb=6; V=np.linalg.qr(rng.standard_normal((B.shape[0],nb))+0j)[0]
for it in range(30):
  W=np.column_stack([Fh.solve(F.solve(V[:,j])) for j in range(nb)]); V,_=np.linalg.qr(W)
H=np.column_stack([Fh.solve(F.solve(V[:,j])) for j in range(nb)]); ev=np.sort(np.linalg.eigvalsh(V.conj().T@H))[::-1]
print('k=%d smallest singular values:'%k, np.round(1/np.sqrt(ev),8))
