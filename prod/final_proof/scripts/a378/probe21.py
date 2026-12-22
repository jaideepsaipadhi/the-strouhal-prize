"""859: exact-mean A21 (outer rows <- inner interface columns) by single-column probing of J0 (k = 0,1,2 stored; affine in k)."""
import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,scipy.sparse as sp,gal_jac as GJ
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);C=R.C;K,M,n=R.K,R.M,R.n;nm=2*M+1
c,Om=gc.unpack_x(x,S);c0=np.zeros_like(c);c0[K]=c[K]
rows,cols,vals=[],[],[];off=0
for j,Wj in enumerate(R.W):
    mi,ci=np.nonzero(np.abs(Wj)>0);rows.append(mi*n+j);cols.append(off+ci);vals.append(Wj[mi,ci]);off+=Wj.shape[1]
Wm=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nm*n,off)).tocsc()
ci_=np.concatenate([np.full(Wj.shape[1],bool(b_)) for Wj,b_ in zip(R.W,R.isband)]);ii,oo=np.nonzero(ci_)[0],np.nonzero(~ci_)[0]
WoH=Wm[:,oo].conj().T.tocsr()
A12=sp.load_npz('/tmp/gam/probe/A12_05.npz').tocsr();icols=np.unique(A12.nonzero()[0])   # inner rows coupled to outer ~ inner cols coupled
PART,NPART=int(os.environ.get('PART',0)),int(os.environ.get('NPART',1));my=icols[PART::NPART]
print('inner interface columns',len(icols),'this part',len(my),flush=True)
out={k:([],[],[]) for k in range(3)};t0=time.time()
for p,ic in enumerate(my):
    u=Wm[:,ii[ic]].toarray().ravel().reshape(nm,n);dc=np.zeros((2*K+1,nm,n),complex)
    for k in range(3): dc[K+k]=u
    o=GJ.jac_array(C,c0,Om,dc,real=False)
    for k in range(3):
        ro=WoH@o[K+k].reshape(nm*n);nz=np.nonzero(np.abs(ro)>0)[0]
        out[k][0].append(nz);out[k][1].append(np.full(len(nz),ic));out[k][2].append(ro[nz].astype(np.complex64))
    if (p+1)%50==0: print('probe',p+1,'%.0fs'%(time.time()-t0),flush=True)
import pickle;pickle.dump((out,len(oo),len(ii)),open('/tmp/gam/probe/a21_p%d.pkl'%PART,'wb'));print('done',flush=True)
