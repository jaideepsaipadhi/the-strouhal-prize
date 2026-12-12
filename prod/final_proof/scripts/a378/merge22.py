import glob,numpy as np,scipy.sparse as sp
no,ni=np.load('/tmp/gam/probe/dims.npy');dt=[('r','<i4'),('c','<i4'),('v','<c8')];A1,A2={},{};rowdof={k_:np.load('/tmp/gam/probe/rowdof_%s.npy'%k_) for k_ in ('A22','A12')};TI=np.load('/tmp/gam/probe/TI.npy')
for k in range(11):
  for nm_,shape in [('A22',(no,no)),('A12',(ni,no))]:
    a=np.concatenate([np.fromfile(f,dtype=dt) for f in sorted(glob.glob('/tmp/gam/probe/%s_%02d_p*.bin'%(nm_,k)))])
    A=sp.csr_matrix((a['v'].astype(complex),(a['r'],a['c'])),shape=shape)
    if k>=4:   # J0 block is affine in k off the closure (trace) rows: A_k = A_1 + (k-1)(A_2 - A_1) there
        tr=np.isin(rowdof[nm_],TI);base=A1[nm_]+(k-1)*(A2[nm_]-A1[nm_]);D=sp.diags((~tr).astype(float))
        A=(D@base+sp.diags(tr.astype(float))@A).tocsr()
    if k in (1,2): (A1 if k==1 else A2)[nm_]=A
    sp.save_npz('/tmp/gam/probe/%s_%02d.npz'%(nm_,k),A)
print('merged')
