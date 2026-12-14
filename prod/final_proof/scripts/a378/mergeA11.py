import glob,numpy as np,scipy.sparse as sp
ni,no=np.load('/tmp/gam/probe/A11meta.npy');dt=[('r','<i4'),('c','<i4'),('v','<c8')]
for nm_,sh,out in [('A11',(ni,ni),'A11_01'),('A21f',(no,ni),'A21f_01')]:
    a=np.concatenate([np.fromfile(f,dtype=dt) for f in sorted(glob.glob('/tmp/gam/probe/%s_p*.bin'%nm_))])
    sp.save_npz('/tmp/gam/probe/%s.npz'%out,sp.csr_matrix((a['v'].astype(complex),(a['r'],a['c'])),shape=sh));print(nm_,len(a))
