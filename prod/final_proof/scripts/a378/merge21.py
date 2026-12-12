import pickle,glob,numpy as np,scipy.sparse as sp
P=[pickle.load(open(f,'rb')) for f in sorted(glob.glob('/tmp/gam/probe/a21_p*.pkl'))];no,ni=P[0][1],P[0][2]
for k in range(3):
    r=np.concatenate([np.concatenate(p[0][k][0]) for p in P]);c=np.concatenate([np.concatenate(p[0][k][1]) for p in P]);v=np.concatenate([np.concatenate(p[0][k][2]) for p in P])
    sp.save_npz('/tmp/gam/probe/A21_%02d.npz'%k,sp.csr_matrix((v.astype(complex),(r,c)),shape=(no,ni)))
print('merged21')
