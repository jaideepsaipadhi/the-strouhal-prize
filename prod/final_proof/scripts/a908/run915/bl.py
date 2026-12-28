import numpy as np,time,scipy.linalg as sl
from scipy.linalg.blas import dgemm,sgemm
a=np.random.rand(3355,305);b=np.random.rand(305,3400);S=np.random.rand(3660,3660)
for _ in range(2): t=time.time();c=a@b;t1=time.time();print('numpy dgemm %.0f Gflop/s'%(2*3355*305*3400/(t1-t)/1e9))
t=time.time();S[305:,305:]-=a@b[:,:3355];print('update in place %.3fs'%(time.time()-t));A=np.asfortranarray(np.random.rand(305,305)+305*np.eye(305));t=time.time();lu,p=sl.lu_factor(A);z=sl.lu_solve((lu,p),b);print('lu+solve %.3fs'%(time.time()-t))
t=time.time();S[:-305,:-305]=S[305:,305:].copy();print('shift %.3fs'%(time.time()-t))
Sf=np.asfortranarray(S[305:,305:]);t=time.time();o=dgemm(-1.,a.T,b[:,:3355].T,1.,Sf.T if False else Sf,trans_a=1,trans_b=1,overwrite_c=1);print('dgemm in place %.3fs'%(time.time()-t))
