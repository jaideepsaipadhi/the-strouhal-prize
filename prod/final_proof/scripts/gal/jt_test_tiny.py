import os,sys,numpy as np,time; sys.path.insert(0,'.')
import gal_core as gc, gal_jac as GJ, jt
SIZE=os.environ.get('TS','3,6,12,2,G8:2:24:3,Z8.0:6'); C=gc._core_for(SIZE)
d=np.load('/tmp/tinyJ.npz'); x=d['x']; Jm=d['J']; c,Om=gc.unpack_x(x,SIZE)
t=time.time(); print('probes',jt.rows_setup(C,Om,c),'%.0fs'%(time.time()-t))
rng=np.random.default_rng(2)
for _ in range(3):
  w=rng.standard_normal(x.size); a=Jm.T@w; b=jt.jacT(x,w,SIZE); print('rel err %.2e'%(np.linalg.norm(a-b)/np.linalg.norm(a)))
