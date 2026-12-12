"""852c: GMRES on J0 (time-mean base, k-diagonal, all m) with the bm=1 PC."""
import os; os.environ.update(GAL_PC_BLOCKTRI='1',GAL_R='48',GAL_BC_M0='DTN')
import numpy as np,time,gal_core as gc,gal_jac as GJ,gal_pc,gal_newton as gn
S=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96');x=np.load('/tmp/R48M176d/orbit.npz')['x']
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;c0=np.zeros_like(c);c0[K]=c[K];x0=gc.pack_x(c0,Om,S)
P=gal_pc.OseenPC(x,S,bm=1,dtype='f32',order='NATURAL',verbose=False)
b=np.random.default_rng(1).standard_normal(len(x));b/=np.linalg.norm(b)
for mi in [40,120]:
  t=time.time();s,its,est=gn.gmres_defl(lambda v: GJ.jac_action(x0,P.apply(v),S),b,1e-8,restart=120,maxiter=mi)
  print('J0: its',its,'true rel %.2e'%np.linalg.norm(GJ.jac_action(x0,P.apply(s),S)-b),'%.0fs'%(time.time()-t),flush=True)
