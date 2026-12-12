"""848: can the bm=1 BLOCKTRI f32 PC solve with J_gal at production size inside 6.3 GB?"""
import os; os.environ.update(GAL_PC_BLOCKTRI='1',GAL_R='48',GAL_BC_M0='DTN')
import numpy as np,time,resource,gal_core as gc,gal_jac as GJ,gal_pc,gal_newton as gn
SIZE=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96'); x=np.load('/tmp/R48M176d/orbit.npz')['x']
t=time.time(); P=gal_pc.OseenPC(x,SIZE,bm=1,dtype='f32',order='NATURAL',verbose=False)
print('PC built %.0fs peak RSS %.2f GB'%(time.time()-t,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
rng=np.random.default_rng(1); b=gc.residual(x,SIZE); print('|r| %.3e'%np.linalg.norm(b),flush=True); b/=np.linalg.norm(b)
t=time.time(); s,its,est=gn.gmres_defl(lambda v: GJ.jac_action(x,P.apply(v),SIZE), b, 1e-8, restart=60, maxiter=80)
u=P.apply(s); rr=np.linalg.norm(GJ.jac_action(x,u,SIZE)-b)
print('gmres its',its,'true rel res %.2e'%rr,'|J^-1 b| %.3e'%np.linalg.norm(u),'%.0fs'%(time.time()-t),'peak %.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
np.save('/tmp/gam/Jinvr.npy',u)
