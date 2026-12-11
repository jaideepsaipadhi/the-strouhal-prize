import numpy as np,time,gal_core as gc,gal_jac as GJ,gal_pc,gal_newton as gn
SIZE=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96'); x=np.load('/tmp/R48M176/orbit.npz')['x']
P=gal_pc.make_pc(x,SIZE,memcap_gb=5); r=gc.residual(x,SIZE)
t=time.time(); it=[0]
def cb(*a): it[0]+=1
s,its,est=gn.gmres_defl(lambda v: GJ.jac_action(x,P.apply(v),SIZE), r, 1e-6, restart=200, maxiter=400)
print('gmres its',its,'est rel',est,'%.0fs'%(time.time()-t),'|P s|',np.linalg.norm(P.apply(s)),flush=True)
