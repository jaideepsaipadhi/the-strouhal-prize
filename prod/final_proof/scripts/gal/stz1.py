import time,numpy as np,os
import gal_core,gal_jac,gal_pc
size=gal_core.size_str('6,10,176,10,G8:2:24:3,Z8.0:96')
x=np.load('/tmp/R48M176/orbit.npz')['x']
t=time.time(); P=gal_pc.make_pc(x,size,memcap_gb=5); print('pc built %.0fs'%(time.time()-t),flush=True)
J=lambda v: gal_jac.jac_action(x,v,size)
r=gal_core.residual(x,size); y=P.apply(r); print('|R| %.3e |P R| %.3e'%(np.linalg.norm(r),np.linalg.norm(y)),flush=True)
v=np.random.default_rng(1).standard_normal(x.size); v/=np.linalg.norm(v)
for k in range(12):
  w=v-P.apply(J(v)); n=np.linalg.norm(w); print('it %d |(I-PJ)v| %.4f'%(k,n),flush=True); v=w/n
np.save('/tmp/stz1_v.npy',v)
