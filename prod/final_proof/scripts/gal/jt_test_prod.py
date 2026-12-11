import os,sys,numpy as np,time; sys.path.insert(0,'.')
import gal_core as gc, gal_jac as GJ, jt
SIZE=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96'); x=np.load('/tmp/R48M176/orbit.npz')['x']
rng=np.random.default_rng(0)
for _ in range(2):
  v=rng.standard_normal(x.size); w=rng.standard_normal(x.size)
  t=time.time(); a=w@GJ.jac_action(x,v,SIZE); t1=time.time()-t; t=time.time(); b=v@jt.jacT(x,w,SIZE); t2=time.time()-t
  print('<w,Jv> %.12e  <JTw,v> %.12e  rel %.2e  (J %.1fs, JT %.1fs)'%(a,b,abs(a-b)/abs(a),t1,t2),flush=True)
