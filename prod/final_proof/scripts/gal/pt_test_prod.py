import os,sys,numpy as np,time; sys.path.insert(0,'.')
import gal_core as gc, gal_pc, jt
SIZE=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96'); x=np.load('/tmp/R48M176/orbit.npz')['x']
P=gal_pc.make_pc(x,SIZE,memcap_gb=5); print(type(P).__name__, 'wood' , [ (P.fac[k]['wood'] is not None, P.fac[k].get('iwood') is not None) for k in (0,1)],flush=True)
rng=np.random.default_rng(0)
for _ in range(2):
  v=rng.standard_normal(x.size); w=rng.standard_normal(x.size)
  t=time.time(); a=w@P.apply(v); t1=time.time()-t; t=time.time(); b=v@jt.PT(P,w); t2=time.time()-t
  print('<w,Pv> %.12e <PTw,v> %.12e rel %.2e (P %.1fs PT %.1fs)'%(a,b,abs(a-b)/abs(a),t1,t2),flush=True)
