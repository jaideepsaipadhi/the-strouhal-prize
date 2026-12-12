"""856: numerical rank of P*Delta, Delta = J0(full mean) - J0(mean |m|<=1): is the wake correction low rank?"""
import os; os.environ.update(GAL_PC_BLOCKTRI='1',GAL_R='48',GAL_BC_M0='DTN')
import numpy as np,time,gal_core as gc,gal_jac as GJ,gal_pc
S=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96');x=np.load('/tmp/R48M176d/orbit.npz')['x']
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;M=(c.shape[1]-1)//2;mm=np.abs(np.arange(-M,M+1))
c0=np.zeros_like(c);c0[K]=c[K];x0=gc.pack_x(c0,Om,S);c1=np.zeros_like(c);c1[K]=c[K]*(mm<=1)[:,None];x1=gc.pack_x(c1,Om,S)
P=gal_pc.OseenPC(x,S,bm=1,dtype='f32',order='NATURAL',verbose=False)
NS=int(os.environ.get('NS',160));rng=np.random.default_rng(3);Y=np.zeros((NS,len(x)),np.float32);t=time.time()
for i in range(NS):
  v=rng.standard_normal(len(x));v[-1]=0;Y[i]=P.apply(GJ.jac_action(x0,v,S)-GJ.jac_action(x1,v,S))
  if (i+1)%40==0:
    s=np.linalg.svd(Y[:i+1].astype(float),compute_uv=False)/np.sqrt(len(x))   # ~ sigma of P*Delta (Gaussian sketch)
    print('samples %d  %.0fs  sigma top %s  sigma_min %.3f  #>0.3: %d'%(i+1,time.time()-t,np.round(s[:5],3),s[-1],(s>0.3).sum()),flush=True)
np.save('/tmp/gam/rankd_s.npy',s)
