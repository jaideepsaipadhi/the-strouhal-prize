"""852: split the PC defect on the bad Ritz vectors: k-coupling (c_{k!=0}) vs m-truncation (bm=1)."""
import os; os.environ.update(GAL_PC_BLOCKTRI='1',GAL_R='48',GAL_BC_M0='DTN')
import numpy as np,gal_core as gc,gal_jac as GJ,gal_pc
S=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96');x=np.load('/tmp/R48M176d/orbit.npz')['x']
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;c0=np.zeros_like(c);c0[K]=c[K];x0=gc.pack_x(c0,Om,S)
P=gal_pc.OseenPC(x,S,bm=1,dtype='f32',order='NATURAL',verbose=False)
d=np.load('/tmp/gam/starn1.npz');V=d['V'];H=d['H'];m=H.shape[1];ev,Y=np.linalg.eig(H[:m,:m]);o=np.argsort(-abs(ev))
for i in [0,10,30,60,90]:
  v=np.real(V[:m].T@Y[:,o[i]]);v/=np.linalg.norm(v)
  a=P.apply(GJ.jac_action(x,v,S))-v; b=P.apply(GJ.jac_action(x0,v,S))-v
  print('|ev|=%.2f  total defect %.3f   m-trunc(mean flow) %.3f   k-coupling %.3f'%(abs(ev[o[i]]),np.linalg.norm(a),np.linalg.norm(b),np.linalg.norm(a-b)),flush=True)
