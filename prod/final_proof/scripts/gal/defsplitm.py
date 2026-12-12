"""852b: m-content of the mean-flow defect: base c0 truncated to |m|<=B."""
import os; os.environ.update(GAL_PC_BLOCKTRI='1',GAL_R='48',GAL_BC_M0='DTN')
import numpy as np,gal_core as gc,gal_jac as GJ,gal_pc
S=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96');x=np.load('/tmp/R48M176d/orbit.npz')['x']
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;M=(c.shape[1]-1)//2;mm=np.abs(np.arange(-M,M+1))
print('mean-flow |c0_m| by band:',[('%d-%d'%(a,b),'%.2e'%np.linalg.norm(c[K][(mm>=a)&(mm<b)])) for a,b in [(0,2),(2,4),(4,8),(8,16),(16,40),(40,177)]],flush=True)
P=gal_pc.OseenPC(x,S,bm=1,dtype='f32',order='NATURAL',verbose=False)
d=np.load('/tmp/gam/starn1.npz');V=d['V'];H=d['H'];m=H.shape[1];ev,Y=np.linalg.eig(H[:m,:m]);o=np.argsort(-abs(ev))
v=np.real(V[:m].T@Y[:,o[0]]);v/=np.linalg.norm(v)
for B in [1,2,4,8,16,40,176]:
  c0=np.zeros_like(c);c0[K]=c[K]*(mm<=B)[:,None];x0=gc.pack_x(c0,Om,S)
  print('B=%3d  |P J(c0,|m|<=B) v - v| = %.3f'%(B,np.linalg.norm(P.apply(GJ.jac_action(x0,v,S))-v)),flush=True)
