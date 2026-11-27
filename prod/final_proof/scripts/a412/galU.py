import numpy as np,os,sys
here='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; sys.path.insert(0,here)
os.environ.update(GAL_R='48',ORB='/tmp/R48M176/orbit.npz',SIZE='6,10,176,10,G8:2:24:3,Z8.0:96',GAL_BC_G='/tmp/g48_M176.npz')
g={'__file__':os.path.join(here,'w_s1.py')}; exec(open(os.path.join(here,'w_s1.py')).read().split('F = sample_chunked')[0],g)
core,c_,mv,KG=g['core'],g['c'],g['mv'],g['K']
for y in (0,2,4,6):
  r=np.hypot(47,y); th=np.arctan2(y,47)
  ps=[np.tensordot(c_,core.basis.eval(np.array([r]),dd),axes=([2],[1])) for dd in range(4)]
  ur,ut,zz,z1=core._derive(ps,np.array([r])); br,bt,bz,bz1=core.base_fields(np.array([r])); ur[KG]+=br[KG]; ut[KG]+=bt[KG]
  UR=np.real((ur[KG,:,0]*np.exp(1j*mv*th)).sum()); UT=np.real((ut[KG,:,0]*np.exp(1j*mv*th)).sum())
  print('gal mean U_x at (47,%d): %.4f'%(y,UR*np.cos(th)-UT*np.sin(th)))
