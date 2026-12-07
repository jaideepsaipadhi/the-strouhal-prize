# 798b: mass of the top input direction v1 (adjoint power output) on the support of the residual (doc 721: strip edge layers |y|~8+, far field x>=90)
import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
for f in ('/tmp/bestr_x.npy','/tmp/besty_x.npy'):
  v=np.load(f); v/=np.linalg.norm(v); z=v[sl['z0']].reshape(F.SH); X=np.asarray(F.S.x)[:,None]*np.ones(F.SH); Yy=np.ones(F.SH)*np.asarray(F.S.y)[None,:]
  print(f,'blocks',bk(v))
  for tag,msk in (('edge |y|>=7',abs(Yy)>=7),('edge |y|>=10',abs(Yy)>=10),('far x>=90',X>=90),('x>=60',X>=60),('x<45',X<45)):
    print('   z0 mass %-14s %.2e'%(tag,np.linalg.norm(z[msk])))
  Z=v[0:nm].reshape(NM,nb-1); print('   Y Re per-m mass',np.round(np.linalg.norm(Z,axis=1)[:8],3))
