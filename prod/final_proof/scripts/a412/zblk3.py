import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load('/tmp/bestr_x.npy'); u=np.zeros_like(x); u[:2*F.nY]=x[:2*F.nY]
r=Di(u)
for part,tag in ((0,'Re'),(nm,'Im')):
  Z=x[part:part+nm].reshape(NM,nb-1); R=r[part:part+nm].reshape(NM,nb-1)
  print(tag,'D-norm per m',np.round(np.linalg.norm(Z,axis=1),3)); print(tag,'raw coeff per m',np.array2string(np.linalg.norm(R,axis=1),precision=1))
R=r[0:nm].reshape(NM,nb-1); m=np.argmax(np.linalg.norm(R,axis=1)); print('m*',m,'radial |coef| top idx',np.argsort(-abs(R[m]))[:8], 'nb',nb)
