import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
P0=np.load('/tmp/psi_0.npy'); P1=np.load('/tmp/psi_1.npy'); nY=2*F.nY
sig=[665.8,327.5,282.5,152.0,88.7,38.6]; Vd=[]
for i in range(1,7): v=Dm(np.load('/tmp/v%draw.npy'%i)); v[nY:]=0; Vd.append(v[:nY]/np.linalg.norm(v[:nY]))
names=['v1','v2','v3','v4','v5','v6','E.792','E-.738']
for nm_,a,b in zip(names,P0,P1):
  da=Dm(np.r_[a,np.zeros(K_.n-nY)])[:nY]; db=Dm(np.r_[b,np.zeros(K_.n-nY)])[:nY]; dd=da-db; e=np.linalg.norm(dd)
  s=np.sqrt(sum((sg*(v@dd))**2 for sg,v in zip(sig,Vd)))
  print('%-7s |Psi h| %.3f  |dPsi h| %.3e  rel %.3f  sigma-proj %.3e'%(nm_,np.linalg.norm(da),e,e/np.linalg.norm(da),s))
