import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
H0,O0=np.load('/tmp/dm_0.npy'); H1,O1=np.load('/tmp/dm_1.npy')
sig=[665.8,327.5,282.5,152.0,88.7,38.6]; Vv=[np.load('/tmp/v%draw.npy'%i) for i in range(1,7)]
Vd=[Dm(v)/np.linalg.norm(Dm(v)) for v in Vv]
names=['v1','v2','v3','v4','v5','v6','E.792','E.584','E-.738','E.176','rnd','rnd','rnd']
for nm_,o0,o1 in zip(names,O0,O1):
  dd=Dm(o0-o1); e=np.linalg.norm(dd); ref=np.linalg.norm(Dm(o0))
  a=np.sqrt(sum((s*(v@dd))**2 for s,v in zip(sig,Vd)))
  print('%-6s |Dh|=%.3e (rel to |Eh| %.3f)  sigma-proj %.3e  alpha_Z1-ratio %.2f'%(nm_,e,e/ref,a,a/e))
