import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
S=np.load('/tmp/z2save.npy',allow_pickle=True); V=np.load('/tmp/floqc_vecs.npy')
rows=[]
for name,acc,tot in S:
  pk=F.packY(acc.T if acc.shape[0]!=F.nb and False else acc) if False else None
  Y=np.zeros((nb,NM),complex); Y[:]=acc; 
  try: pk=F.packY(Y)
  except Exception: pk=F.packY(Y.T)
  dn=np.linalg.norm(Dm(np.r_[pk,np.zeros(K_.n-len(pk))])[:len(pk)])
  rows.append((name,dn,abs(tot)*600))
for name,dn,t in rows: print('%-26s |D2|_D %.3e  600|v1.D2| %.3e  ratio %.2f'%(name,dn,t,t/dn))
r=np.array([t/dn for _,dn,t in rows]); print('ratio median %.2f max %.2f'%(np.median(r),r.max()))
