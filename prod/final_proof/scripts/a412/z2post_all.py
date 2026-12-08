import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
sig={1:665.8,2:282.5,3:152.1,4:87.6}; T={}
for i in sig:
  f='/tmp/z2save_v%d.npy'%i
  if not os.path.exists(f): continue
  for name,acc,tot in np.load(f,allow_pickle=True):
    try: pk=F.packY(acc)
    except Exception: pk=F.packY(acc.T)
    dn=np.linalg.norm(Dm(np.r_[pk,np.zeros(K_.n-len(pk))])[:len(pk)])
    if dn<1e-10: continue
    T.setdefault(name,{})[i]=sig[i]*abs(tot)/dn
for name,r in T.items(): print('%-26s'%name,' '.join('v%d %.2f'%(i,r[i]) for i in sorted(r)),' combined %.2f'%np.sqrt(sum(x*x for x in r.values())))
print('max combined %.2f'%max(np.sqrt(sum(x*x for x in r.values())) for r in T.values()))
