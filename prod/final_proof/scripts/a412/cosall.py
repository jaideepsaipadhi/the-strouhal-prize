import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy')
for j in np.argsort(-abs(mu)):
  k=np.argmin(abs(muT-mu[j])); v=Dm(V[:,j]); w=DiT(W[:,k]); c=abs(w@v)/np.linalg.norm(v)/np.linalg.norm(w)
  print('%-18s |mu| %.3f  cos %.2e  1/(|1-mu| cos) %.1e'%(np.round(mu[j],4),abs(mu[j]),c,1/abs(1-mu[j])/c if abs(1-mu[j])>1e-9 else np.inf))
