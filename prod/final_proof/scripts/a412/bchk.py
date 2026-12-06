import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load('/tmp/best_x.npy')
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy')
for tgt in (0.9574,0.9643,0.9417,0.792+0.099j,0.584-0.569j):
  j=np.argmin(abs(mu-tgt)); k=np.argmin(abs(muT-mu[j]))
  v=Dm(np.real(V[:,j])); w=DiT(np.real(W[:,k]))
  print('mode %.3f: cos(x, D v)=%.3f  cos(x, D^-T w)=%.3f'%(abs(mu[j]),abs(x@v)/np.linalg.norm(v),abs(x@w)/np.linalg.norm(w)),flush=True)
